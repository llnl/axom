// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/core/utilities/Utilities.hpp"
#include "axom/core/Array.hpp"
#include "axom/core/ArrayView.hpp"
#include "axom/core/FlatMap.hpp"
#include "axom/core/NumericLimits.hpp"
#include "axom/core/StackArray.hpp"
#include "axom/core/numerics/quadrature.hpp"

// For math constants and includes
#include "axom/config.hpp"

#include <cmath>
#include <cassert>
#include <cstdint>
#include <map>
#include <mutex>
#include <string>

namespace axom
{
namespace numerics
{

bool is_valid_quadrature_type(int quadratureType)
{
  switch(static_cast<QuadratureType>(quadratureType))
  {
  case QuadratureType::Invalid:
  case QuadratureType::GaussLegendre:
  case QuadratureType::GaussLobatto:
  case QuadratureType::OpenUniform:
  case QuadratureType::ClosedUniform:
  case QuadratureType::OpenHalfUniform:
  case QuadratureType::ClosedGL:
    return true;
  default:
    return false;
  }
}

const std::map<std::string, QuadratureType>& stringToQuadratureType()
{
  static const std::map<std::string, QuadratureType> quadrature_types {
    {"default", QuadratureType::Invalid},
    {"invalid", QuadratureType::Invalid},
    {"gausslegendre", QuadratureType::GaussLegendre},
    {"gausslobatto", QuadratureType::GaussLobatto},
    {"openuniform", QuadratureType::OpenUniform},
    {"closeduniform", QuadratureType::ClosedUniform},
    {"openhalfuniform", QuadratureType::OpenHalfUniform},
    {"closedgl", QuadratureType::ClosedGL}};

  return quadrature_types;
}

void compute_gauss_legendre_data(int npts,
                                 axom::Array<double>& nodes,
                                 axom::Array<double>& weights,
                                 int allocatorID);
void compute_gauss_lobatto_data(int npts,
                                axom::Array<double>& nodes,
                                axom::Array<double>& weights,
                                int allocatorID);
void compute_open_half_uniform_data(int npts,
                                    axom::Array<double>& nodes,
                                    axom::Array<double>& weights,
                                    int allocatorID);
void compute_closed_gl_data(int npts,
                            axom::Array<double>& nodes,
                            axom::Array<double>& weights,
                            int allocatorID);

namespace
{
/*!
 * \brief Owns the cached nodes and weights for a quadrature rule.
 */
struct RuleStorage
{
  //! \brief The quadrature nodes in the requested memory space.
  axom::Array<double> nodes;
  //! \brief The quadrature weights in the requested memory space.
  axom::Array<double> weights;
};

/*!
 * \brief Combines a point count and allocator ID into a rule cache key.
 * \param [in] npts The number of quadrature points
 * \param [in] allocatorID The allocator for the cached arrays
 * \return The key identifying this point count and allocator
 */
std::uint64_t make_rule_key(int npts, int allocatorID)
{
  const auto n = static_cast<std::uint64_t>(static_cast<std::uint32_t>(npts));
  const auto a = static_cast<std::uint64_t>(static_cast<std::uint32_t>(allocatorID));
  return (a << 32) | n;
}

/*!
 * \brief Finds or constructs cached rule storage under the cache mutex.
 * \tparam ComputeRuleData The type of the rule construction function
 * \param [in] npts The number of quadrature points
 * \param [in] allocatorID The allocator for the cached arrays
 * \param [in,out] rule_library The host-resident rule cache
 * \param [in,out] rule_library_mutex The mutex protecting cache insertion
 * \param [in] computeRuleData The function used to construct a missing rule
 * \return The cached storage for this point count and allocator
 */
template <typename ComputeRuleData>
RuleStorage& get_cached_rule_storage(int npts,
                                     int allocatorID,
                                     axom::FlatMap<std::uint64_t, RuleStorage>& rule_library,
                                     std::mutex& rule_library_mutex,
                                     ComputeRuleData&& computeRuleData)
{
  const std::lock_guard<std::mutex> lock(rule_library_mutex);
  const std::uint64_t key = make_rule_key(npts, allocatorID);

  auto [it, inserted] = rule_library.try_emplace(key);
  if(inserted)
  {
    computeRuleData(npts, it->second.nodes, it->second.weights, allocatorID);
  }

  return it->second;
}

/*!
 * \brief Prepares an output array without initializing values that will be overwritten.
 * \param [in,out] array The output array, whose storage can be reused
 * \param [in] npts The required number of entries
 * \param [in] allocatorID The required allocator
 * \pre npts >= 1
 */
void resize_rule_array(axom::Array<double>& array, int npts, int allocatorID)
{
  if(array.getAllocatorID() == allocatorID && array.capacity() >= npts)
  {
    array.resize(axom::ArrayOptions::Uninitialized {}, npts);
  }
  else
  {
    array = axom::Array<double>(axom::ArrayOptions::Uninitialized {}, npts, npts, allocatorID);
  }
}

/*!
 * \brief Constructs a rule on the host when its output allocator is device-only.
 *
 * \tparam ComputeRuleData The type of the existing rule construction function
 * \param [in] npts The number of quadrature points
 * \param [out] nodes The nodes in the requested memory space
 * \param [out] weights The weights in the requested memory space
 * \param [in] allocatorID The output allocator
 * \param [in] computeRuleData The rule construction function to reuse on the host
 * \return True if the output was constructed and copied, false for host-accessible memory
 * \note Host arrays own the temporary data; read-only views describe the transfer inputs.
 */
template <typename ComputeRuleData>
bool compute_rule_on_host(int npts,
                          axom::Array<double>& nodes,
                          axom::Array<double>& weights,
                          int allocatorID,
                          ComputeRuleData computeRuleData)
{
#if defined(AXOM_USE_UMPIRE) && defined(UMPIRE_ENABLE_DEVICE)
  const bool onDevice =
    allocatorID != axom::MALLOC_ALLOCATOR_ID && axom::isDeviceAllocator(allocatorID);
#else
  constexpr bool onDevice = false;
#endif
  if(!onDevice)
  {
    return false;
  }

  // Use an explicit host allocator even if the process default is device-only.
  // Reentering the existing constructor with host storage retains its small-rule
  // cases and any nested rule construction without accessing device data here.
  axom::Array<double> hostNodes;
  axom::Array<double> hostWeights;
  computeRuleData(npts, hostNodes, hostWeights, axom::detail::getDefaultHostAllocatorID());

  // Reuse suitable output buffers to avoid repeated device allocations.
  // Resize without initialization since the copy replaces every output value.
  const axom::StackArray<axom::Array<double>*, 2> outputs {{&nodes, &weights}};
  // Read-only views describe the inputs; the host arrays own them through both copies.
  const axom::StackArray<const axom::Array<double>*, 2> inputs {{&hostNodes, &hostWeights}};
  for(int i = 0; i < 2; ++i)
  {
    auto& output = *outputs[i];
    resize_rule_array(output, npts, allocatorID);
    const axom::ArrayView<const double> input {*inputs[i]};
    output.set(input.data(), npts, 0);
  }
  return true;
}

/*!
 * \brief Computes quadrature weights for an interpolatory rule on `[0, 1]`
 *        from its nodes.
 *
 * \param [in] nodes The interpolation nodes that define the Lagrange basis
 * \param [out] weights The quadrature weights corresponding to `nodes`
 * \param [in] allocatorID The allocator used for temporary storage and the
 *             output `weights` array
 *
 * The returned weights are `w_j = integral_0^1 L_j(x) dx`, where `L_j` is the
 * `j`th Lagrange basis polynomial. This makes the rule exact for polynomials
 * up to degree `npts - 1`, and the weights sum to one because the Lagrange
 * basis forms a partition of unity. Weight positivity is not guaranteed for
 * arbitrary nodes.
 *
 * Several quadrature families define only their nodes directly; once the nodes
 * are known, their interpolatory weights can all be computed this way. The
 * temporary Gauss-Legendre rule is used only as an exact integration rule for
 * the degree `npts - 1` basis polynomials.
 */
void compute_interpolatory_weights(const axom::Array<double>& nodes,
                                   axom::Array<double>& weights,
                                   int allocatorID)
{
  const int npts = nodes.size();
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Every output entry is assigned below, so skip redundant initialization.
  resize_rule_array(weights, npts, allocatorID);

  if(npts == 1)
  {
    weights[0] = 1.0;
    return;
  }

  if(npts == 2)
  {
    weights[0] = 0.5;
    weights[1] = 0.5;
    return;
  }

  axom::Array<double> glNodes;
  axom::Array<double> glWeights;
  compute_gauss_legendre_data((npts + 1) / 2, glNodes, glWeights, allocatorID);

  for(int j = 0; j < npts; ++j)
  {
    double wj = 0.0;
    for(int q = 0; q < glNodes.size(); ++q)
    {
      const double x = glNodes[q];
      double basis = 1.0;
      for(int k = 0; k < npts; ++k)
      {
        if(k == j)
        {
          continue;
        }

        basis *= (x - nodes[k]) / (nodes[j] - nodes[k]);
      }
      wj += glWeights[q] * basis;
    }
    weights[j] = wj;
  }
}
}  // namespace

void compute_gauss_legendre_data(int npts,
                                 axom::Array<double>& nodes,
                                 axom::Array<double>& weights,
                                 int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  if(compute_rule_on_host(npts, nodes, weights, allocatorID, compute_gauss_legendre_data))
  {
    return;
  }

  resize_rule_array(nodes, npts, allocatorID);
  // Every output entry is assigned below, so skip redundant initialization.
  resize_rule_array(weights, npts, allocatorID);

  if(npts == 1)
  {
    nodes[0] = 0.5;
    weights[0] = 1.0;
    return;
  }
  if(npts == 2)
  {
    nodes[0] = 0.21132486540518711775;
    nodes[1] = 0.78867513459481288225;

    weights[0] = weights[1] = 0.5;
    return;
  }
  if(npts == 3)
  {
    nodes[0] = 0.11270166537925831148207345;
    nodes[1] = 0.5;
    nodes[2] = 0.88729833462074168851792655;

    weights[0] = 0.2777777777777777777777778;
    weights[1] = 0.4444444444444444444444444;
    weights[2] = 0.2777777777777777777777778;
    return;
  }

  const int n = npts;
  const int m = (npts + 1) / 2;

  // Nodes are mirrored across x = 0.5, so only need to evaluate half
  for(int i = 1; i <= m; ++i)
  {
    // Each node is the root of a Legendre polynomial,
    //  which are approximately uniformly distributed in arccos(xi).
    // This makes cos a good initial guess for subsequent Newton iterations
    double z = std::cos(M_PI * (i - 0.25) / (n + 0.5));
    double Pp_n, P_n, dz, xi = 0.0;

    bool done = false;
    while(true)
    {
      // Recursively evaluate P_n(z) through the recurrence relation
      //  n * P_n(z) = (2n - 1) * P_{n-1}(z) - (n - 1) * P_{n - 2}(z)
      double P_nm1 = 1.0;  // P_0(z) = 1
      P_n = z;             // P_1(z) = z
      for(int j = 2; j <= n; ++j)
      {
        double P_nm2 = P_nm1;
        P_nm1 = P_n;
        P_n = ((2 * j - 1) * z * P_nm1 - (j - 1) * P_nm2) / j;
      }

      // Evaluate P'_n(z) using another recurrence relation
      //  (z^2 - 1) * P'_n(z) = n * z * P_n(z) - n * P_{n-1}(z)
      Pp_n = n * (z * P_n - P_nm1) / (z * z - 1);

      if(done)
      {
        break;
      }

      // Compute the Newton method step size
      dz = P_n / Pp_n;

      if(std::fabs(dz) < axom::numeric_limits<double>::epsilon())
      {
        done = true;

        // Scale back to [0, 1]
        xi = ((1 - z) + dz) / 2;
      }

      // Take the Newton step, repeat the process
      z -= dz;
    }

    nodes[i - 1] = xi;
    nodes[n - i] = 1.0 - xi;

    // For z \in [-1, 1], w_i = 2 / (1 - z^2) / P'_n(z)^2.
    // For nodes[i] = xi = (1 - z)/2 \in [0, 1], weights[i] = 0.5 * w_i
    weights[i - 1] = weights[n - i] = 1.0 / (4.0 * xi * (1.0 - xi) * Pp_n * Pp_n);
  }
}

void compute_open_uniform_data(int npts,
                               axom::Array<double>& nodes,
                               axom::Array<double>& weights,
                               int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  if(compute_rule_on_host(npts, nodes, weights, allocatorID, compute_open_uniform_data))
  {
    return;
  }

  resize_rule_array(nodes, npts, allocatorID);
  for(int i = 0; i < npts; ++i)
  {
    nodes[i] = static_cast<double>(i + 1) / static_cast<double>(npts + 1);
  }

  compute_interpolatory_weights(nodes, weights, allocatorID);
}

void compute_gauss_lobatto_data(int npts,
                                axom::Array<double>& nodes,
                                axom::Array<double>& weights,
                                int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  if(compute_rule_on_host(npts, nodes, weights, allocatorID, compute_gauss_lobatto_data))
  {
    return;
  }

  resize_rule_array(nodes, npts, allocatorID);
  // Every output entry is assigned below, so skip redundant initialization.
  resize_rule_array(weights, npts, allocatorID);

  if(npts == 1)
  {
    nodes[0] = 0.5;
    weights[0] = 1.0;
    return;
  }

  nodes[0] = 0.0;
  nodes[npts - 1] = 1.0;
  weights[0] = weights[npts - 1] = 1.0 / (npts * (npts - 1.0));

  constexpr int MaxIterations = 16;
  const double tol = axom::numeric_limits<double>::epsilon();

  for(int i = 1; i <= (npts - 1) / 2; ++i)
  {
    double x = std::sin(M_PI * (static_cast<double>(i) / (npts - 1) - 0.5));
    double pNm2 = 1.0;
    double pNm1 = x;

    for(int iter = 0; iter < MaxIterations; ++iter)
    {
      pNm2 = 1.0;
      pNm1 = x;
      for(int l = 1; l < (npts - 1); ++l)
      {
        const double p = ((2 * l + 1) * x * pNm1 - l * pNm2) / (l + 1);
        pNm2 = pNm1;
        pNm1 = p;
      }

      const double dx = (x * pNm1 - pNm2) / (npts * pNm1);
      x -= dx;

      if(std::fabs(dx) <= tol * (1.0 + std::fabs(x)))
      {
        break;
      }

      assert("Gauss-Lobatto Newton iteration did not converge." && iter + 1 < MaxIterations);
    }

    pNm2 = 1.0;
    pNm1 = x;
    for(int l = 1; l < (npts - 1); ++l)
    {
      const double p = ((2 * l + 1) * x * pNm1 - l * pNm2) / (l + 1);
      pNm2 = pNm1;
      pNm1 = p;
    }

    const double node = 0.5 * (1.0 + x);
    const double weight = 1.0 / (npts * (npts - 1.0) * pNm1 * pNm1);

    nodes[i] = node;
    nodes[npts - 1 - i] = 1.0 - node;
    weights[i] = weight;
    weights[npts - 1 - i] = weight;
  }
}

void compute_closed_uniform_data(int npts,
                                 axom::Array<double>& nodes,
                                 axom::Array<double>& weights,
                                 int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  if(compute_rule_on_host(npts, nodes, weights, allocatorID, compute_closed_uniform_data))
  {
    return;
  }

  resize_rule_array(nodes, npts, allocatorID);
  if(npts == 1)
  {
    nodes[0] = 0.5;
    resize_rule_array(weights, 1, allocatorID);
    weights[0] = 1.0;
    return;
  }

  for(int i = 0; i < npts; ++i)
  {
    nodes[i] = static_cast<double>(i) / static_cast<double>(npts - 1);
  }

  compute_interpolatory_weights(nodes, weights, allocatorID);
}

void compute_open_half_uniform_data(int npts,
                                    axom::Array<double>& nodes,
                                    axom::Array<double>& weights,
                                    int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  if(compute_rule_on_host(npts, nodes, weights, allocatorID, compute_open_half_uniform_data))
  {
    return;
  }

  resize_rule_array(nodes, npts, allocatorID);
  for(int i = 0; i < npts; ++i)
  {
    nodes[i] = static_cast<double>(2 * i + 1) / static_cast<double>(2 * npts);
  }

  compute_interpolatory_weights(nodes, weights, allocatorID);
}

void compute_closed_gl_data(int npts,
                            axom::Array<double>& nodes,
                            axom::Array<double>& weights,
                            int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  if(compute_rule_on_host(npts, nodes, weights, allocatorID, compute_closed_gl_data))
  {
    return;
  }

  resize_rule_array(nodes, npts, allocatorID);
  if(npts == 1)
  {
    nodes[0] = 0.5;
    resize_rule_array(weights, 1, allocatorID);
    weights[0] = 1.0;
    return;
  }

  nodes[0] = 0.0;
  nodes[npts - 1] = 1.0;

  if(npts > 2)
  {
    axom::Array<double> glNodes;
    axom::Array<double> glWeights;
    compute_gauss_legendre_data(npts - 1, glNodes, glWeights, allocatorID);

    for(int i = 1; i < npts - 1; ++i)
    {
      nodes[i] = 0.5 * (glNodes[i - 1] + glNodes[i]);
    }
  }

  compute_interpolatory_weights(nodes, weights, allocatorID);
}

QuadratureRule get_gauss_legendre(int npts, int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Store cached rules keyed by (npts, allocatorID).
  // Cache metadata is accessed on the host, independently of the output allocator.
  static axom::FlatMap<std::uint64_t, RuleStorage> rule_library(
    64,
    axom::Allocator {axom::detail::getDefaultHostAllocatorID()});
  static std::mutex rule_library_mutex;
  auto& storage = get_cached_rule_storage(npts,
                                          allocatorID,
                                          rule_library,
                                          rule_library_mutex,
                                          compute_gauss_legendre_data);
  return QuadratureRule {storage.nodes.view(), storage.weights.view()};
}

QuadratureRule get_gauss_lobatto(int npts, int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Cache metadata is accessed on the host, independently of the output allocator.
  static axom::FlatMap<std::uint64_t, RuleStorage> rule_library(
    64,
    axom::Allocator {axom::detail::getDefaultHostAllocatorID()});
  static std::mutex rule_library_mutex;
  auto& storage = get_cached_rule_storage(npts,
                                          allocatorID,
                                          rule_library,
                                          rule_library_mutex,
                                          compute_gauss_lobatto_data);
  return QuadratureRule {storage.nodes.view(), storage.weights.view()};
}

QuadratureRule get_quadrature_rule(QuadratureType quadratureType, int npts, int allocatorID)
{
  assert("Invalid Axom quadrature type." &&
         is_valid_quadrature_type(static_cast<int>(quadratureType)));

  switch(quadratureType)
  {
  case QuadratureType::Invalid:
  case QuadratureType::GaussLegendre:
    return get_gauss_legendre(npts, allocatorID);
  case QuadratureType::GaussLobatto:
    return get_gauss_lobatto(npts, allocatorID);
  case QuadratureType::OpenUniform:
    return get_open_uniform(npts, allocatorID);
  case QuadratureType::ClosedUniform:
    return get_closed_uniform(npts, allocatorID);
  case QuadratureType::OpenHalfUniform:
    return get_open_half_uniform(npts, allocatorID);
  case QuadratureType::ClosedGL:
    return get_closed_gl(npts, allocatorID);
  }

  assert("Unhandled Axom quadrature type." && false);
  return get_gauss_legendre(npts, allocatorID);
}

int get_exact_degree(QuadratureType quadratureType, int npts)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));
  assert("Invalid Axom quadrature type." &&
         is_valid_quadrature_type(static_cast<int>(quadratureType)));

  switch(quadratureType)
  {
  case QuadratureType::Invalid:
  case QuadratureType::GaussLegendre:
    return 2 * npts - 1;
  case QuadratureType::GaussLobatto:
    return npts == 1 ? 1 : 2 * npts - 3;
  case QuadratureType::OpenUniform:
  case QuadratureType::ClosedUniform:
  case QuadratureType::OpenHalfUniform:
  case QuadratureType::ClosedGL:
    return npts - 1 + npts % 2;
  }

  assert("Unhandled Axom quadrature type." && false);
  return 2 * npts - 1;
}

QuadratureRule get_open_uniform(int npts, int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Cache metadata is accessed on the host, independently of the output allocator.
  static axom::FlatMap<std::uint64_t, RuleStorage> rule_library(
    64,
    axom::Allocator {axom::detail::getDefaultHostAllocatorID()});
  static std::mutex rule_library_mutex;
  auto& storage = get_cached_rule_storage(npts,
                                          allocatorID,
                                          rule_library,
                                          rule_library_mutex,
                                          compute_open_uniform_data);
  return QuadratureRule {storage.nodes.view(), storage.weights.view()};
}

QuadratureRule get_closed_uniform(int npts, int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Cache metadata is accessed on the host, independently of the output allocator.
  static axom::FlatMap<std::uint64_t, RuleStorage> rule_library(
    64,
    axom::Allocator {axom::detail::getDefaultHostAllocatorID()});
  static std::mutex rule_library_mutex;
  auto& storage = get_cached_rule_storage(npts,
                                          allocatorID,
                                          rule_library,
                                          rule_library_mutex,
                                          compute_closed_uniform_data);
  return QuadratureRule {storage.nodes.view(), storage.weights.view()};
}

QuadratureRule get_open_half_uniform(int npts, int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Cache metadata is accessed on the host, independently of the output allocator.
  static axom::FlatMap<std::uint64_t, RuleStorage> rule_library(
    64,
    axom::Allocator {axom::detail::getDefaultHostAllocatorID()});
  static std::mutex rule_library_mutex;
  auto& storage = get_cached_rule_storage(npts,
                                          allocatorID,
                                          rule_library,
                                          rule_library_mutex,
                                          compute_open_half_uniform_data);
  return QuadratureRule {storage.nodes.view(), storage.weights.view()};
}

QuadratureRule get_closed_gl(int npts, int allocatorID)
{
  assert("Quadrature rules must have >= 1 point" && (npts >= 1));

  // Cache metadata is accessed on the host, independently of the output allocator.
  static axom::FlatMap<std::uint64_t, RuleStorage> rule_library(
    64,
    axom::Allocator {axom::detail::getDefaultHostAllocatorID()});
  static std::mutex rule_library_mutex;
  auto& storage =
    get_cached_rule_storage(npts, allocatorID, rule_library, rule_library_mutex, compute_closed_gl_data);
  return QuadratureRule {storage.nodes.view(), storage.weights.view()};
}

} /* end namespace numerics */
} /* end namespace axom */
