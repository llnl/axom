// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file quest_probe_mfem_example.cpp
 * \brief Prototype ray intersection queries over material interfaces extracted from MFEMSidreDataCollection fields
 */

#include "axom/config.hpp"

#if !defined(AXOM_USE_MFEM) || !defined(AXOM_USE_MPI) || !defined(AXOM_USE_SIDRE)
  #error "quest_probe_mfem_example requires MFEM + MPI + Sidre support in Axom"
#endif

#if !defined(AXOM_USE_CONDUIT)
  #error "quest_probe_mfem_example requires Conduit (Quest MarchingCubes dependency)"
#endif

#include "axom/core.hpp"
#include "axom/slic.hpp"
#include "axom/primal.hpp"
#include "axom/quest.hpp"
#include "axom/sidre.hpp"

#include "axom/fmt.hpp"
#include "axom/CLI11.hpp"

#include "conduit.hpp"
#include "conduit_blueprint.hpp"
#include "conduit_relay_io_blueprint.hpp"
#ifdef AXOM_USE_MPI
  #include "conduit_blueprint_mpi.hpp"
  #include "conduit_relay_mpi_io_blueprint.hpp"
#endif

#include "mfem.hpp"

#include "mpi.h"

#include <array>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

namespace primal = axom::primal;
namespace sidre = axom::sidre;
namespace slic = axom::slic;

using RuntimePolicy = axom::runtime_policy::Policy;

namespace
{
void save_blueprint_mesh(const conduit::Node& mesh, const std::string& filename, MPI_Comm comm)
{
#ifdef AXOM_USE_MPI
  conduit::relay::mpi::io::blueprint::save_mesh(mesh, filename, "hdf5", comm);
#else
  AXOM_UNUSED_VAR(comm);
  conduit::relay::io::blueprint::save_mesh(mesh, filename, "hdf5");
#endif
}

std::string vol_frac_field_name(const std::string& material)
{
  return axom::fmt::format("vol_frac_{}", material);
}

mfem::ParGridFunction* as_par_grid_function(mfem::GridFunction* gf)
{
  return dynamic_cast<mfem::ParGridFunction*>(gf);
}

mfem::ParMesh* as_par_mesh(mfem::Mesh* mesh) { return dynamic_cast<mfem::ParMesh*>(mesh); }

struct Input
{
  std::string input;
  std::string collection {"shaping"};
  std::string protocol {sidre::Group::getDefaultIOProtocol()};

  std::string material {"steel"};
  double isovalue {0.5};

  int lor_factor {0};
  std::string lor_basis {"closed_uniform"};  // Accepted values are "closed_uniform" and "gll".

  int num_rays {100};
  int seed {12345};
  std::vector<double> origin;

  RuntimePolicy policy {RuntimePolicy::seq};

  std::string output {"probe_hits.csv"};

  std::string viz_prefix;
  double viz_ray_length {-1.};

  void parse(axom::CLI::App& app)
  {
    app.add_option("--input", input)
      ->description("Input MFEMSidre .root file written by quest_shaping_driver_ex")
      ->check(axom::CLI::ExistingFile)
      ->required();

    app.add_option("--collection", collection)
      ->description("MFEMSidre collection name in the input file")
      ->capture_default_str();

    app.add_option("--protocol", protocol)
      ->description("MFEMSidre load protocol, usually 'sidre_hdf5'")
      ->capture_default_str();

    app.add_option("--material", material)
      ->description("Material name used to find the vol_frac_<material> field")
      ->capture_default_str();

    app.add_option("--isovalue", isovalue)
      ->description("Interface isovalue for the material volume fraction")
      ->capture_default_str()
      ->check(axom::CLI::Range(0., 1.));

    app.add_option("--lor-factor", lor_factor)
      ->description(
        "Low-order refinement factor per HO element and dimension. "
        "Use 0 for the HO polynomial order (default); or N for a grid of N LOR cells per dimension "
        "per HO element")
      ->capture_default_str()
      ->check(axom::CLI::NonNegativeNumber);

    app.add_option("--lor-basis", lor_basis)
      ->description("LOR refinement vertex placement: 'gll' (Gauss-Lobatto) or 'closed_uniform'")
      ->capture_default_str();

    app.add_option("--num-rays", num_rays)
      ->description("Number of rays to generate on every rank")
      ->capture_default_str()
      ->check(axom::CLI::PositiveNumber);

    app.add_option("--seed", seed)
      ->description("Random seed for deterministic ray direction generation")
      ->capture_default_str();

    app.add_option("--origin", origin)
      ->description("Ray origin as 2 or 3 doubles. Defaults to the mesh bounding-box center")
      ->expected(0, 3);

    {
      std::string pol_info = "Execution policy";
      pol_info += "\n- 'seq': sequential execution on host";
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
      pol_info += "\n- 'omp': OpenMP execution on host";
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
      pol_info += "\n- 'cuda': CUDA execution on GPU";
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
      pol_info += "\n- 'hip': HIP execution on GPU";
#endif

      std::map<std::string, RuntimePolicy> policyMap {{"seq", RuntimePolicy::seq}
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
                                                      ,
                                                      {"omp", RuntimePolicy::omp}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
                                                      ,
                                                      {"cuda", RuntimePolicy::cuda}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
                                                      ,
                                                      {"hip", RuntimePolicy::hip}
#endif
      };
      app.add_option("--policy", policy)
        ->description(pol_info)
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(policyMap, axom::CLI::ignore_case));
    }

    app.add_option("--output", output)
      ->description("Output CSV filename written by rank 0")
      ->capture_default_str();

    app.add_option("--viz-prefix", viz_prefix)
      ->description("Optional prefix for Blueprint/Sidre visualization outputs");

    app.add_option("--viz-ray-length", viz_ray_length)
      ->description("Optional finite segment length for missed rays in viz outputs")
      ->check(axom::CLI::PositiveNumber);
  }
};

template <int DIM>
primal::Point<double, DIM> point_from_vec_or_center(const std::vector<double>& in,
                                                    const primal::BoundingBox<double, DIM>& bbox)
{
  using Pt = primal::Point<double, DIM>;
  if(in.empty())
  {
    return bbox.getCentroid();
  }

  Pt p;
  for(int d = 0; d < DIM; ++d)
  {
    p[d] = (d < static_cast<int>(in.size())) ? in[d] : 0.;
  }
  return p;
}

template <int DIM>
void check_supported_element_geometry(const mfem::Mesh* mesh)
{
  const int ne = mesh->GetNE();
  for(int e = 0; e < ne; ++e)
  {
    const int geom = mesh->GetElementBaseGeometry(e);
    if constexpr(DIM == 2)
    {
      SLIC_ERROR_IF(
        geom != mfem::Geometry::SQUARE,
        axom::fmt::format("Unsupported element geometry {} at element {} (expected quad)",
                          mfem::Geometry::Name[geom],
                          e));
    }
    else
    {
      SLIC_ERROR_IF(
        geom != mfem::Geometry::CUBE,
        axom::fmt::format("Unsupported element geometry {} at element {} (expected hex)",
                          mfem::Geometry::Name[geom],
                          e));
    }
  }
}

template <int DIM>
primal::Vector<double, DIM> random_unit_direction(std::mt19937& gen)
{
  primal::Vector<double, DIM> dir;
  if constexpr(DIM == 2)
  {
    std::uniform_real_distribution<double> dist(0., 2. * M_PI);
    const double a = dist(gen);
    dir[0] = std::cos(a);
    dir[1] = std::sin(a);
  }
  else
  {
    // A normalized 3D Gaussian vector is uniformly distributed on S^2.
    std::normal_distribution<double> dist(0., 1.);
    double n2 = 0.;
    for(int d = 0; d < DIM; ++d)
    {
      dir[d] = dist(gen);
      n2 += dir[d] * dir[d];
    }
    const double invn = 1.0 / std::sqrt(std::max(n2, 1e-300));
    for(int d = 0; d < DIM; ++d)
    {
      dir[d] *= invn;
    }
  }
  return dir;
}

template <int DIM>
struct ContourMeshData
{
  using Point = primal::Point<double, DIM>;

  // Blueprint multidomain mesh of unstructured contour facets.
  conduit::Node mdmesh;

  // ContourBVHRayQueryStage reads this host copy, which omits degenerate facets.
  struct Primitive
  {
    axom::IndexType primitive_id {-1};
    int parent_ho_element {-1};
    int owning_rank {-1};
    std::array<Point, DIM> phys;
  };
  std::vector<Primitive> primitives;
};

RuntimePolicy effective_policy_or_seq(RuntimePolicy requested, const char* stage_name)
{
  bool is_gpu = false;
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
  is_gpu = is_gpu || (requested == RuntimePolicy::cuda);
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
  is_gpu = is_gpu || (requested == RuntimePolicy::hip);
#endif

  if(is_gpu)
  {
    SLIC_WARNING_ROOT(
      axom::fmt::format("Stage '{}' does not yet support GPU execution; using 'seq'", stage_name));
    return RuntimePolicy::seq;
  }

  return requested;
}

/// Converts a high-order volume-fraction field to a continuous field on a linear refined mesh.
template <int DIM>
class HoL2ToLorH1Stage
{
public:
  HoL2ToLorH1Stage(const Input& in, sidre::MFEMSidreDataCollection& ho_dc)
    : m_in(in)
    , m_ho_dc(ho_dc)
    , m_comm(ho_dc.GetComm())
  {
    int rank = 0;
    MPI_Comm_rank(m_comm, &rank);
    m_rank = rank;
  }

  void execute()
  {
    load_and_validate_ho();
    project_volume_fraction_l2_to_h1();
    build_lor_mesh_and_fields();
    populate_lor_dc();
    m_done = true;
  }

  sidre::MFEMSidreDataCollection& lor_dc()
  {
    SLIC_ERROR_IF(!m_done, "HoL2ToLorH1Stage must execute() before accessing lor_dc()");
    SLIC_ASSERT(m_lor_dc != nullptr);
    return *m_lor_dc;
  }

  const mfem::ParMesh* ho_mesh() const { return m_ho_pmesh; }

private:
  void load_and_validate_ho()
  {
    auto* mesh = m_ho_dc.GetMesh();
    SLIC_ERROR_IF(mesh == nullptr, "Loaded DataCollection has null mesh");

    check_supported_element_geometry<DIM>(mesh);

    const std::string field_name = vol_frac_field_name(m_in.material);
    auto* vf = m_ho_dc.GetField(field_name);
    SLIC_ERROR_IF(vf == nullptr,
                  axom::fmt::format("Missing field '{}' in HO DataCollection", field_name));

    m_ho_pmesh = as_par_mesh(mesh);
    m_ho_pvf = as_par_grid_function(vf);
    SLIC_ERROR_IF(m_ho_pmesh == nullptr,
                  "Expected ParMesh (MFEM_USE_MPI) but mesh is not a ParMesh");
    SLIC_ERROR_IF(m_ho_pvf == nullptr,
                  "Expected ParGridFunction but field is not a ParGridFunction");
  }

  void project_volume_fraction_l2_to_h1()
  {
    const auto policy = effective_policy_or_seq(m_in.policy, "HO L2->H1 projection");
    AXOM_UNUSED_VAR(policy);

    // Average the discontinuous volume fraction onto shared degrees of freedom in an H1 space.
    const int order_l2 = m_ho_pvf->FESpace()->GetFE(0)->GetOrder();
    m_ho_h1_fec = std::make_unique<mfem::H1_FECollection>(order_l2, DIM, mfem::BasisType::Positive);
    m_ho_h1_fes = std::make_unique<mfem::ParFiniteElementSpace>(m_ho_pmesh, m_ho_h1_fec.get());
    m_ho_vf_h1 = std::make_unique<mfem::ParGridFunction>(m_ho_h1_fes.get());

    mfem::GridFunctionCoefficient vf_coeff(m_ho_pvf);
    m_ho_vf_h1->ProjectDiscCoefficient(vf_coeff, mfem::GridFunction::AvgType::ARITHMETIC);
  }

  void build_lor_mesh_and_fields()
  {
    int ref_factor = m_in.lor_factor;
    if(ref_factor == 0)
    {
      // Match the refinement factor to the projected H1 field unless the user overrides it.
      ref_factor = m_ho_h1_fes->GetMaxElementOrder();
    }
    SLIC_ERROR_IF(ref_factor < 1, "lor_factor must be >= 1 (or 0 for default)");

    int lor_ref_type = mfem::BasisType::GaussLobatto;
    if(m_in.lor_basis == "closed_uniform")
    {
      lor_ref_type = mfem::BasisType::ClosedUniform;
    }
    else if(m_in.lor_basis == "gll" || m_in.lor_basis == "gauss_lobatto")
    {
      lor_ref_type = mfem::BasisType::GaussLobatto;
    }
    else
    {
      SLIC_ERROR_ROOT(
        axom::fmt::format("Unknown --lor-basis '{}'; using 'closed_uniform'", m_in.lor_basis));
      lor_ref_type = mfem::BasisType::ClosedUniform;
    }

    {
      // MakeRefined returns a linear mesh without a nodal GridFunction.
      mfem::ParMesh refined = mfem::ParMesh::MakeRefined(*m_ho_pmesh, ref_factor, lor_ref_type);
      m_lor_mesh = std::make_unique<mfem::ParMesh>(std::move(refined));
    }

    // Transfer the projected HO field to an H1 Q1 space on the refined mesh.
    m_lor_h1_fec = std::make_unique<mfem::H1_FECollection>(1, DIM, mfem::BasisType::GaussLobatto);
    m_lor_h1_fes =
      std::make_unique<mfem::ParFiniteElementSpace>(m_lor_mesh.get(), m_lor_h1_fec.get());
    m_lor_vf = std::make_unique<mfem::ParGridFunction>(m_lor_h1_fes.get());

    {
      mfem::L2ProjectionGridTransfer gt(*m_ho_h1_fes, *m_lor_h1_fes);
      gt.ForwardOperator().Mult(*m_ho_vf_h1, *m_lor_vf);
    }

    // Store the parent HO element on each LOR element. Also store every LOR vertex in
    // its parent HO element's reference coordinates. Both fields are discontinuous.
    m_lor_parent_id_fec = std::make_unique<mfem::L2_FECollection>(0, DIM);
    m_lor_parent_id_fes =
      std::make_unique<mfem::ParFiniteElementSpace>(m_lor_mesh.get(), m_lor_parent_id_fec.get());
    m_lor_parent_id = std::make_unique<mfem::ParGridFunction>(m_lor_parent_id_fes.get());

    m_lor_ref_coords_fec =
      std::make_unique<mfem::L2_FECollection>(1, DIM, mfem::BasisType::GaussLobatto);
    m_lor_ref_coords_fes = std::make_unique<mfem::ParFiniteElementSpace>(m_lor_mesh.get(),
                                                                         m_lor_ref_coords_fec.get(),
                                                                         DIM,
                                                                         mfem::Ordering::byNODES);
    m_lor_ref_coords = std::make_unique<mfem::ParGridFunction>(m_lor_ref_coords_fes.get());

    const int ne_ho = m_ho_pmesh->GetNE();
    const int ne_lor = m_lor_mesh->GetNE();

    std::vector<int> parent_ho(ne_lor, -1);
    std::vector<int> sub_idx(ne_lor, -1);
    {
      // Record the parent and the child's index within that parent.
      const int subdivs_per_he =
        (DIM == 2) ? (ref_factor * ref_factor) : (ref_factor * ref_factor * ref_factor);

      const mfem::CoarseFineTransformations& cf = m_lor_mesh->GetRefinementTransforms();
      const bool have_cf = cf.IsInitialized() && cf.embeddings.Size() == ne_lor;
      if(have_cf)
      {
        std::vector<int> counts(ne_ho, 0);
        for(int e = 0; e < ne_lor; ++e)
        {
          const int p = cf.embeddings[e].parent;
          parent_ho[e] = p;
          sub_idx[e] = counts[p]++;
        }
      }
      else
      {
        // MFEM groups each parent's refined elements contiguously when transforms are absent.
        for(int e = 0; e < ne_lor; ++e)
        {
          parent_ho[e] = e / subdivs_per_he;
          sub_idx[e] = e % subdivs_per_he;
        }
      }
    }

    {
      // The P0 field has one degree of freedom per LOR element.
      mfem::Array<int> vdofs;
      for(int e = 0; e < ne_lor; ++e)
      {
        m_lor_parent_id_fes->GetElementVDofs(e, vdofs);
        SLIC_ASSERT(vdofs.Size() == 1);
        (*m_lor_parent_id)[vdofs[0]] = static_cast<double>(parent_ho[e]);
      }
    }

    {
      // Fill each LOR corner with its coordinates in the parent HO reference element.
      const int geom = m_ho_pmesh->GetElementBaseGeometry(0);
      mfem::RefinedGeometry* ref_geom =
        mfem::GlobGeometryRefiner.Refine(static_cast<mfem::Geometry::Type>(geom), ref_factor);

      const mfem::IntegrationRule& ref_pts = ref_geom->RefPts;
      const mfem::Array<int>& ref_conn = ref_geom->RefGeoms;
      const int n_verts = mfem::Geometry::NumVerts[geom];

      mfem::Array<int> vdofs;
      for(int e = 0; e < ne_lor; ++e)
      {
        m_lor_ref_coords_fes->GetElementVDofs(e, vdofs);
        SLIC_ERROR_IF(vdofs.Size() != n_verts * DIM,
                      "Unexpected dof count for L2 P1 vector reference-coordinates field");

        const int si = sub_idx[e];
        for(int v = 0; v < n_verts; ++v)
        {
          const int ref_pt_idx = ref_conn[si * n_verts + v];
          const mfem::IntegrationPoint& ip = ref_pts[ref_pt_idx];
          const double ref[3] = {ip.x, ip.y, ip.z};
          for(int d = 0; d < DIM; ++d)
          {
            // Ordering::byNODES stores all components for one node together.
            const int idx = v * DIM + d;
            (*m_lor_ref_coords)[vdofs[idx]] = ref[d];
          }
        }
      }
    }

    m_lor_ref_factor = ref_factor;
  }

  void populate_lor_dc()
  {
    const std::string lor_name = m_ho_dc.GetCollectionName() + "_lor";

    m_lor_dc = std::make_unique<sidre::MFEMSidreDataCollection>(lor_name, nullptr, false);
    m_lor_dc->SetComm(m_comm);
    m_lor_dc->SetMesh(m_lor_mesh.get());

    m_lor_dc->RegisterField(vol_frac_field_name(m_in.material), m_lor_vf.get());
    m_lor_dc->RegisterField("parent_ho_element", m_lor_parent_id.get());
    m_lor_dc->RegisterField("parent_ref_coords", m_lor_ref_coords.get());
  }

private:
  const Input& m_in;
  sidre::MFEMSidreDataCollection& m_ho_dc;
  MPI_Comm m_comm;
  int m_rank {0};
  bool m_done {false};

  mfem::ParMesh* m_ho_pmesh {nullptr};
  mfem::ParGridFunction* m_ho_pvf {nullptr};

  std::unique_ptr<mfem::H1_FECollection> m_ho_h1_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_ho_h1_fes;
  std::unique_ptr<mfem::ParGridFunction> m_ho_vf_h1;

  std::unique_ptr<mfem::ParMesh> m_lor_mesh;
  std::unique_ptr<mfem::H1_FECollection> m_lor_h1_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_lor_h1_fes;
  std::unique_ptr<mfem::ParGridFunction> m_lor_vf;

  std::unique_ptr<mfem::L2_FECollection> m_lor_parent_id_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_lor_parent_id_fes;
  std::unique_ptr<mfem::ParGridFunction> m_lor_parent_id;

  std::unique_ptr<mfem::L2_FECollection> m_lor_ref_coords_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_lor_ref_coords_fes;
  std::unique_ptr<mfem::ParGridFunction> m_lor_ref_coords;

  int m_lor_ref_factor {1};
  std::unique_ptr<sidre::MFEMSidreDataCollection> m_lor_dc;
};

/// Extracts contour facets and their parent-element metadata from the LOR field.
template <int DIM>
class LorToContourStage
{
public:
  using Point = primal::Point<double, DIM>;

  LorToContourStage(const Input& in, sidre::MFEMSidreDataCollection& lor_dc)
    : m_in(in)
    , m_lor_dc(lor_dc)
    , m_comm(lor_dc.GetComm())
  {
    int rank = 0;
    MPI_Comm_rank(m_comm, &rank);
    m_rank = rank;
  }

  void execute()
  {
    load_and_validate_lor();
    build_lor_blueprint_domain();
    run_marching_cubes();
    build_contour_blueprint_and_primitives();
    write_viz_outputs();
    m_done = true;
  }

  const ContourMeshData<DIM>& output() const
  {
    SLIC_ERROR_IF(!m_done, "LorToContourStage must execute() before accessing output()");
    return m_out;
  }

private:
  static axom::IndexType structured_node_id(axom::IndexType i,
                                            axom::IndexType j,
                                            axom::IndexType k,
                                            axom::IndexType ni_nodes,
                                            axom::IndexType nj_nodes)
  {
    return i + ni_nodes * (j + nj_nodes * k);
  }

  static int find_axis_index(double x, const std::vector<double>& coords, double eps)
  {
    auto it = std::lower_bound(coords.begin(), coords.end(), x);
    if(it != coords.end() && std::abs(*it - x) <= eps)
    {
      return static_cast<int>(std::distance(coords.begin(), it));
    }
    if(it != coords.begin())
    {
      auto it2 = std::prev(it);
      if(std::abs(*it2 - x) <= eps)
      {
        return static_cast<int>(std::distance(coords.begin(), it2));
      }
    }
    return -1;
  }

  void load_and_validate_lor()
  {
    auto* mesh = m_lor_dc.GetMesh();
    SLIC_ERROR_IF(mesh == nullptr, "LOR DataCollection has null mesh");

    m_lor_mesh = as_par_mesh(mesh);
    SLIC_ERROR_IF(m_lor_mesh == nullptr, "Expected ParMesh but LOR mesh is not a ParMesh");

    const std::string vf_name = vol_frac_field_name(m_in.material);
    auto* vf = m_lor_dc.GetField(vf_name);
    SLIC_ERROR_IF(vf == nullptr,
                  axom::fmt::format("Missing field '{}' in LOR DataCollection", vf_name));
    m_lor_vf = as_par_grid_function(vf);
    SLIC_ERROR_IF(m_lor_vf == nullptr,
                  "Expected ParGridFunction but LOR vf is not a ParGridFunction");

    auto* parent_id = m_lor_dc.GetField("parent_ho_element");
    SLIC_ERROR_IF(parent_id == nullptr, "Missing field 'parent_ho_element' in LOR DataCollection");
    m_lor_parent_id = as_par_grid_function(parent_id);
    SLIC_ERROR_IF(m_lor_parent_id == nullptr,
                  "Expected ParGridFunction but 'parent_ho_element' is not a ParGridFunction");

    if(auto* parent_ref = m_lor_dc.GetField("parent_ref_coords"); parent_ref != nullptr)
    {
      m_lor_parent_ref_coords = as_par_grid_function(parent_ref);
    }

    m_lor_h1_fes = dynamic_cast<mfem::ParFiniteElementSpace*>(m_lor_vf->FESpace());
    m_lor_parent_id_fes = dynamic_cast<mfem::ParFiniteElementSpace*>(m_lor_parent_id->FESpace());
    SLIC_ERROR_IF(m_lor_h1_fes == nullptr, "Internal error: expected ParFiniteElementSpace");
    SLIC_ERROR_IF(m_lor_parent_id_fes == nullptr, "Internal error: expected ParFiniteElementSpace");
  }

  void build_lor_blueprint_domain()
  {
    m_lor_mdmesh.reset();
    m_bp_cell_to_ho_element.clear();
    m_bp_cell_to_lor_element.clear();

    // MarchingCubes expects one structured Blueprint domain per MPI rank.
    // This path therefore requires a full, axis-aligned quad or hex block on each rank.
    const int nv = m_lor_mesh->GetNV();
    std::vector<double> xs_all;
    std::vector<double> ys_all;
    std::vector<double> zs_all;
    xs_all.reserve(nv);
    ys_all.reserve(nv);
    if constexpr(DIM == 3)
    {
      zs_all.reserve(nv);
    }

    for(int i = 0; i < nv; ++i)
    {
      const double* v = m_lor_mesh->GetVertex(i);
      xs_all.push_back(v[0]);
      ys_all.push_back(v[1]);
      if constexpr(DIM == 3)
      {
        zs_all.push_back(v[2]);
      }
    }

    auto sort_unique = [](std::vector<double>& a, double eps) {
      std::sort(a.begin(), a.end());
      std::vector<double> out;
      out.reserve(a.size());
      for(double v : a)
      {
        if(out.empty() || std::abs(v - out.back()) > eps)
        {
          out.push_back(v);
        }
      }
      a.swap(out);
    };

    const auto x_minmax = std::minmax_element(xs_all.begin(), xs_all.end());
    const auto y_minmax = std::minmax_element(ys_all.begin(), ys_all.end());
    const double xr = std::max(1.0, std::abs(*x_minmax.second - *x_minmax.first));
    const double yr = std::max(1.0, std::abs(*y_minmax.second - *y_minmax.first));
    const double epsx = 1e-12 * xr;
    const double epsy = 1e-12 * yr;
    sort_unique(xs_all, epsx);
    sort_unique(ys_all, epsy);
    if constexpr(DIM == 3)
    {
      const auto z_minmax = std::minmax_element(zs_all.begin(), zs_all.end());
      const double zr = std::max(1.0, std::abs(*z_minmax.second - *z_minmax.first));
      const double epsz = 1e-12 * zr;
      sort_unique(zs_all, epsz);
    }

    const axom::IndexType ni_nodes = static_cast<axom::IndexType>(xs_all.size());
    const axom::IndexType nj_nodes = static_cast<axom::IndexType>(ys_all.size());
    const axom::IndexType nk_nodes = (DIM == 3) ? static_cast<axom::IndexType>(zs_all.size()) : 1;
    SLIC_ERROR_IF(ni_nodes < 2 || nj_nodes < 2 || (DIM == 3 && nk_nodes < 2),
                  "LOR mesh vertex coordinates do not form a structured grid");

    const axom::IndexType ni = ni_nodes - 1;
    const axom::IndexType nj = nj_nodes - 1;
    const axom::IndexType nk = (DIM == 3) ? (nk_nodes - 1) : 1;

    m_bp_cell_shape[0] = ni;
    m_bp_cell_shape[1] = nj;
    if constexpr(DIM == 3)
    {
      m_bp_cell_shape[2] = nk;
    }

    const axom::IndexType node_count = ni_nodes * nj_nodes * nk_nodes;
    const axom::IndexType cell_count = ni * nj * nk;

    m_ni_nodes = ni_nodes;
    m_nj_nodes = nj_nodes;
    m_nk_nodes = nk_nodes;

    SLIC_ERROR_IF(
      cell_count != m_lor_mesh->GetNE(),
      axom::fmt::format("LOR mesh is not a full structured block: bp_cells={} lor_NE={}",
                        static_cast<long long>(cell_count),
                        static_cast<long long>(m_lor_mesh->GetNE())));

    std::vector<double> xvals(static_cast<std::size_t>(node_count), 0.);
    std::vector<double> yvals(static_cast<std::size_t>(node_count), 0.);
    std::vector<double> zvals;
    if constexpr(DIM == 3)
    {
      zvals.assign(static_cast<std::size_t>(node_count), 0.);
    }
    std::vector<double> vfvals(static_cast<std::size_t>(node_count), 0.);
    std::vector<char> filled(static_cast<std::size_t>(node_count), 0);

    m_lor_xvals.assign(static_cast<std::size_t>(node_count), 0.);
    m_lor_yvals.assign(static_cast<std::size_t>(node_count), 0.);
    if constexpr(DIM == 3)
    {
      m_lor_zvals.assign(static_cast<std::size_t>(node_count), 0.);
    }

    // Map each MFEM vertex into the structured node lattice.
    mfem::Array<int> vdofs;
    for(int vid = 0; vid < nv; ++vid)
    {
      const double* v = m_lor_mesh->GetVertex(vid);
      const int ii = find_axis_index(v[0], xs_all, epsx);
      const int jj = find_axis_index(v[1], ys_all, epsy);
      SLIC_ERROR_IF(ii < 0 || jj < 0, "Failed to map LOR vertex to structured (i,j) index");

      int kk = 0;
      double z = 0.;
      if constexpr(DIM == 3)
      {
        const auto z_minmax = std::minmax_element(zs_all.begin(), zs_all.end());
        const double zr = std::max(1.0, std::abs(*z_minmax.second - *z_minmax.first));
        const double epsz = 1e-12 * zr;
        kk = find_axis_index(v[2], zs_all, epsz);
        SLIC_ERROR_IF(kk < 0, "Failed to map LOR vertex to structured k index");
        z = v[2];
      }

      const axom::IndexType node_id = static_cast<axom::IndexType>(ii) +
        ni_nodes * (static_cast<axom::IndexType>(jj) + nj_nodes * static_cast<axom::IndexType>(kk));

      m_lor_h1_fes->GetVertexDofs(vid, vdofs);
      SLIC_ASSERT(vdofs.Size() == 1);
      const double vf = (*m_lor_vf)(vdofs[0]);

      const std::size_t nid = static_cast<std::size_t>(node_id);
      xvals[nid] = v[0];
      yvals[nid] = v[1];
      if constexpr(DIM == 3)
      {
        zvals[nid] = z;
      }
      vfvals[nid] = vf;
      filled[nid] = 1;

      m_lor_xvals[nid] = v[0];
      m_lor_yvals[nid] = v[1];
      if constexpr(DIM == 3)
      {
        m_lor_zvals[nid] = z;
      }
    }

    // A missing node means the local mesh is not a full structured block.
    for(std::size_t i = 0; i < filled.size(); ++i)
    {
      SLIC_ERROR_IF(filled[i] == 0, "Structured node lattice has missing vertices");
    }

    // Map Blueprint cell IDs to LOR elements and their parent HO elements.
    m_bp_cell_to_ho_element.assign(static_cast<std::size_t>(cell_count), -1);
    std::vector<int> cell_to_lor_elem(static_cast<std::size_t>(cell_count), -1);
    m_bp_cell_to_lor_element.assign(static_cast<std::size_t>(cell_count), -1);

    mfem::Array<int> verts;
    mfem::Array<int> elem_vdofs;
    for(int e = 0; e < m_lor_mesh->GetNE(); ++e)
    {
      m_lor_mesh->GetElementVertices(e, verts);
      const int ncorner = (DIM == 2) ? 4 : 8;
      SLIC_ERROR_IF(verts.Size() != ncorner, "Unexpected LOR element corner count");

      int imin = axom::numeric_limits<int>::max();
      int jmin = axom::numeric_limits<int>::max();
      int kmin = axom::numeric_limits<int>::max();

      for(int c = 0; c < ncorner; ++c)
      {
        const double* v = m_lor_mesh->GetVertex(verts[c]);
        const int ii = find_axis_index(v[0], xs_all, epsx);
        const int jj = find_axis_index(v[1], ys_all, epsy);
        SLIC_ERROR_IF(ii < 0 || jj < 0, "Failed to map LOR element vertex to (i,j)");
        imin = std::min(imin, ii);
        jmin = std::min(jmin, jj);
        if constexpr(DIM == 3)
        {
          const auto z_minmax = std::minmax_element(zs_all.begin(), zs_all.end());
          const double zr = std::max(1.0, std::abs(*z_minmax.second - *z_minmax.first));
          const double epsz = 1e-12 * zr;
          const int kk = find_axis_index(v[2], zs_all, epsz);
          SLIC_ERROR_IF(kk < 0, "Failed to map LOR element vertex to k");
          kmin = std::min(kmin, kk);
        }
      }

      const axom::IndexType ci = static_cast<axom::IndexType>(imin);
      const axom::IndexType cj = static_cast<axom::IndexType>(jmin);
      const axom::IndexType ck = (DIM == 3) ? static_cast<axom::IndexType>(kmin) : 0;

      const axom::IndexType cell_id = ci + ni * (cj + nj * ck);
      SLIC_ERROR_IF(cell_id < 0 || cell_id >= cell_count, "Computed cell id out of range");
      const std::size_t cid = static_cast<std::size_t>(cell_id);
      SLIC_ERROR_IF(cell_to_lor_elem[cid] != -1,
                    "Multiple LOR elements mapped to same structured cell");
      cell_to_lor_elem[cid] = e;

      m_lor_parent_id_fes->GetElementVDofs(e, elem_vdofs);
      SLIC_ASSERT(elem_vdofs.Size() == 1);
      const int ho_elem = static_cast<int>((*m_lor_parent_id)[elem_vdofs[0]] + 0.5);
      m_bp_cell_to_ho_element[cid] = ho_elem;
      m_bp_cell_to_lor_element[cid] = e;
    }

    for(std::size_t cid = 0; cid < m_bp_cell_to_ho_element.size(); ++cid)
    {
      SLIC_ERROR_IF(cell_to_lor_elem[cid] < 0, "Structured cell lattice has missing LOR elements");
    }

    // Each MPI rank contributes one Blueprint domain.
    conduit::Node& dom = m_lor_mdmesh.append();
    dom.reset();
    dom["state/domain_id"] = m_rank;

    dom["coordsets/coords/type"] = "explicit";
    dom["coordsets/coords/values/x"].set(xvals);
    dom["coordsets/coords/values/y"].set(yvals);
    if constexpr(DIM == 3)
    {
      dom["coordsets/coords/values/z"].set(zvals);
    }

    dom["topologies/mesh/type"] = "structured";
    dom["topologies/mesh/coordset"] = "coords";
    dom["topologies/mesh/elements/dims/i"] = static_cast<long long>(ni);
    dom["topologies/mesh/elements/dims/j"] = static_cast<long long>(nj);
    if constexpr(DIM == 3)
    {
      dom["topologies/mesh/elements/dims/k"] = static_cast<long long>(nk);
    }

    dom["fields/vf/association"] = "vertex";
    dom["fields/vf/topology"] = "mesh";
    dom["fields/vf/values"].set(vfvals);

    // Keep parent IDs in the Blueprint mesh so contour facets can recover their provenance.
    std::vector<long long> parent_elem_vals(m_bp_cell_to_ho_element.begin(),
                                            m_bp_cell_to_ho_element.end());
    dom["fields/parent_ho_element/association"] = "element";
    dom["fields/parent_ho_element/topology"] = "mesh";
    dom["fields/parent_ho_element/values"].set(parent_elem_vals);
  }

  void run_marching_cubes()
  {
    m_mc = std::make_unique<axom::quest::MarchingCubes>(
      m_in.policy,
      axom::policyToDefaultAllocatorID(m_in.policy),
      axom::quest::MarchingCubesDataParallelism::byPolicy);
    m_mc->setMesh(m_lor_mdmesh, "mesh");
    m_mc->setFunctionField("vf");
    m_mc->computeIsocontour(m_in.isovalue);

    m_local_facets = m_mc->getContourFacetCount();
    m_global_facets = m_local_facets;
#ifdef AXOM_USE_MPI
    {
      long long lf = static_cast<long long>(m_local_facets);
      long long gf = 0;
      MPI_Allreduce(&lf, &gf, 1, MPI_LONG_LONG, MPI_SUM, m_comm);
      m_global_facets = static_cast<axom::IndexType>(gf);
    }
#endif
    SLIC_INFO_ROOT(axom::fmt::format("MarchingCubes contour facets: local={}, global={}",
                                     m_local_facets,
                                     m_global_facets));
  }

  void build_contour_blueprint_and_primitives()
  {
    m_out.mdmesh.reset();
    m_out.primitives.clear();

    conduit::Node& dom = m_out.mdmesh.append();
    dom.reset();
    dom["state/domain_id"] = m_rank;

    const auto facet_corners = m_mc->getContourFacetCorners();
    const auto node_coords = m_mc->getContourNodeCoords();
    const auto facet_dom_ids = m_mc->getContourFacetDomainIds();
    const auto facet_parents = m_mc->getContourFacetParents();

    const axom::IndexType facet_count = m_mc->getContourFacetCount();
    const axom::IndexType soup_node_count = facet_count * DIM;

    std::vector<double> xs(static_cast<std::size_t>(soup_node_count));
    std::vector<double> ys(static_cast<std::size_t>(soup_node_count));
    std::vector<double> zs;
    if constexpr(DIM == 3)
    {
      zs.resize(static_cast<std::size_t>(soup_node_count));
    }

    // Duplicate vertices for each facet. A physical vertex on an HO element boundary can
    // have different reference coordinates in each neighboring element.
    std::vector<long long> conn(static_cast<std::size_t>(facet_count * DIM));
    for(axom::IndexType f = 0; f < facet_count; ++f)
    {
      for(int c = 0; c < DIM; ++c)
      {
        conn[static_cast<std::size_t>(f * DIM + c)] = static_cast<long long>(f * DIM + c);
      }
    }

    std::vector<long long> parent_cell(static_cast<std::size_t>(facet_count));
    std::vector<long long> parent_domain(static_cast<std::size_t>(facet_count));
    std::vector<long long> parent_ho_element(static_cast<std::size_t>(facet_count));
    std::vector<long long> primitive_id(static_cast<std::size_t>(facet_count));
    std::vector<long long> owning_rank(static_cast<std::size_t>(facet_count), m_rank);

    const double nan = axom::numeric_limits<double>::quiet_NaN();
    std::vector<double> iso_x(static_cast<std::size_t>(soup_node_count), nan);
    std::vector<double> iso_y(static_cast<std::size_t>(soup_node_count), nan);
    std::vector<double> iso_z;
    if constexpr(DIM == 3)
    {
      iso_z.assign(static_cast<std::size_t>(soup_node_count), nan);
    }
    std::vector<long long> iso_valid(static_cast<std::size_t>(soup_node_count), 0);

    // Copy facet vertices and attach their source cell, source domain, and owning rank.
    m_out.primitives.reserve(static_cast<std::size_t>(facet_count));
    for(axom::IndexType f = 0; f < facet_count; ++f)
    {
      const axom::IndexType pc = facet_parents[f];
      parent_cell[static_cast<std::size_t>(f)] = static_cast<long long>(pc);
      parent_domain[static_cast<std::size_t>(f)] = static_cast<long long>(facet_dom_ids[f]);
      primitive_id[static_cast<std::size_t>(f)] = static_cast<long long>(f);

      long long ho_elem = -1;
      int lor_elem = -1;
      if(pc >= 0 && pc < static_cast<axom::IndexType>(m_bp_cell_to_ho_element.size()))
      {
        const std::size_t cid = static_cast<std::size_t>(pc);
        ho_elem = static_cast<long long>(m_bp_cell_to_ho_element[cid]);
        lor_elem = m_bp_cell_to_lor_element[cid];
      }
      parent_ho_element[static_cast<std::size_t>(f)] = ho_elem;

      typename ContourMeshData<DIM>::Primitive prim;
      prim.primitive_id = f;
      prim.parent_ho_element = static_cast<int>(ho_elem);
      prim.owning_rank = m_rank;

      for(int c = 0; c < DIM; ++c)
      {
        const axom::IndexType nid = facet_corners(f, c);
        const double px = node_coords(nid, 0);
        const double py = node_coords(nid, 1);
        const double pz = (DIM == 3) ? node_coords(nid, 2) : 0.;

        const std::size_t out_nid = static_cast<std::size_t>(f * DIM + c);
        xs[out_nid] = px;
        ys[out_nid] = py;
        if constexpr(DIM == 3)
        {
          zs[out_nid] = pz;
        }

        for(int d = 0; d < DIM; ++d)
        {
          prim.phys[c][d] = node_coords(nid, d);
        }

        if(m_lor_parent_ref_coords != nullptr && lor_elem >= 0)
        {
          Point iso;
          bool ok = compute_iso_coord_from_parent_cell(pc, lor_elem, prim.phys[c], iso);
          if(ok)
          {
            iso_x[out_nid] = iso[0];
            iso_y[out_nid] = iso[1];
            if constexpr(DIM == 3)
            {
              iso_z[out_nid] = iso[2];
            }
            iso_valid[out_nid] = 1;
          }
        }
      }

      // Do not pass zero-length segments or zero-area triangles to stage 3.
      constexpr double deg_eps2 = 1e-28;
      bool degenerate = false;
      if constexpr(DIM == 2)
      {
        const auto v = prim.phys[1] - prim.phys[0];
        degenerate = v.squared_norm() <= deg_eps2;
      }
      else
      {
        const auto a = prim.phys[1] - prim.phys[0];
        const auto bvec = prim.phys[2] - prim.phys[0];
        using Vec3 = primal::Vector<double, 3>;
        const auto cr = Vec3::cross_product(a, bvec);
        degenerate = cr.squared_norm() <= deg_eps2;
      }

      if(!degenerate)
      {
        m_out.primitives.push_back(prim);
      }
    }

    SLIC_INFO_ROOT(axom::fmt::format("Nondegenerate contour facets available to stage 3: {}",
                                     static_cast<long long>(m_out.primitives.size())));

    dom["coordsets/coords/type"] = "explicit";
    dom["coordsets/coords/values/x"].set(xs);
    dom["coordsets/coords/values/y"].set(ys);
    if constexpr(DIM == 3)
    {
      dom["coordsets/coords/values/z"].set(zs);
    }

    dom["topologies/mesh/type"] = "unstructured";
    dom["topologies/mesh/coordset"] = "coords";
    dom["topologies/mesh/elements/shape"] = (DIM == 2) ? "line" : "tri";
    dom["topologies/mesh/elements/connectivity"].set(conn);

    dom["fields/parent_cell/association"] = "element";
    dom["fields/parent_cell/topology"] = "mesh";
    dom["fields/parent_cell/values"].set(parent_cell);

    dom["fields/parent_domain/association"] = "element";
    dom["fields/parent_domain/topology"] = "mesh";
    dom["fields/parent_domain/values"].set(parent_domain);

    dom["fields/parent_ho_element/association"] = "element";
    dom["fields/parent_ho_element/topology"] = "mesh";
    dom["fields/parent_ho_element/values"].set(parent_ho_element);

    dom["fields/primitive_id/association"] = "element";
    dom["fields/primitive_id/topology"] = "mesh";
    dom["fields/primitive_id/values"].set(primitive_id);

    dom["fields/owning_rank/association"] = "element";
    dom["fields/owning_rank/topology"] = "mesh";
    dom["fields/owning_rank/values"].set(owning_rank);

    dom["fields/iso_coord/association"] = "vertex";
    dom["fields/iso_coord/topology"] = "mesh";
    dom["fields/iso_coord/values/x"].set(iso_x);
    dom["fields/iso_coord/values/y"].set(iso_y);
    if constexpr(DIM == 3)
    {
      dom["fields/iso_coord/values/z"].set(iso_z);
    }

    dom["fields/iso_valid/association"] = "vertex";
    dom["fields/iso_valid/topology"] = "mesh";
    dom["fields/iso_valid/values"].set(iso_valid);
  }

  bool compute_iso_coord_from_parent_cell(axom::IndexType parent_cell,
                                          int lor_elem,
                                          const Point& phys,
                                          Point& iso) const
  {
    if(parent_cell < 0 ||
       parent_cell >= static_cast<axom::IndexType>(m_bp_cell_to_lor_element.size()) ||
       m_lor_parent_ref_coords == nullptr)
    {
      return false;
    }

    const axom::IndexType ni = m_bp_cell_shape[0];
    const axom::IndexType nj = m_bp_cell_shape[1];

    const axom::IndexType ci = parent_cell % ni;
    const axom::IndexType tmp = parent_cell / ni;
    const axom::IndexType cj = tmp % nj;
    const axom::IndexType ck = (DIM == 3) ? (tmp / nj) : 0;

    const axom::IndexType ni_nodes = m_ni_nodes;
    const axom::IndexType nj_nodes = m_nj_nodes;
    if constexpr(DIM == 3)
    {
      AXOM_UNUSED_VAR(m_nk_nodes);
    }

    auto corner_phys = [&](int corner) -> Point {
      axom::IndexType ii = 0, jj = 0, kk = 0;
      if constexpr(DIM == 2)
      {
        switch(corner)
        {
        case 0:
          ii = ci;
          jj = cj;
          break;
        case 1:
          ii = ci + 1;
          jj = cj;
          break;
        case 2:
          ii = ci + 1;
          jj = cj + 1;
          break;
        case 3:
          ii = ci;
          jj = cj + 1;
          break;
        default:
          ii = ci;
          jj = cj;
          break;
        }
        kk = 0;
      }
      else
      {
        switch(corner)
        {
        case 0:
          ii = ci;
          jj = cj;
          kk = ck;
          break;
        case 1:
          ii = ci + 1;
          jj = cj;
          kk = ck;
          break;
        case 2:
          ii = ci + 1;
          jj = cj + 1;
          kk = ck;
          break;
        case 3:
          ii = ci;
          jj = cj + 1;
          kk = ck;
          break;
        case 4:
          ii = ci;
          jj = cj;
          kk = ck + 1;
          break;
        case 5:
          ii = ci + 1;
          jj = cj;
          kk = ck + 1;
          break;
        case 6:
          ii = ci + 1;
          jj = cj + 1;
          kk = ck + 1;
          break;
        case 7:
          ii = ci;
          jj = cj + 1;
          kk = ck + 1;
          break;
        default:
          ii = ci;
          jj = cj;
          kk = ck;
          break;
        }
      }

      const axom::IndexType nid = structured_node_id(ii, jj, kk, ni_nodes, nj_nodes);
      Point p;
      const std::size_t idx = static_cast<std::size_t>(nid);
      p[0] = m_lor_xvals[idx];
      p[1] = m_lor_yvals[idx];
      if constexpr(DIM == 3)
      {
        p[2] = m_lor_zvals[idx];
      }
      return p;
    };

    const int ncorner = (DIM == 2) ? 4 : 8;
    std::array<Point, 8> cell_corners {
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
    };
    for(int c = 0; c < ncorner; ++c)
    {
      cell_corners[c] = corner_phys(c);
    }

    // Read the LOR corners in the parent HO element's reference coordinates.
    std::array<Point, 8> iso_corner {
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
      Point {},
    };
    {
      mfem::Array<int> vdofs;
      m_lor_parent_ref_coords->FESpace()->GetElementVDofs(lor_elem, vdofs);
      SLIC_ERROR_IF(vdofs.Size() != ncorner * DIM,
                    "Unexpected dof count for parent_ref_coords field");
      for(int v = 0; v < ncorner; ++v)
      {
        for(int d = 0; d < DIM; ++d)
        {
          iso_corner[v][d] = (*m_lor_parent_ref_coords)[vdofs[v * DIM + d]];
        }
      }
    }

    struct Edge
    {
      int a;
      int b;
    };

    const std::array<Edge, 4> edges2d {{{0, 1}, {1, 2}, {2, 3}, {3, 0}}};
    const std::array<Edge, 12> edges3d {
      {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6}, {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}}};

    double best_d2 = axom::numeric_limits<double>::infinity();
    double best_t = 0.;
    int best_a = -1;
    int best_b = -1;

    auto consider_edge = [&](int a, int b) {
      const auto pa = cell_corners[a];
      const auto pb = cell_corners[b];
      const auto ab = pb - pa;
      const double ab2 = ab.squared_norm();
      if(ab2 <= 0.)
      {
        return;
      }
      const auto ap = phys - pa;
      double t = primal::Vector<double, DIM>::dot_product(ap, ab) / ab2;
      t = std::max(0., std::min(1., t));
      const auto proj = pa + t * ab;
      const double d2 = (phys - proj).squared_norm();
      if(d2 < best_d2)
      {
        best_d2 = d2;
        best_t = t;
        best_a = a;
        best_b = b;
      }
    };

    if constexpr(DIM == 2)
    {
      for(const auto& e : edges2d)
      {
        consider_edge(e.a, e.b);
      }
    }
    else
    {
      for(const auto& e : edges3d)
      {
        consider_edge(e.a, e.b);
      }
    }

    // MarchingCubes places contour vertices on cell edges.
    // Reject points farther than roundoff from every edge.
    double diag2 = 0.;
    for(int c = 0; c < ncorner; ++c)
    {
      diag2 = std::max(diag2, (cell_corners[c] - cell_corners[0]).squared_norm());
    }
    const double eps2 = 1e-24 * std::max(diag2, 1e-30);
    if(!(best_d2 <= eps2))
    {
      return false;
    }

    // Number the LOR cell corners in the unit reference cell.
    auto corner_ref = [&](int c) -> Point {
      Point r;
      if constexpr(DIM == 2)
      {
        switch(c)
        {
        case 0:
          r[0] = 0.;
          r[1] = 0.;
          break;
        case 1:
          r[0] = 1.;
          r[1] = 0.;
          break;
        case 2:
          r[0] = 1.;
          r[1] = 1.;
          break;
        case 3:
          r[0] = 0.;
          r[1] = 1.;
          break;
        default:
          r[0] = 0.;
          r[1] = 0.;
          break;
        }
      }
      else
      {
        switch(c)
        {
        case 0:
          r[0] = 0.;
          r[1] = 0.;
          r[2] = 0.;
          break;
        case 1:
          r[0] = 1.;
          r[1] = 0.;
          r[2] = 0.;
          break;
        case 2:
          r[0] = 1.;
          r[1] = 1.;
          r[2] = 0.;
          break;
        case 3:
          r[0] = 0.;
          r[1] = 1.;
          r[2] = 0.;
          break;
        case 4:
          r[0] = 0.;
          r[1] = 0.;
          r[2] = 1.;
          break;
        case 5:
          r[0] = 1.;
          r[1] = 0.;
          r[2] = 1.;
          break;
        case 6:
          r[0] = 1.;
          r[1] = 1.;
          r[2] = 1.;
          break;
        case 7:
          r[0] = 0.;
          r[1] = 1.;
          r[2] = 1.;
          break;
        default:
          r[0] = 0.;
          r[1] = 0.;
          r[2] = 0.;
          break;
        }
      }
      return r;
    };

    const Point ra = corner_ref(best_a);
    const Point rb = corner_ref(best_b);
    const Point r = ra + best_t * (rb - ra);

    // Interpolate the parent HO coordinates from the LOR cell corners.
    if constexpr(DIM == 2)
    {
      const double u = r[0];
      const double v = r[1];
      const double w0 = (1. - u) * (1. - v);
      const double w1 = u * (1. - v);
      const double w2 = u * v;
      const double w3 = (1. - u) * v;
      for(int d = 0; d < DIM; ++d)
      {
        iso[d] = w0 * iso_corner[0][d] + w1 * iso_corner[1][d] + w2 * iso_corner[2][d] +
          w3 * iso_corner[3][d];
      }
    }
    else
    {
      const double u = r[0];
      const double v = r[1];
      const double w = r[2];
      const double w000 = (1. - u) * (1. - v) * (1. - w);
      const double w100 = u * (1. - v) * (1. - w);
      const double w110 = u * v * (1. - w);
      const double w010 = (1. - u) * v * (1. - w);
      const double w001 = (1. - u) * (1. - v) * w;
      const double w101 = u * (1. - v) * w;
      const double w111 = u * v * w;
      const double w011 = (1. - u) * v * w;
      for(int d = 0; d < DIM; ++d)
      {
        iso[d] = w000 * iso_corner[0][d] + w100 * iso_corner[1][d] + w110 * iso_corner[2][d] +
          w010 * iso_corner[3][d] + w001 * iso_corner[4][d] + w101 * iso_corner[5][d] +
          w111 * iso_corner[6][d] + w011 * iso_corner[7][d];
      }
    }

    return true;
  }

  void write_viz_outputs()
  {
    if(m_in.viz_prefix.empty())
    {
      return;
    }

    // Save the structured Blueprint mesh passed to MarchingCubes.
    save_blueprint_mesh(m_lor_mdmesh, m_in.viz_prefix + "_lor_input", m_comm);

    {
      // Save the physical MFEM mesh with its volume fraction and parent metadata.
      const axom::Path p(m_in.viz_prefix);
      const std::string out_dir = p.dirName();
      const std::string base = p.baseName();

      sidre::MFEMSidreDataCollection dc(base + "_lor", nullptr, false);
      // Parallel output requires SetComm before SetMesh.
      dc.SetComm(m_comm);
      dc.SetPrefixPath(out_dir);
      dc.SetMesh(m_lor_mesh);
      dc.RegisterField("vf", m_lor_vf);
      dc.RegisterField("parent_ho_element", m_lor_parent_id);
      if(m_lor_parent_ref_coords != nullptr)
      {
        dc.RegisterField("parent_ref_coords", m_lor_parent_ref_coords);
      }
      dc.Save();
    }

    // Save the contour facets and their provenance fields.
    save_blueprint_mesh(m_out.mdmesh, m_in.viz_prefix + "_contour", m_comm);
  }

private:
  const Input& m_in;
  sidre::MFEMSidreDataCollection& m_lor_dc;
  MPI_Comm m_comm;
  int m_rank {0};
  bool m_done {false};

  mfem::ParMesh* m_lor_mesh {nullptr};
  mfem::ParGridFunction* m_lor_vf {nullptr};
  mfem::ParGridFunction* m_lor_parent_id {nullptr};
  mfem::ParGridFunction* m_lor_parent_ref_coords {nullptr};
  mfem::ParFiniteElementSpace* m_lor_h1_fes {nullptr};
  mfem::ParFiniteElementSpace* m_lor_parent_id_fes {nullptr};

  conduit::Node m_lor_mdmesh;
  std::unique_ptr<axom::quest::MarchingCubes> m_mc;
  axom::IndexType m_local_facets {0};
  axom::IndexType m_global_facets {0};

  axom::StackArray<axom::IndexType, DIM> m_bp_cell_shape {};
  std::vector<int> m_bp_cell_to_ho_element;
  std::vector<int> m_bp_cell_to_lor_element;

  axom::IndexType m_ni_nodes {0};
  axom::IndexType m_nj_nodes {0};
  axom::IndexType m_nk_nodes {0};
  std::vector<double> m_lor_xvals;
  std::vector<double> m_lor_yvals;
  std::vector<double> m_lor_zvals;

  ContourMeshData<DIM> m_out;
};

template <int DIM>
/// Stub for rank-local contour queries. It currently returns one miss per ray.
class ContourBVHRayQueryStage
{
public:
  using Point = primal::Point<double, DIM>;
  using Vector = primal::Vector<double, DIM>;
  using Ray = primal::Ray<double, DIM>;

  struct RayHit
  {
    bool hit {false};
    double t {axom::numeric_limits<double>::infinity()};
    Point position;
    int element_rank {-1};
    int parent_ho_element {-1};
    axom::IndexType primitive_id {-1};
  };

  explicit ContourBVHRayQueryStage(RuntimePolicy policy, MPI_Comm comm)
    : m_policy(policy)
    , m_comm(comm)
  {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    m_rank = rank;
  }

  void build(const std::vector<typename ContourMeshData<DIM>::Primitive>& prims)
  {
    AXOM_UNUSED_VAR(prims);
    m_built = true;

    const auto eff = effective_policy_or_seq(m_policy, "BVH + ray/triangle");
    AXOM_UNUSED_VAR(eff);

    // TODO: Build a rank-local spin::BVH over the contour segments or triangles.
  }

  std::vector<RayHit> query(const std::vector<Ray>& rays) const
  {
    SLIC_ERROR_IF(!m_built, "ContourBVHRayQueryStage must build() before query().");

    // TODO: Traverse the BVH, test candidate facets, and reduce the closest hits across ranks.
    std::vector<RayHit> hits(rays.size());
    return hits;
  }

private:
  RuntimePolicy m_policy {RuntimePolicy::seq};
  MPI_Comm m_comm;
  int m_rank {0};
  bool m_built {false};
};

template <int DIM>
int run_dim(const Input& in, sidre::MFEMSidreDataCollection& dc)
{
  int rank = 0;
  MPI_Comm_rank(dc.GetComm(), &rank);

  HoL2ToLorH1Stage<DIM> stage1(in, dc);
  stage1.execute();

  auto& lor_dc = stage1.lor_dc();

  LorToContourStage<DIM> stage2(in, lor_dc);
  stage2.execute();

  // Every rank generates the same rays. Stage 3 currently returns only misses.
  std::vector<typename ContourBVHRayQueryStage<DIM>::Ray> rays;
  rays.reserve(static_cast<std::size_t>(in.num_rays));
  {
    std::mt19937 gen(static_cast<std::mt19937::result_type>(in.seed));
    primal::BoundingBox<double, DIM> bbox;
    const mfem::Mesh* mesh = dc.GetMesh();
    const int nv = mesh->GetNV();
    for(int i = 0; i < nv; ++i)
    {
      const double* v = mesh->GetVertex(i);
      typename ContourBVHRayQueryStage<DIM>::Point p;
      for(int d = 0; d < DIM; ++d)
      {
        p[d] = v[d];
      }
      bbox.addPoint(p);
    }
    const auto origin = point_from_vec_or_center<DIM>(in.origin, bbox);
    for(int i = 0; i < in.num_rays; ++i)
    {
      rays.emplace_back(origin, random_unit_direction<DIM>(gen));
    }
  }

  ContourBVHRayQueryStage<DIM> stage3(in.policy, dc.GetComm());
  stage3.build(stage2.output().primitives);
  const auto hits = stage3.query(rays);

  // Rank 0 writes results.
  if(rank == 0)
  {
    std::ofstream os(in.output);
    SLIC_ERROR_IF(!os, axom::fmt::format("Failed to open output file '{}'", in.output));

    os << "ray_id,hit,t,origin_x,origin_y,origin_z,dir_x,dir_y,dir_z,x,y,z,"
          "element_rank,element_local_id,element_global_id,iso_x,iso_y,iso_z,primitive_id\n";

    for(int i = 0; i < in.num_rays; ++i)
    {
      const auto& ray = rays[i];
      const auto& hit = hits[i];

      os << i << ",";
      os << (hit.hit ? 1 : 0) << ",";

      if(hit.hit)
      {
        os << hit.t << ",";
      }
      else
      {
        os << ",";
      }

      const double ox = ray.origin()[0];
      const double oy = ray.origin()[1];
      const double oz = (DIM == 3) ? ray.origin()[2] : 0.;
      os << ox << "," << oy << "," << oz << ",";

      const double dx = ray.direction()[0];
      const double dy = ray.direction()[1];
      const double dz = (DIM == 3) ? ray.direction()[2] : 0.;
      os << dx << "," << dy << "," << dz << ",";

      if(hit.hit)
      {
        const double x = hit.position[0];
        const double y = hit.position[1];
        const double z = (DIM == 3) ? hit.position[2] : 0.;
        os << x << "," << y << "," << z << ",";
      }
      else
      {
        os << ",,,";
      }

      // The CSV schema calls this element_local_id. It contains the parent HO element ID.
      os << hit.element_rank << "," << hit.parent_ho_element << ",-1,";

      // Stage 3 does not compute HO reference coordinates yet.
      os << ",,,";

      os << hit.primitive_id << "\n";
    }
  }

  return 0;
}

}  // namespace

int main(int argc, char** argv)
{
  axom::utilities::raii::MPIWrapper mpi_raii_wrapper(argc, argv);
  axom::slic::SimpleLogger logger(axom::slic::message::Info);
  axom::slic::setIsRoot(mpi_raii_wrapper.my_rank() == 0);

  Input in;
  axom::CLI::App app {
    "Ray intersection queries against high-order MFEM volume-fraction interfaces"};
  in.parse(app);
  app.get_formatter()->column_width(40);

  try
  {
    app.parse(argc, argv);
  }
  catch(const axom::CLI::ParseError& e)
  {
    int retval = app.exit(e);
    return retval;
  }

  int rc = 0;
  {
    sidre::MFEMSidreDataCollection dc(in.collection);
    dc.SetComm(MPI_COMM_WORLD);
    dc.Load(in.input, in.protocol);

    const mfem::Mesh* mesh = dc.GetMesh();
    SLIC_ERROR_IF(mesh == nullptr, "Failed to load mesh from input");

    const int dim = mesh->Dimension();
    if(dim == 2)
    {
      rc = run_dim<2>(in, dc);
    }
    else if(dim == 3)
    {
      rc = run_dim<3>(in, dc);
    }
    else
    {
      SLIC_WARNING_ROOT(axom::fmt::format("Unsupported mesh dimension {}", dim));
      rc = 2;
    }
  }

  return rc;
}
