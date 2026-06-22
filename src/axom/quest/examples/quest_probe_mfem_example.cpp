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
#include "axom/core/utilities/RAII.hpp"
#include "axom/slic.hpp"
#include "axom/slic/core/SimpleLogger.hpp"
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
#include <cmath>
#include <cstddef>
#include <fstream>
#include <functional>
#include <limits>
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
  std::string protocol {"sidre_hdf5"};

  std::string material {"steel"};
  double isovalue {0.5};

  // LOR factor: 0 means use the HO (projected H1) polynomial order; 1 means one LOR cell per HO element.
  int lor_factor {0};
  std::string lor_basis {"closed_uniform"};  // "closed_uniform" | "gll"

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
      ->description("Input MFEMSidre .root file (from quest_shaping_driver_ex)")
      ->check(axom::CLI::ExistingFile)
      ->required();

    app.add_option("--collection", collection)
      ->description("MFEMSidre collection name within the file")
      ->capture_default_str();

    app.add_option("--protocol", protocol)
      ->description("MFEMSidre load protocol (typically 'sidre_hdf5')")
      ->capture_default_str();

    app.add_option("--material", material)
      ->description("Target material name; resolves field vol_frac_<material>")
      ->capture_default_str();

    app.add_option("--isovalue", isovalue)
      ->description("Interface isovalue for the material volume fraction")
      ->capture_default_str()
      ->check(axom::CLI::Range(0., 1.));

    app.add_option("--lor-factor", lor_factor)
      ->description(
        "Low-order refinement factor per HO element per dimension (0 uses HO polynomial order; 1 "
        "is one LOR cell per HO element)")
      ->capture_default_str()
      ->check(axom::CLI::NonNegativeNumber);

    app.add_option("--lor-basis", lor_basis)
      ->description("LOR refinement vertex placement: 'gll' (Gauss-Lobatto) or 'closed_uniform'")
      ->capture_default_str();

    app.add_option("--num-rays", num_rays)
      ->description("Number of rays to generate (replicated on all ranks)")
      ->capture_default_str()
      ->check(axom::CLI::PositiveNumber);

    app.add_option("--seed", seed)
      ->description("Random seed for deterministic ray direction generation")
      ->capture_default_str();

    app.add_option("--origin", origin)
      ->description("Ray origin as 2 or 3 doubles; defaults to mesh bounding-box center")
      ->expected(0, 3);

    {
      std::map<std::string, RuntimePolicy> policyMap {{"seq", RuntimePolicy::seq}};
      app.add_option("--policy", policy)
        ->description("Execution policy (v1 supports 'seq' only)")
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(policyMap, axom::CLI::ignore_case));
    }

    app.add_option("--output", output)
      ->description("Output CSV filename (rank 0 writes)")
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
    // Normalizing a 3D Gaussian vector yields a uniform direction on S^2.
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
class ProbeHighOrderFieldQuery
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
    int element_local_id {-1};
    axom::IndexType primitive_id {-1};
  };

  struct ContourPrimitive
  {
    axom::IndexType primitive_id {-1};
    int element_local_id {-1};
    std::array<Point, DIM> phys;
  };

  ProbeHighOrderFieldQuery(const Input& in, sidre::MFEMSidreDataCollection& dc, MPI_Comm comm)
    : m_in(in)
    , m_dc(dc)
    , m_comm(comm)
  {
    MPI_Comm_rank(m_comm, &m_rank);
  }

  void initialize()
  {
    load_and_validate();
    project_volume_fraction();
    build_lor_mesh_from_ho();
    build_lor_blueprint();
    run_marching_cubes();
    write_viz_outputs();
    build_contour_primitives();
    compute_bbox_and_origin();
    m_initialized = true;
  }

  std::vector<RayHit> query(const std::vector<Ray>& rays) const
  {
    SLIC_ERROR_IF(!m_initialized, "Must call initialize() before query().");

    // TODO): Build BVH, do intersections, and MPI-reduce first hits.
    std::vector<RayHit> hits(rays.size());
    return hits;
  }

  const Point& default_origin() const { return m_origin; }

private:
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

  void load_and_validate()
  {
    m_mesh = m_dc.GetMesh();
    SLIC_ERROR_IF(m_mesh == nullptr, "Loaded DataCollection has null mesh");

    check_supported_element_geometry<DIM>(m_mesh);

    const std::string field_name = vol_frac_field_name(m_in.material);
    m_vf = m_dc.GetField(field_name);
    SLIC_ERROR_IF(m_vf == nullptr,
                  axom::fmt::format("Missing field '{}' in DataCollection", field_name));

    m_pmesh = as_par_mesh(m_mesh);
    m_pvf = as_par_grid_function(m_vf);
    SLIC_ERROR_IF(m_pmesh == nullptr, "Expected ParMesh (MFEM_USE_MPI) but mesh is not a ParMesh");
    SLIC_ERROR_IF(m_pvf == nullptr, "Expected ParGridFunction but field is not a ParGridFunction");
  }

  void project_volume_fraction()
  {
    // Mass-project the (likely discontinuous) volume fraction into a continuous H1 space.
    const int order_l2 = m_pvf->FESpace()->GetFE(0)->GetOrder();
    m_h1_fec = std::make_unique<mfem::H1_FECollection>(order_l2, DIM);
    m_h1_fes = std::make_unique<mfem::ParFiniteElementSpace>(m_pmesh, m_h1_fec.get());
    m_vf_h1 = std::make_unique<mfem::ParGridFunction>(m_h1_fes.get());

    mfem::GridFunctionCoefficient vf_coeff(m_pvf);

    // Assemble mass matrix
    mfem::ParBilinearForm m(m_h1_fes.get());
    m.AddDomainIntegrator(new mfem::MassIntegrator());
    m.Assemble();
    m.Finalize();

    // Assemble RHS b_i = \int phi_i * vf_in
    mfem::ParLinearForm b(m_h1_fes.get());
    b.AddDomainIntegrator(new mfem::DomainLFIntegrator(vf_coeff));
    b.Assemble();

    // Reduce to the true-dof linear system
    mfem::Array<int> empty_tdof_list;
    mfem::OperatorPtr A;
    mfem::Vector X, B;
    m.FormLinearSystem(empty_tdof_list, *m_vf_h1, b, A, X, B);

    // BoomerAMG preconditioner on the assembled mass matrix
    mfem::HypreBoomerAMG amg(*A.As<mfem::HypreParMatrix>());
    amg.SetPrintLevel(0);

    // Solve M x = b (CG + AMG); mass matrix is symmetric positive definite
    mfem::CGSolver cg(m_comm);
    cg.SetOperator(*A);
    cg.SetRelTol(1e-12);
    cg.SetAbsTol(0.0);
    cg.SetMaxIter(200);
    cg.SetPrintLevel(0);
    cg.SetPreconditioner(amg);
    cg.Mult(B, X);

    // Distribute the true-dof solution back into the ParGridFunction.
    m.RecoverFEMSolution(X, b, *m_vf_h1);
  }

  void build_lor_mesh_from_ho()
  {
    int ref_factor = m_in.lor_factor;
    if(ref_factor == 0)
    {
      // Use the HO polynomial order as default refinement factor.
      ref_factor = m_h1_fes->GetMaxElementOrder();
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

    // Build a true LOR mesh (Q1 refined mesh) from the HO mesh.
    // Note: MakeRefined returns a linear mesh (no nodes).
    {
      mfem::ParMesh refined = mfem::ParMesh::MakeRefined(*m_pmesh, ref_factor, lor_ref_type);
      m_lor_mesh = std::make_unique<mfem::ParMesh>(std::move(refined));
    }

    // Build an H1(Q1) space on the LOR mesh, and transfer the HO H1 field onto it.
    m_lor_h1_fec = std::make_unique<mfem::H1_FECollection>(1, DIM, mfem::BasisType::GaussLobatto);
    m_lor_h1_fes =
      std::make_unique<mfem::ParFiniteElementSpace>(m_lor_mesh.get(), m_lor_h1_fec.get());
    m_vf_lor = std::make_unique<mfem::ParGridFunction>(m_lor_h1_fes.get());

    // Coarse (HO mesh) -> refined (LOR mesh) transfer.
    // This also handles the "one LOR cell per HO element" case (ref_factor == 1).
    {
      mfem::L2ProjectionGridTransfer gt(*m_h1_fes, *m_lor_h1_fes);
      gt.ForwardOperator().Mult(*m_vf_h1, *m_vf_lor);
    }

    // Auxiliary fields on the LOR mesh:
    // 1) parent HO element index per LOR element (L2 P0 scalar)
    // 2) parent reference coordinates per LOR element vertex (L2 P1 vector, byNODES)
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

    const int ne_ho = m_mesh->GetNE();
    const int ne_lor = m_lor_mesh->GetNE();

    // Compute parent id and a stable per-parent subelement index.
    std::vector<int> parent_ho(ne_lor, -1);
    std::vector<int> sub_idx(ne_lor, -1);
    {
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
        // Fallback: relies on MFEM's MakeRefined element ordering (fine elements per parent are contiguous).
        for(int e = 0; e < ne_lor; ++e)
        {
          parent_ho[e] = e / subdivs_per_he;
          sub_idx[e] = e % subdivs_per_he;
        }
      }
    }

    // Fill parent id (one dof per LOR element).
    {
      mfem::Array<int> vdofs;
      for(int e = 0; e < ne_lor; ++e)
      {
        m_lor_parent_id_fes->GetElementVDofs(e, vdofs);
        SLIC_ASSERT(vdofs.Size() == 1);
        (*m_lor_parent_id)[vdofs[0]] = static_cast<double>(parent_ho[e]);
      }
    }

    // Fill reference coordinates at LOR element vertices in the HO parent reference element.
    {
      const int geom = m_mesh->GetElementBaseGeometry(0);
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
            // Ordering::byNODES: components are contiguous per node.
            const int idx = v * DIM + d;
            (*m_lor_ref_coords)[vdofs[idx]] = ref[d];
          }
        }
      }
    }

    {
      // Build one structured Blueprint domain per coarse element, with dims = ref_factor.
      // We allow ref_factor == 1 (one cell per direction); if MarchingCubes can't handle it,
      // we'll address that separately.
    }

    m_lor_ref_factor = ref_factor;
  }

  void build_lor_blueprint()
  {
    // Build a single structured Blueprint domain per HO domain (here: per MPI rank),
    // containing all corresponding LOR elements. This requires the LOR mesh to be
    // logically structured (e.g. Cartesian quad/hex mesh).
    SLIC_ERROR_IF(m_lor_mesh == nullptr, "Internal error: LOR mesh must be built before Blueprint");

    m_lor_mdmesh.reset();
    m_bp_cell_to_ho_element.clear();

    // Build axis coordinate grids from LOR mesh vertices (assumes axis-aligned structured mesh).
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

    // Fill nodal arrays by mapping each MFEM vertex into the structured node lattice.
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
      const double vf = (*m_vf_lor)(vdofs[0]);

      const std::size_t nid = static_cast<std::size_t>(node_id);
      xvals[nid] = v[0];
      yvals[nid] = v[1];
      if constexpr(DIM == 3)
      {
        zvals[nid] = z;
      }
      vfvals[nid] = vf;
      filled[nid] = 1;
    }

    // Ensure every node is filled (structured block assumption).
    for(std::size_t i = 0; i < filled.size(); ++i)
    {
      SLIC_ERROR_IF(filled[i] == 0, "Structured node lattice has missing vertices");
    }

    // Map Blueprint cell ids -> parent HO element ids, using LOR element ids.
    m_bp_cell_to_ho_element.assign(static_cast<std::size_t>(cell_count), -1);
    std::vector<int> cell_to_lor_elem(static_cast<std::size_t>(cell_count), -1);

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

      // Parent HO element id from L2 P0 field.
      m_lor_parent_id_fes->GetElementVDofs(e, elem_vdofs);
      SLIC_ASSERT(elem_vdofs.Size() == 1);
      const int ho_elem = static_cast<int>((*m_lor_parent_id)[elem_vdofs[0]] + 0.5);
      m_bp_cell_to_ho_element[cid] = ho_elem;
    }

    for(std::size_t cid = 0; cid < m_bp_cell_to_ho_element.size(); ++cid)
    {
      SLIC_ERROR_IF(cell_to_lor_elem[cid] < 0, "Structured cell lattice has missing LOR elements");
    }

    // Build one domain.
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

    // Optional: expose parent HO element per structured cell for debugging/viz.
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

  void write_viz_outputs()
  {
    if(m_in.viz_prefix.empty())
    {
      return;
    }

    // 1) Save the structured LOR mesh used as MarchingCubes input.
    save_blueprint_mesh(m_lor_mdmesh, m_in.viz_prefix + "_lor_input", m_comm);

    // 2) Save the physical MFEM LOR mesh + MFEM fields (including discontinuous L2 fields).
    {
      const axom::Path p(m_in.viz_prefix);
      const std::string out_dir = p.dirName();
      const std::string base = p.baseName();

      // Important: SetComm() must be called before SetMesh() for parallel output.
      sidre::MFEMSidreDataCollection dc(base + "_lor", nullptr, false);
      dc.SetComm(m_comm);
      dc.SetPrefixPath(out_dir);
      dc.SetMesh(m_lor_mesh.get());
      dc.RegisterField("vf", m_vf_lor.get());
      dc.RegisterField("parent_ho_element", m_lor_parent_id.get());
      dc.RegisterField("parent_ref_coords", m_lor_ref_coords.get());
      dc.Save();
    }

    // 3) Save the marching-cubes contour mesh as a Blueprint unstructured mesh.
    {
      conduit::Node contour_mdmesh;
      conduit::Node& dom = contour_mdmesh.append();
      dom.reset();
      dom["state/domain_id"] = m_rank;

      const auto facet_corners = m_mc->getContourFacetCorners();
      const auto node_coords = m_mc->getContourNodeCoords();
      const auto facet_dom_ids = m_mc->getContourFacetDomainIds();
      const auto facet_parents = m_mc->getContourFacetParents();

      const axom::IndexType facet_count = m_mc->getContourFacetCount();
      const axom::IndexType node_count = m_mc->getContourNodeCount();

      std::vector<double> xs(static_cast<std::size_t>(node_count));
      std::vector<double> ys(static_cast<std::size_t>(node_count));
      std::vector<double> zs;
      if constexpr(DIM == 3)
      {
        zs.resize(static_cast<std::size_t>(node_count));
      }
      for(axom::IndexType n = 0; n < node_count; ++n)
      {
        xs[static_cast<std::size_t>(n)] = node_coords(n, 0);
        ys[static_cast<std::size_t>(n)] = node_coords(n, 1);
        if constexpr(DIM == 3)
        {
          zs[static_cast<std::size_t>(n)] = node_coords(n, 2);
        }
      }

      std::vector<long long> conn(static_cast<std::size_t>(facet_count * DIM));
      for(axom::IndexType f = 0; f < facet_count; ++f)
      {
        for(int c = 0; c < DIM; ++c)
        {
          conn[static_cast<std::size_t>(f * DIM + c)] = static_cast<long long>(facet_corners(f, c));
        }
      }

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

      std::vector<long long> parent_cell(static_cast<std::size_t>(facet_count));
      std::vector<long long> parent_domain(static_cast<std::size_t>(facet_count));
      std::vector<long long> parent_ho_element(static_cast<std::size_t>(facet_count));
      std::vector<long long> primitive_id(static_cast<std::size_t>(facet_count));
      std::vector<long long> owning_rank(static_cast<std::size_t>(facet_count), m_rank);

      for(axom::IndexType f = 0; f < facet_count; ++f)
      {
        const axom::IndexType pc = facet_parents[f];
        parent_cell[static_cast<std::size_t>(f)] = static_cast<long long>(pc);
        parent_domain[static_cast<std::size_t>(f)] = static_cast<long long>(facet_dom_ids[f]);
        primitive_id[static_cast<std::size_t>(f)] = static_cast<long long>(f);

        long long ho_elem = -1;
        if(pc >= 0 && pc < static_cast<axom::IndexType>(m_bp_cell_to_ho_element.size()))
        {
          ho_elem = static_cast<long long>(m_bp_cell_to_ho_element[static_cast<std::size_t>(pc)]);
        }
        parent_ho_element[static_cast<std::size_t>(f)] = ho_elem;
      }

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

      save_blueprint_mesh(contour_mdmesh, m_in.viz_prefix + "_contour", m_comm);
    }
  }

  void build_contour_primitives()
  {
    m_primitives.clear();
    m_primitives.reserve(static_cast<std::size_t>(m_local_facets));

    const auto facet_corners = m_mc->getContourFacetCorners();
    const auto node_coords = m_mc->getContourNodeCoords();
    const auto facet_dom_ids = m_mc->getContourFacetDomainIds();
    const auto facet_parents = m_mc->getContourFacetParents();

    constexpr double deg_eps2 = 1e-28;

    for(axom::IndexType f = 0; f < m_local_facets; ++f)
    {
      AXOM_UNUSED_VAR(facet_dom_ids);

      const axom::IndexType parent_cell = facet_parents[f];
      SLIC_ERROR_IF(parent_cell < 0 ||
                      parent_cell >= static_cast<axom::IndexType>(m_bp_cell_to_ho_element.size()),
                    "Contour facet parent cell id out of range");
      const int elem_id = m_bp_cell_to_ho_element[static_cast<std::size_t>(parent_cell)];

      ContourPrimitive prim;
      prim.primitive_id = static_cast<axom::IndexType>(m_primitives.size());
      prim.element_local_id = elem_id;

      for(int c = 0; c < DIM; ++c)
      {
        const axom::IndexType nid = facet_corners(f, c);
        for(int d = 0; d < DIM; ++d)
        {
          prim.phys[c][d] = node_coords(nid, d);
        }
      }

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

      if(degenerate)
      {
        continue;
      }

      m_primitives.push_back(prim);
    }

    SLIC_INFO_ROOT(axom::fmt::format("Contour primitives kept after degenerate filter: {}",
                                     static_cast<long long>(m_primitives.size())));
  }

  void compute_bbox_and_origin()
  {
    // Compute bbox in physical space.
    m_bbox.clear();
    const int nv = m_mesh->GetNV();
    for(int i = 0; i < nv; ++i)
    {
      const double* v = m_mesh->GetVertex(i);
      Point p;
      for(int d = 0; d < DIM; ++d)
      {
        p[d] = v[d];
      }
      m_bbox.addPoint(p);
    }

    m_origin = point_from_vec_or_center<DIM>(m_in.origin, m_bbox);
  }

private:
  const Input& m_in;
  sidre::MFEMSidreDataCollection& m_dc;
  MPI_Comm m_comm;
  int m_rank {0};
  bool m_initialized {false};

  mfem::Mesh* m_mesh {nullptr};
  mfem::GridFunction* m_vf {nullptr};
  mfem::ParMesh* m_pmesh {nullptr};
  mfem::ParGridFunction* m_pvf {nullptr};

  std::unique_ptr<mfem::H1_FECollection> m_h1_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_h1_fes;
  std::unique_ptr<mfem::ParGridFunction> m_vf_h1;

  std::unique_ptr<mfem::ParMesh> m_lor_mesh;
  std::unique_ptr<mfem::H1_FECollection> m_lor_h1_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_lor_h1_fes;
  std::unique_ptr<mfem::ParGridFunction> m_vf_lor;

  std::unique_ptr<mfem::L2_FECollection> m_lor_parent_id_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_lor_parent_id_fes;
  std::unique_ptr<mfem::ParGridFunction> m_lor_parent_id;

  std::unique_ptr<mfem::L2_FECollection> m_lor_ref_coords_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_lor_ref_coords_fes;
  std::unique_ptr<mfem::ParGridFunction> m_lor_ref_coords;

  conduit::Node m_lor_mdmesh;
  std::unique_ptr<axom::quest::MarchingCubes> m_mc;
  axom::IndexType m_local_facets {0};
  axom::IndexType m_global_facets {0};

  int m_lor_ref_factor {1};
  axom::StackArray<axom::IndexType, DIM> m_bp_cell_shape {};
  std::vector<int> m_bp_cell_to_ho_element;

  std::vector<ContourPrimitive> m_primitives;

  primal::BoundingBox<double, DIM> m_bbox;
  Point m_origin;
};

template <int DIM>
int run_dim(const Input& in, sidre::MFEMSidreDataCollection& dc, MPI_Comm comm)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);

  ProbeHighOrderFieldQuery<DIM> pipeline(in, dc, comm);
  pipeline.initialize();

  // Generate deterministic replicated rays for now (query path is stubbed to misses).
  std::vector<typename ProbeHighOrderFieldQuery<DIM>::Ray> rays;
  rays.reserve(static_cast<std::size_t>(in.num_rays));
  {
    std::mt19937 gen(static_cast<std::mt19937::result_type>(in.seed));
    const auto origin = pipeline.default_origin();
    for(int i = 0; i < in.num_rays; ++i)
    {
      rays.emplace_back(origin, random_unit_direction<DIM>(gen));
    }
  }

  const auto hits = pipeline.query(rays);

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

      // element_rank, element_local_id, element_global_id
      os << hit.element_rank << "," << hit.element_local_id << ",-1,";

      // iso_x, iso_y, iso_z (not yet computed)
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
  axom::slic::setIsRoot(mpi_raii_wrapper.my_rank() == 0);
  axom::slic::SimpleLogger logger(axom::slic::message::Info);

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
      rc = run_dim<2>(in, dc, MPI_COMM_WORLD);
    }
    else if(dim == 3)
    {
      rc = run_dim<3>(in, dc, MPI_COMM_WORLD);
    }
    else
    {
      SLIC_ERROR_ROOT(axom::fmt::format("Unsupported mesh dimension {}", dim));
      rc = 2;
    }
  }

  return rc;
}
