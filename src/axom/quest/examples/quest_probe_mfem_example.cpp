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

#include "mfem.hpp"

#include "mpi.h"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace primal = axom::primal;
namespace sidre = axom::sidre;
namespace slic = axom::slic;

using RuntimePolicy = axom::runtime_policy::Policy;

namespace
{
std::string vol_frac_field_name(const std::string& material)
{
  return axom::fmt::format("vol_frac_{}", material);
}

mfem::ParGridFunction* as_par_grid_function(mfem::GridFunction* gf)
{
  return dynamic_cast<mfem::ParGridFunction*>(gf);
}

mfem::ParMesh* as_par_mesh(mfem::Mesh* mesh)
{
  return dynamic_cast<mfem::ParMesh*>(mesh);
}

template <int DIM>
void project_l2_to_h1(mfem::ParFiniteElementSpace& h1_fes,
                      mfem::ParGridFunction& vf_h1,
                      const mfem::ParGridFunction& vf_in,
                      MPI_Comm comm)
{
  vf_h1 = 0.0;
  mfem::GridFunctionCoefficient vf_coeff(&vf_in);

  // Assemble mass matrix
  mfem::ParBilinearForm m(&h1_fes);
  m.AddDomainIntegrator(new mfem::MassIntegrator());
  m.Assemble();
  m.Finalize();

  // Assemble RHS b_i = \int phi_i * vf_in
  mfem::ParLinearForm b(&h1_fes);
  b.AddDomainIntegrator(new mfem::DomainLFIntegrator(vf_coeff));
  b.Assemble();

  // Reduce to the true-dof linear system
  mfem::Array<int> empty_tdof_list;  // constrained-dof list is empty since no essential BCs
  mfem::OperatorPtr A;
  mfem::Vector X, B;
  m.FormLinearSystem(empty_tdof_list, vf_h1, b, A, X, B);

  // BoomerAMG preconditioner on the assembled mass matrix
  mfem::HypreBoomerAMG amg(*A.As<mfem::HypreParMatrix>());
  amg.SetPrintLevel(0);

  // Solve M x = b (CG + AMG); mass matrix is symmetric positive definite
  mfem::CGSolver cg(comm);
  cg.SetOperator(*A);
  cg.SetRelTol(1e-12);
  cg.SetAbsTol(0.0);
  cg.SetMaxIter(200);
  cg.SetPrintLevel(0);
  cg.SetPreconditioner(amg);
  cg.Mult(B, X);

  // Distribute the true-dof solution back into the ParGridFunction.
  m.RecoverFEMSolution(X, b, vf_h1);
}

mfem::IntegrationRule gauss_lobatto_rule_1d(int npts_1d)
{
  mfem::IntegrationRule ir;
  mfem::QuadratureFunctions1D::GaussLobatto(npts_1d, &ir);
  return ir;
}

template <int DIM>
void add_structured_iso_domain(conduit::Node& dom,
                               int domain_id,
                               int npts_1d,
                               const mfem::ParGridFunction& vf_h1,
                               int elem_id)
{
  const auto ir = gauss_lobatto_rule_1d(npts_1d);
  const int np = npts_1d;

  const axom::IndexType npts = (DIM == 2) ? axom::IndexType(np) * np
                                         : axom::IndexType(np) * np * np;

  std::vector<double> xs(npts);
  std::vector<double> ys(npts);
  std::vector<double> zs;
  if constexpr(DIM == 3)
  {
    zs.resize(npts);
  }
  std::vector<double> vals(npts);

  auto sample_at = [&](double xi, double eta, double zeta) -> double {
    mfem::IntegrationPoint ip;
    ip.x = xi;
    ip.y = eta;
    ip.z = zeta;
    return vf_h1.GetValue(elem_id, ip);
  };

  axom::IndexType idx = 0;
  for(int k = 0; k < ((DIM == 3) ? np : 1); ++k)
  {
    const double zeta = (DIM == 3) ? ir.IntPoint(k).x : 0.0;
    const double uz = (DIM == 3) ? 0.5 * (zeta + 1.0) : 0.0;
    for(int j = 0; j < np; ++j)
    {
      const double eta = ir.IntPoint(j).x;
      const double uy = 0.5 * (eta + 1.0);
      for(int i = 0; i < np; ++i)
      {
        const double xi = ir.IntPoint(i).x;
        const double ux = 0.5 * (xi + 1.0);

        xs[idx] = ux;
        ys[idx] = uy;
        if constexpr(DIM == 3)
        {
          zs[idx] = uz;
        }
        vals[idx] = sample_at(xi, eta, zeta);
        ++idx;
      }
    }
  }

  dom.reset();
  dom["state/domain_id"] = domain_id;

  dom["coordsets/coords/type"] = "explicit";
  dom["coordsets/coords/values/x"].set(xs);
  dom["coordsets/coords/values/y"].set(ys);
  if constexpr(DIM == 3)
  {
    dom["coordsets/coords/values/z"].set(zs);
  }

  dom["topologies/mesh/type"] = "structured";
  dom["topologies/mesh/coordset"] = "coords";
  dom["topologies/mesh/elements/dims/i"] = np - 1;
  dom["topologies/mesh/elements/dims/j"] = np - 1;
  if constexpr(DIM == 3)
  {
    dom["topologies/mesh/elements/dims/k"] = np - 1;
  }

  dom["fields/vf/association"] = "vertex";
  dom["fields/vf/topology"] = "mesh";
  dom["fields/vf/values"].set(vals);
}

struct Input
{
  std::string input;
  std::string collection {"shaping"};
  std::string protocol {"sidre_hdf5"};

  std::string material {"steel"};
  double isovalue {0.5};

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
      SLIC_ERROR_IF(geom != mfem::Geometry::SQUARE,
                    axom::fmt::format("Unsupported element geometry {} at element {} (expected quad)",
                                      mfem::Geometry::Name[geom],
                                      e));
    }
    else
    {
      SLIC_ERROR_IF(geom != mfem::Geometry::CUBE,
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

  struct ContourPrimitive
  {
    axom::IndexType primitive_id {-1};
    int element_local_id {-1};
    std::array<Point, DIM> iso;
    std::array<Point, DIM> phys;
  };

  ProbeHighOrderFieldQuery(const Input& in, sidre::MFEMSidreDataCollection& dc, MPI_Comm comm)
    : m_in(in)
    , m_dc(dc)
    , m_comm(comm)
  {
    MPI_Comm_rank(m_comm, &m_rank);
  }

  int run()
  {
    load_and_validate();
    project_volume_fraction();
    build_isoparametric_mesh();
    run_marching_cubes();
    build_contour_primitives();
    compute_bbox_and_origin();
    generate_rays();
    write_csv_misses();
    return 0;
  }

private:
  void load_and_validate()
  {
    m_mesh = m_dc.GetMesh();
    SLIC_ERROR_IF(m_mesh == nullptr, "Loaded DataCollection has null mesh");

    check_supported_element_geometry<DIM>(m_mesh);

    const std::string field_name = vol_frac_field_name(m_in.material);
    m_vf = m_dc.GetField(field_name);
    SLIC_ERROR_IF(m_vf == nullptr, axom::fmt::format("Missing field '{}' in DataCollection", field_name));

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
    project_l2_to_h1<DIM>(*m_h1_fes, *m_vf_h1, *m_pvf, m_comm);
  }

  void build_isoparametric_mesh()
  {
    // Build per-high-order-element structured domains in isoparametric coordinates.
    // V1: use Gauss-Lobatto points with npts = order+1 in each dimension.
    const int order = m_h1_fes->GetFE(0)->GetOrder();
    const int npts_1d = order + 1;

    m_iso_mdmesh.reset();
    const int ne = m_mesh->GetNE();
    for(int e = 0; e < ne; ++e)
    {
      conduit::Node& dom = m_iso_mdmesh.append();
      add_structured_iso_domain<DIM>(dom, /*domain_id=*/e, npts_1d, *m_vf_h1, /*elem_id=*/e);
    }
  }

  void run_marching_cubes()
  {
    m_mc = std::make_unique<axom::quest::MarchingCubes>(m_in.policy,
                                                       axom::policyToDefaultAllocatorID(m_in.policy),
                                                       axom::quest::MarchingCubesDataParallelism::byPolicy);
    m_mc->setMesh(m_iso_mdmesh, "mesh");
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

  void build_contour_primitives()
  {
    // Convert isoparametric contour vertices to physical space using the high-order element transformation.
    // Also retain the isoparametric coords for later hit interpolation.
    m_primitives.clear();
    m_primitives.reserve(static_cast<std::size_t>(m_local_facets));

    const auto facet_corners = m_mc->getContourFacetCorners();
    const auto node_coords = m_mc->getContourNodeCoords();
    const auto facet_dom_ids = m_mc->getContourFacetDomainIds();

    constexpr double deg_eps2 = 1e-28;

    for(axom::IndexType f = 0; f < m_local_facets; ++f)
    {
      const int elem_id = static_cast<int>(facet_dom_ids[f]);
      mfem::ElementTransformation* T = m_mesh->GetElementTransformation(elem_id);
      SLIC_ASSERT(T != nullptr);

      ContourPrimitive prim;
      prim.primitive_id = static_cast<axom::IndexType>(m_primitives.size());
      prim.element_local_id = elem_id;

      for(int c = 0; c < DIM; ++c)
      {
        const axom::IndexType nid = facet_corners(f, c);
        for(int d = 0; d < DIM; ++d)
        {
          prim.iso[c][d] = node_coords(nid, d);
        }

        mfem::IntegrationPoint ip;
        ip.x = 2.0 * prim.iso[c][0] - 1.0;
        ip.y = 2.0 * prim.iso[c][1] - 1.0;
        ip.z = (DIM == 3) ? (2.0 * prim.iso[c][2] - 1.0) : 0.0;

        mfem::Vector X(DIM);
        T->Transform(ip, X);
        for(int d = 0; d < DIM; ++d)
        {
          prim.phys[c][d] = X[d];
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

  void generate_rays()
  {
    m_dirs.clear();
    m_dirs.reserve(static_cast<std::size_t>(m_in.num_rays));

    std::mt19937 gen(static_cast<std::mt19937::result_type>(m_in.seed));
    for(int i = 0; i < m_in.num_rays; ++i)
    {
      m_dirs.push_back(random_unit_direction<DIM>(gen));
    }
  }

  void write_csv_misses() const
  {
    // TODO: Implement ray queries. For now, emit all misses as a loader/CLI smoke test.
    if(m_rank != 0)
    {
      return;
    }

    std::ofstream os(m_in.output);
    SLIC_ERROR_IF(!os, axom::fmt::format("Failed to open output file '{}'", m_in.output));

    os << "ray_id,hit,t,origin_x,origin_y,origin_z,dir_x,dir_y,dir_z,x,y,z,"
          "element_rank,element_local_id,element_global_id,iso_x,iso_y,iso_z,primitive_id\n";

    for(int i = 0; i < m_in.num_rays; ++i)
    {
      os << i << ",0,";
      os << ",";  // t empty for miss

      const double ox = m_origin[0];
      const double oy = m_origin[1];
      const double oz = (DIM == 3) ? m_origin[2] : 0.;
      os << ox << "," << oy << "," << oz << ",";

      const double dx = m_dirs[i][0];
      const double dy = m_dirs[i][1];
      const double dz = (DIM == 3) ? m_dirs[i][2] : 0.;
      os << dx << "," << dy << "," << dz << ",";

      // x,y,z empty for miss
      os << ",,,";  // x,y,z

      // element_rank,element_local_id,element_global_id
      os << "-1,-1,-1,";

      // iso_x,iso_y,iso_z empty for miss
      os << ",,,";

      // primitive_id
      os << "-1\n";
    }
  }

private:
  const Input& m_in;
  sidre::MFEMSidreDataCollection& m_dc;
  MPI_Comm m_comm;
  int m_rank {0};

  mfem::Mesh* m_mesh {nullptr};
  mfem::GridFunction* m_vf {nullptr};
  mfem::ParMesh* m_pmesh {nullptr};
  mfem::ParGridFunction* m_pvf {nullptr};

  std::unique_ptr<mfem::H1_FECollection> m_h1_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> m_h1_fes;
  std::unique_ptr<mfem::ParGridFunction> m_vf_h1;

  conduit::Node m_iso_mdmesh;
  std::unique_ptr<axom::quest::MarchingCubes> m_mc;
  axom::IndexType m_local_facets {0};
  axom::IndexType m_global_facets {0};

  std::vector<ContourPrimitive> m_primitives;

  primal::BoundingBox<double, DIM> m_bbox;
  Point m_origin;
  std::vector<Vector> m_dirs;
};

template <int DIM>
int run_dim(const Input& in, sidre::MFEMSidreDataCollection& dc, MPI_Comm comm)
{
  ProbeHighOrderFieldQuery<DIM> query(in, dc, comm);
  return query.run();
}

}  // namespace

int main(int argc, char** argv)
{
  axom::utilities::raii::MPIWrapper mpi_raii_wrapper(argc, argv);
  axom::slic::setIsRoot(mpi_raii_wrapper.my_rank() == 0);
  axom::slic::SimpleLogger logger(axom::slic::message::Info);

  Input in;
  axom::CLI::App app {"Ray intersection queries against high-order MFEM volume-fraction interfaces"};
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
