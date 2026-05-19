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
#include "axom/primal.hpp"
#include "axom/sidre.hpp"
#include "axom/slic.hpp"

#include "axom/fmt.hpp"
#include "axom/CLI11.hpp"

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
    constexpr double two_pi = 6.2831853071795864769;
    std::uniform_real_distribution<double> dist(0., two_pi);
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
int run_dim(const Input& in, MPI_Comm comm)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);

  sidre::MFEMSidreDataCollection dc(in.collection);
  dc.SetComm(comm);
  dc.Load(in.input, in.protocol);

  mfem::Mesh* mesh = dc.GetMesh();
  SLIC_ERROR_IF(mesh == nullptr, "Loaded DataCollection has null mesh");

  check_supported_element_geometry<DIM>(mesh);

  const std::string field_name = vol_frac_field_name(in.material);
  mfem::GridFunction* vf = dc.GetField(field_name);
  SLIC_ERROR_IF(vf == nullptr, axom::fmt::format("Missing field '{}' in DataCollection", field_name));

  // Compute bbox in physical space.
  primal::BoundingBox<double, DIM> bbox;
  {
    const int nv = mesh->GetNV();
    for(int i = 0; i < nv; ++i)
    {
      const double* v = mesh->GetVertex(i);
      primal::Point<double, DIM> p;
      for(int d = 0; d < DIM; ++d)
      {
        p[d] = v[d];
      }
      bbox.addPoint(p);
    }
  }

  const auto origin = point_from_vec_or_center<DIM>(in.origin, bbox);

  // Generate deterministic replicated rays.
  std::vector<primal::Vector<double, DIM>> dirs;
  dirs.reserve(static_cast<std::size_t>(in.num_rays));
  {
    std::mt19937 gen(static_cast<std::mt19937::result_type>(in.seed));
    for(int i = 0; i < in.num_rays; ++i)
    {
      dirs.push_back(random_unit_direction<DIM>(gen));
    }
  }

  // TODO: Implement projection, per-element LOR lattice build, contouring,
  // BVH build, and ray hit queries per PLAN.md.
  //
  // For now, emit all misses. This keeps the driver usable as a loader/CLI smoke test.
  if(rank == 0)
  {
    std::ofstream os(in.output);
    SLIC_ERROR_IF(!os, axom::fmt::format("Failed to open output file '{}'", in.output));

    os << "ray_id,hit,t,origin_x,origin_y,origin_z,dir_x,dir_y,dir_z,x,y,z,"
          "element_rank,element_local_id,element_global_id,iso_x,iso_y,iso_z,primitive_id\n";

    for(int i = 0; i < in.num_rays; ++i)
    {
      os << i << ",0,";
      os << ",";  // t empty for miss

      const double ox = origin[0];
      const double oy = origin[1];
      const double oz = (DIM == 3) ? origin[2] : 0.;
      os << ox << "," << oy << "," << oz << ",";

      const double dx = dirs[i][0];
      const double dy = dirs[i][1];
      const double dz = (DIM == 3) ? dirs[i][2] : 0.;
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

  (void)vf;
  return 0;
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
    sidre::MFEMSidreDataCollection probe(in.collection);
    probe.SetComm(MPI_COMM_WORLD);
    probe.Load(in.input, in.protocol);

    const mfem::Mesh* mesh = probe.GetMesh();
    SLIC_ERROR_IF(mesh == nullptr, "Failed to load mesh from input");

    const int dim = mesh->Dimension();
    if(dim == 2)
    {
      rc = run_dim<2>(in, MPI_COMM_WORLD);
    }
    else if(dim == 3)
    {
      rc = run_dim<3>(in, MPI_COMM_WORLD);
    }
    else
    {
      SLIC_ERROR_ROOT(axom::fmt::format("Unsupported mesh dimension {}", dim));
      rc = 2;
    }
  }

  return rc;
}
