// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/config.hpp"
#include "axom/core.hpp"  // for axom macros
#include "axom/slic.hpp"
#include "axom/bump.hpp"
#include "axom/mir.hpp"  // for Mir classes & functions
#include "runMIR.hpp"
#include "HMApplication.hpp"

#include <conduit.hpp>
#include <conduit_relay.hpp>

#include <algorithm>
#include <string>

using RuntimePolicy = axom::runtime_policy::Policy;

namespace detail
{
struct FragmentEstimate
{
  size_t cleanZones {0};
  size_t mixedZones {0};
  size_t numFragments {0};
  size_t maxMaterialsPerMixedZone {0};
  size_t totalCoordValues {0};
  size_t totalFaceValues {0};
  size_t totalSubelementConnValues {0};
};

/*!
 * \brief Estimate the number of fragments that MIR will produce.
 *
 * \param n_mesh The Blueprint mesh
 * \param dimension The dimension of the mesh.
 *
 * \return A FragmentEstimate object containing size estimates.
 */
FragmentEstimate estimateFragments(const conduit::Node& n_mesh, int dimension)
{
  FragmentEstimate estimate;
  const conduit::Node& n_sizes = n_mesh["matsets/mat/sizes"];
  const auto sizes = n_sizes.as_int_accessor();
  for(conduit::index_t zone = 0; zone < n_sizes.dtype().number_of_elements(); zone++)
  {
    const size_t nmats = static_cast<size_t>(sizes[zone]);
    if(nmats > 1)
    {
      estimate.mixedZones++;
      estimate.numFragments += nmats;
      estimate.maxMaterialsPerMixedZone = std::max(estimate.maxMaterialsPerMixedZone, nmats);

      if(dimension == 3)
      {
        const auto cuts = nmats - 1;
        const auto max_points_per_face = static_cast<size_t>(6) + cuts;
        const auto max_faces_per_fragment = static_cast<size_t>(6) + cuts;
        const auto max_points_per_fragment = static_cast<size_t>(8) + (cuts * static_cast<size_t>(2));
        estimate.totalCoordValues += nmats * max_points_per_fragment;
        estimate.totalFaceValues += nmats * max_faces_per_fragment;
        estimate.totalSubelementConnValues +=
          nmats * max_faces_per_fragment * max_points_per_face;
      }
    }
    else if(nmats == 1)
    {
      estimate.cleanZones++;
    }
  }

  return estimate;
}

/*!
 * \brief Turn a field on a fine mesh into a matset on the coarse mesh.
 *
 * \param topoName The name of the topology.
 * \param dims The number of cells in each logical dimension.
 * \param refinement The amount of refinement between coarse/fine meshes.
 * \param n_coarse The coarse mesh (it gets the matset).
 * \param n_field The field used for matset creation.
 * \param nmats The number of materials to make.
 */
void heavily_mixed_matset(const std::string& topoName,
                          const conduit::index_t dims[3],
                          conduit::index_t refinement,
                          conduit::Node& n_coarse,
                          const conduit::Node& n_field,
                          int nmats)
{
  AXOM_ANNOTATE_SCOPE("heavily_mixed_matset");

  const auto fine = n_field.as_float64_accessor();
  const conduit::index_t nzones = dims[0] * dims[1] * dims[2];
  const conduit::index_t nslots = nzones * nmats;
  std::vector<double> vfs(nslots, 0.);

  // break the data range into nmats parts.
  const double matSize = 1000. / nmats;  //fine.max() / nmats;

  const conduit::index_t rdims[] = {dims[0] * refinement, dims[1] * refinement, dims[2] * refinement};

  for(conduit::index_t k = 0; k < dims[2]; k++)
  {
    for(conduit::index_t j = 0; j < dims[1]; j++)
    {
      for(conduit::index_t i = 0; i < dims[0]; i++)
      {
        const conduit::index_t zoneIndex = k * dims[1] * dims[0] + j * dims[0] + i;
        const conduit::index_t kr = k * refinement;
        const conduit::index_t jr = j * refinement;
        const conduit::index_t ir = i * refinement;
        for(conduit::index_t jj = 0; jj < refinement; jj++)
          for(conduit::index_t ii = 0; ii < refinement; ii++)
          {
            const conduit::index_t fine_index =
              (kr * rdims[0] * rdims[1]) + ((jr + jj) * rdims[0]) + (ir + ii);
            const int matid =
              axom::utilities::clampVal(static_cast<int>(fine[fine_index] / matSize), 0, nmats - 1);
            const conduit::index_t matslot = zoneIndex * nmats + matid;
            vfs[matslot] += 1. / (refinement * refinement);
          }
      }
    }
  }

  std::vector<int> material_ids;
  std::vector<double> volume_fractions;
  std::vector<int> indices;
  std::vector<int> sizes;
  std::vector<int> offsets;
  for(conduit::index_t k = 0; k < dims[2]; k++)
  {
    for(conduit::index_t j = 0; j < dims[1]; j++)
    {
      for(conduit::index_t i = 0; i < dims[0]; i++)
      {
        const conduit::index_t zoneIndex = k * dims[0] * dims[1] + j * dims[0] + i;

        int size = 0;
        offsets.push_back(indices.size());
        for(int m = 0; m < nmats; m++)
        {
          const conduit::index_t matslot = zoneIndex * nmats + m;
          if(vfs[matslot] > 0)
          {
            indices.push_back(material_ids.size());
            material_ids.push_back(m + 1);
            volume_fractions.push_back(vfs[matslot]);
            size++;
          }
        }
        sizes.push_back(size);
      }
    }
  }
  conduit::Node& n_matset = n_coarse["matsets/mat"];
  n_matset["topology"] = topoName;
  conduit::Node& n_material_map = n_matset["material_map"];
  for(int i = 0; i < nmats; i++)
  {
    const int matno = i + 1;
    const std::string name = axom::fmt::format("mat{:02d}", matno);
    n_material_map[name] = matno;
  }
  n_matset["material_ids"].set(material_ids);
  n_matset["volume_fractions"].set(volume_fractions);
  n_matset["indices"].set(indices);
  n_matset["sizes"].set(sizes);
  n_matset["offsets"].set(offsets);

  n_coarse["fields/nmats/association"] = "element";
  n_coarse["fields/nmats/topology"] = topoName;
  n_coarse["fields/nmats/values"].set(sizes);
}

template <typename CPUExecSpace>
void heavily_mixed(conduit::Node& n_mesh,
                   const conduit::index_t dims[3],
                   conduit::index_t refinement,
                   int nmats)
{
  AXOM_ANNOTATE_SCOPE("heavily_mixed");

  // Use Conduit's index type for dimension products and flattened indices.
  const conduit::index_t rdims[] = {refinement * dims[0], refinement * dims[1], refinement * dims[2]};

  // Default window
  const conduit::float64 x_min = -0.6;
  const conduit::float64 x_max = 0.6;
  const conduit::float64 y_min = -0.5;
  const conduit::float64 y_max = 0.5;
  const conduit::float64 c_re = -0.5125;
  const conduit::float64 c_im = 0.5213;

  {
    AXOM_ANNOTATE_SCOPE("julia_dims");
    conduit::blueprint::mesh::examples::julia(dims[0],
                                              dims[1],
                                              x_min,
                                              x_max,
                                              y_min,
                                              y_max,
                                              c_re,
                                              c_im,
                                              n_mesh);
  }

  if(dims[2] > 1)
  {
    // Add another dimension to the coordset.
    const conduit::float64 z_min = 0.;
    const conduit::float64 z_max = x_max - x_min;
    std::vector<conduit::float64> z;
    for(conduit::index_t i = 0; i <= dims[2]; i++)
    {
      const auto t = static_cast<conduit::float64>(i) / dims[2];
      const auto zc = axom::utilities::lerp(z_min, z_max, t);
      z.push_back(zc);
    }
    n_mesh["coordsets/coords/values/z"].set(z);

    // Destination window
    const conduit::float64 s = 0.9;
    const conduit::float64 x1_min = x_min * s;
    const conduit::float64 x1_max = x_max * s;
    const conduit::float64 y1_min = y_min * s;
    const conduit::float64 y1_max = y_max * s;

    conduit::Node n_field;
    {
      AXOM_ANNOTATE_SCOPE("julia_rdims");
      const conduit::index_t sliceSize = rdims[0] * rdims[1];
      const conduit::index_t volumeSize = sliceSize * rdims[2];
      n_field.set(conduit::DataType::int32(volumeSize));
      conduit::int32* destPtr = n_field.as_int32_ptr();
      axom::for_all<CPUExecSpace>(rdims[2], [&](conduit::index_t k) {
        const auto t = static_cast<conduit::float64>(k) / (dims[2] - 1);
        // Interpolate the window
        const conduit::float64 x0 = axom::utilities::lerp(x_min, x1_min, t);
        const conduit::float64 x1 = axom::utilities::lerp(x_max, x1_max, t);
        const conduit::float64 y0 = axom::utilities::lerp(y_min, y1_min, t);
        const conduit::float64 y1 = axom::utilities::lerp(y_max, y1_max, t);
        conduit::Node n_rmesh;
        conduit::blueprint::mesh::examples::julia(rdims[0], rdims[1], x0, x1, y0, y1, c_re, c_im, n_rmesh);

        const conduit::Node& n_src_field = n_rmesh["fields/iters/values"];
        const conduit::int32* srcPtr = n_src_field.as_int32_ptr();
        conduit::int32* currentDestPtr = destPtr + k * sliceSize;
        memcpy(currentDestPtr, srcPtr, static_cast<size_t>(sliceSize) * sizeof(conduit::int32));
#ifndef AXOM_DEVICE_CODE
        if(k % 10 == 0)
        {
          SLIC_INFO(axom::fmt::format("Made slice {}/{}", k + 1, rdims[2]));
        }
#endif
      });
    }

    // Make a matset based on the higher resolution julia field.
    heavily_mixed_matset("topo", dims, refinement, n_mesh, n_field, nmats);
  }
  else
  {
    // Generate the same julia set at higher resolution to use as materials.
    conduit::Node n_rmesh;
    {
      AXOM_ANNOTATE_SCOPE("julia_rdims");
      conduit::blueprint::mesh::examples::julia(rdims[0],
                                                rdims[1],
                                                x_min,
                                                x_max,
                                                y_min,
                                                y_max,
                                                c_re,
                                                c_im,
                                                n_rmesh);
    }

    // Make a matset based on the higher resolution julia field.
    const conduit::Node& n_field = n_rmesh["fields/iters/values"];
    heavily_mixed_matset("topo", dims, refinement, n_mesh, n_field, nmats);
  }
}

}  // end namespace detail

//--------------------------------------------------------------------------------
HMApplication::HMApplication()
  : m_handler(true)
  , m_dims {100, 100, 1}
  , m_numMaterials(40)
  , m_refinement(40)
  , m_numTrials(1)
  , m_writeFiles(true)
  , m_loadFile(false)
  , m_cleanMesh(true)
  , m_outputFilePath("output")
  , m_method("elvira")
  , m_policy(RuntimePolicy::seq)
  , m_annotationMode("report")
{ }

//--------------------------------------------------------------------------------
int HMApplication::initialize(int argc, char** argv)
{
  axom::CLI::App app;
  app.add_flag("--handler", m_handler)
    ->description("Install a custom error handler that loops forever.")
    ->capture_default_str();

  std::vector<conduit::index_t> dims;
  app.add_option("--dims", dims, "Dimensions in x,y,z (z optional)")
    ->expected(2, 3)
    ->check(axom::CLI::PositiveNumber);

  app.add_option("--method", m_method)
    ->description("The MIR method (or operation) name (equiz, elvira, traversal)");
  app.add_option("--materials", m_numMaterials)
    ->check(axom::CLI::PositiveNumber)
    ->description("The number of materials to create.");
  app.add_option("--refinement", m_refinement)
    ->check(axom::CLI::PositiveNumber)
    ->description("The refinement within a zone when creating materials.");
  app.add_option("--output", m_outputFilePath)
    ->description("The file path for HDF5/YAML output files");
  bool disable_write = !m_writeFiles;
  app.add_flag("--disable-write", disable_write)->description("Disable writing data files");
  app.add_flag("--load-file", m_loadFile)
    ->description("Attempt to read the input mesh from a file (if it exists).");
  app.add_option("--cleanmesh", m_cleanMesh)
    ->check(axom::CLI::IsMember({"on", "off"}))
    ->description("Enable or disable ELVIRA mesh cleanup (on/off).")
    ->default_str("on");
  app.add_option("--trials", m_numTrials)
    ->check(axom::CLI::PositiveNumber)
    ->description("The number of MIR trials to run on the mesh.");

#if defined(AXOM_USE_CALIPER)
  app.add_option("--caliper", m_annotationMode)
    ->description(
      "caliper annotation mode. Valid options include 'none' and 'report'. "
      "Use 'help' to see full list.")
    ->capture_default_str()
    ->check(axom::utilities::ValidCaliperMode);
#endif

  std::stringstream pol_sstr;
  pol_sstr << "Set MIR runtime policy method.";
  pol_sstr << "\nSet to 'seq' or 0 to use the RAJA sequential policy.";
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
  pol_sstr << "\nSet to 'omp' or 1 to use the RAJA OpenMP policy.";
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
  pol_sstr << "\nSet to 'cuda' or 2 to use the RAJA CUDA policy.";
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
  pol_sstr << "\nSet to 'hip' or 3 to use the RAJA HIP policy.";
#endif
  app.add_option("-p, --policy", m_policy, pol_sstr.str())
    ->capture_default_str()
    ->transform(axom::CLI::CheckedTransformer(axom::runtime_policy::s_nameToPolicy));

  // Parse command line options.
  int retval = 0;
  try
  {
    app.parse(argc, argv);
    m_writeFiles = !disable_write;
  }
  catch(axom::CLI::CallForHelp& e)
  {
    std::cout << app.help() << std::endl;
    retval = -1;
  }
  catch(axom::CLI::ParseError& e)
  {
    // Handle other parsing errors
    std::cerr << e.what() << std::endl;
    retval = -2;
  }

  for(size_t i = 0; i < axom::utilities::min(dims.size(), static_cast<size_t>(3)); i++)
  {
    m_dims[i] = dims[i];
  }

  return retval;
}

//--------------------------------------------------------------------------------
int HMApplication::execute()
{
  axom::slic::SimpleLogger logger(axom::slic::message::Info);
  axom::slic::setLoggingMsgLevel(axom::slic::message::Debug);

  if(m_handler)
  {
    conduit::utils::set_error_handler(conduit_debug_err_handler);
  }
#if defined(AXOM_USE_CALIPER)
  axom::utilities::raii::AnnotationsWrapper annotations_raii_wrapper(m_annotationMode);
#endif
  int retval = 0;
  try
  {
    retval = runMIR();
  }
  catch(std::invalid_argument const& e)
  {
    SLIC_WARNING("Bad input. " << e.what());
    retval = -2;
  }
  catch(std::out_of_range const& e)
  {
    SLIC_WARNING("Integer overflow. " << e.what());
    retval = -3;
  }
  return retval;
}

//--------------------------------------------------------------------------------
int HMApplication::runMIR()
{
  // Initialize a mesh for testing MIR
  auto timer = axom::utilities::Timer(true);

  std::string meshRoot = axom::fmt::format("heavily_mixed_{}_{}_{}", m_dims[0], m_dims[1], m_dims[2]);
  std::string meshRootWithExt = axom::fmt::format("{}.root", meshRoot);
  conduit::Node mesh;
  bool generate = true;
  if(m_loadFile)
  {
    if(loadMesh(mesh, meshRootWithExt))
    {
      SLIC_INFO(axom::fmt::format("Loaded mesh file {}.", meshRootWithExt));
      generate = false;
    }
    else
    {
      SLIC_INFO(axom::fmt::format("The mesh file {} could not be found so it will be generated.",
                                  meshRootWithExt));
    }
  }
  if(generate)
  {
    AXOM_ANNOTATE_SCOPE("generate");

    SLIC_INFO(axom::fmt::format("dims: {},{},{}", m_dims[0], m_dims[1], m_dims[2]));
    SLIC_INFO(axom::fmt::format("refinement: {}", m_refinement));
    SLIC_INFO(axom::fmt::format("numMaterials: {}", m_numMaterials));
#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_UMPIRE) && defined(AXOM_USE_OPENMP)
    using CPUExecSpace = axom::OMP_EXEC;
#else
    using CPUExecSpace = axom::SEQ_EXEC;
#endif
    detail::heavily_mixed<CPUExecSpace>(mesh, m_dims, m_refinement, m_numMaterials);
  }
  timer.stop();
  SLIC_INFO("Mesh init time: " << timer.elapsedTimeInMilliSec() << " ms.");

  // Output initial mesh.
  if(m_writeFiles)
  {
    saveMesh(mesh, meshRoot);
  }

  // Begin material interface reconstruction
  timer.reset();
  timer.start();
  conduit::Node options, resultMesh;
  options["matset"] = "mat";
  options["method"] = m_method;  // pass method via options.
  options["trials"] = m_numTrials;
  options["cleanmesh"] = m_cleanMesh ? 1 : 0;

  const int dimension = (m_dims[2] > 1) ? 3 : 2;
  int retval = 0;
  if(m_policy == RuntimePolicy::seq)
  {
    retval = runMIR_seq(dimension, mesh, options, resultMesh);
  }
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
  else if(m_policy == RuntimePolicy::omp)
  {
    retval = runMIR_omp(dimension, mesh, options, resultMesh);
  }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
  else if(m_policy == RuntimePolicy::cuda)
  {
    options["pool_size"] = estimateMemoryPoolSize(mesh);
    retval = runMIR_cuda(dimension, mesh, options, resultMesh);
  }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
  else if(m_policy == RuntimePolicy::hip)
  {
    options["pool_size"] = estimateMemoryPoolSize(mesh);
    retval = runMIR_hip(dimension, mesh, options, resultMesh);
  }
#endif
  else
  {
    retval = -1;
    SLIC_ERROR("Unhandled policy.");
  }
  timer.stop();
  SLIC_INFO("Material interface reconstruction time: " << timer.elapsedTimeInMilliSec() << " ms.");

  // Output results
  if(m_writeFiles)
  {
    AXOM_ANNOTATE_SCOPE("save_output");
    saveMesh(resultMesh, m_outputFilePath);
  }

  return retval;
}

//--------------------------------------------------------------------------------
size_t HMApplication::estimateMemoryPoolSize(const conduit::Node& n_mesh) const
{
  constexpr size_t index_bytes = sizeof(axom::IndexType);
  constexpr size_t int_bytes = sizeof(int);
  constexpr size_t float_bytes = sizeof(double);
  constexpr size_t vector_components = 3;

  const int dimension = (m_dims[2] > 1) ? 3 : 2;
  const size_t stencil_size = dimension == 3 ? 27 : 9;
  const size_t total_zones =
    static_cast<size_t>(m_dims[0]) * static_cast<size_t>(m_dims[1]) * static_cast<size_t>(m_dims[2]);
  const size_t input_mesh_bytes = static_cast<size_t>(n_mesh.total_bytes_allocated());

  if(m_method != "elvira")
  {
    const auto generic_estimate = input_mesh_bytes * 2;
    SLIC_INFO(axom::fmt::format("Estimated pool size for {} is {} bytes (generic 2x input mesh).",
                                m_method,
                                generic_estimate));
    return generic_estimate;
  }

  // We estimate the memory pool we need for ElviraAlgorithm. It is kind of specific.
  const auto fragment_estimate = detail::estimateFragments(n_mesh, dimension);
  const auto mixed_zones = fragment_estimate.mixedZones;
  const auto num_fragments = fragment_estimate.numFragments;
  const auto max_materials_per_mixed_zone = fragment_estimate.maxMaterialsPerMixedZone;
  const auto max_cuts = max_materials_per_mixed_zone > 0 ? max_materials_per_mixed_zone - 1 : 0;

  const auto counting_bytes = mixed_zones * index_bytes * 2;
  const auto offset_bytes = mixed_zones * index_bytes;
  const auto center_bytes = total_zones * static_cast<size_t>(dimension) * float_bytes;
  const auto sorted_bytes = num_fragments * (int_bytes + float_bytes);
  const auto fragment_vf_stencil_bytes = num_fragments * stencil_size * float_bytes;
  const auto coord_stencil_bytes = mixed_zones * stencil_size * vector_components * float_bytes;
  const auto vector_bytes = num_fragments * vector_components * float_bytes;

  size_t builder_layout_bytes = 0;
  size_t mixed_output_bytes = 0;
  if(dimension == 3)
  {
    builder_layout_bytes = mixed_zones * index_bytes * 9;
    mixed_output_bytes += fragment_estimate.totalCoordValues * float_bytes * 3;
    mixed_output_bytes += fragment_estimate.totalFaceValues * int_bytes;
    mixed_output_bytes += num_fragments * int_bytes * 2;
    mixed_output_bytes += fragment_estimate.totalSubelementConnValues * int_bytes;
    mixed_output_bytes += fragment_estimate.totalFaceValues * int_bytes * 2;
  }
  else
  {
    const auto max_points_per_fragment = static_cast<size_t>(4) + max_cuts;
    const auto num_coord_values = num_fragments * max_points_per_fragment;
    mixed_output_bytes += num_coord_values * float_bytes * 2;
    mixed_output_bytes += num_coord_values * int_bytes;
    mixed_output_bytes += num_fragments * int_bytes * 2;
  }

  mixed_output_bytes += num_fragments * int_bytes;
  mixed_output_bytes += num_fragments * float_bytes;
  mixed_output_bytes += num_fragments * int_bytes * 4;

  const auto elvira_temp_bytes = counting_bytes + offset_bytes + center_bytes + sorted_bytes +
    fragment_vf_stencil_bytes + coord_stencil_bytes + vector_bytes + builder_layout_bytes;

  const auto merge_allowance_bytes =
    (m_cleanMesh && fragment_estimate.cleanZones > 0) ? (input_mesh_bytes + mixed_output_bytes) : 0;

  const auto estimated_peak_bytes =
    input_mesh_bytes + elvira_temp_bytes + mixed_output_bytes + merge_allowance_bytes;
  const auto requested_pool_bytes = estimated_peak_bytes * 2;

  SLIC_INFO(axom::fmt::format("Pool estimate: input_mesh={} mixed_zones={} clean_zones={} "
                              "fragments={} max_materials_per_mixed_zone={}",
                              input_mesh_bytes,
                              fragment_estimate.mixedZones,
                              fragment_estimate.cleanZones,
                              num_fragments,
                              max_materials_per_mixed_zone));
  SLIC_INFO(axom::fmt::format("Pool estimate breakdown: temp={} mixed_output={} merge_allowance={} "
                              "estimated_peak={}",
                              elvira_temp_bytes,
                              mixed_output_bytes,
                              merge_allowance_bytes,
                              estimated_peak_bytes));
  SLIC_INFO(axom::fmt::format("Pool estimate request: {} (2x estimated peak)",
                              requested_pool_bytes));

  return requested_pool_bytes;
}

//--------------------------------------------------------------------------------
void HMApplication::adjustMesh(conduit::Node&) { }

//--------------------------------------------------------------------------------
bool HMApplication::loadMesh(conduit::Node& n_mesh, const std::string& path)
{
  AXOM_ANNOTATE_SCOPE("loadMesh");
#if defined(CONDUIT_RELAY_IO_HDF5_ENABLED)
  std::string protocol("hdf5");
#else
  std::string protocol("yaml");
#endif
  bool retval = false;

  if(axom::utilities::filesystem::pathExists(path))
  {
    conduit::Node n_domain;
    conduit::relay::io::blueprint::load_mesh(path, n_domain);
    // Move the domain contents into n_mesh, removing an extra level
    n_mesh.move(n_domain["domain_000000"]);
    retval = true;
  }
  return retval;
}

//--------------------------------------------------------------------------------
void HMApplication::saveMesh(const conduit::Node& n_mesh, const std::string& path)
{
#if defined(CONDUIT_RELAY_IO_HDF5_ENABLED)
  std::string protocol("hdf5");
#else
  std::string protocol("yaml");
#endif
  conduit::relay::io::blueprint::save_mesh(n_mesh, path, protocol);
  SLIC_INFO(axom::fmt::format("Saved {}.root", path));
}

//--------------------------------------------------------------------------------
void HMApplication::conduit_debug_err_handler(const std::string& s1, const std::string& s2, int i1)
{
  SLIC_ERROR(axom::fmt::format("Error from Conduit: s1={}, s2={}, i1={}", s1, s2, i1));
  // This is on purpose.
  while(1);
}
