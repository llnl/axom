// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file quest_marching_cubes_example.cpp
 * \brief Extract an isocontour from a scalar field in a Conduit Blueprint mesh
*/

#include "axom/config.hpp"

// Implementation requires Conduit and Bump.
#ifndef AXOM_USE_CONDUIT
  #error "quest_marching_cubes_example.cpp requires conduit"
#endif
#ifndef AXOM_USE_BUMP
  #error "quest_marching_cubes_example.cpp requires bump"
#endif

// Axom includes
#include "axom/core.hpp"
#include "axom/slic.hpp"
#include "axom/bump/utilities/blueprint_utilities.hpp"
#include "axom/bump/utilities/conduit_memory.hpp"
#include "axom/mint/mesh/UnstructuredMesh.hpp"
#include "axom/primal/geometry/BoundingBox.hpp"
#include "axom/quest/MarchingCubes.hpp"
#include "axom/quest/MeshViewUtil.hpp"
#if defined(AXOM_USE_SIDRE)
  #include "axom/sidre.hpp"
#endif

#include "conduit_blueprint.hpp"
#include "conduit_relay_io_blueprint.hpp"
#ifdef AXOM_USE_MPI
  #include "conduit_blueprint_mpi.hpp"
  #include "conduit_relay_mpi_io_blueprint.hpp"
#endif

#include "axom/fmt.hpp"
#include "axom/CLI11.hpp"

#ifdef AXOM_USE_MPI
  #include "mpi.h"
#endif

// C/C++ includes
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <string>
#include <map>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <utility>
#include <vector>

namespace quest = axom::quest;
namespace slic = axom::slic;
#if defined(AXOM_USE_SIDRE)
namespace sidre = axom::sidre;
#endif
namespace mint = axom::mint;

using RuntimePolicy = axom::runtime_policy::Policy;

//-----------------------------------------------------------------------------
// converts the input string into an 80 character string
// padded on both sides with '=' symbols
//-----------------------------------------------------------------------------
std::string banner(const std::string& str) { return axom::fmt::format("{:=^80}", str); }

//-----------------------------------------------------------------------------
// Struct to parse and store the input parameters
//-----------------------------------------------------------------------------
struct Input
{
public:
  std::string meshFile;
  std::string topologyName {"mesh"};
  std::string fieldName;
  bool listFields {false};

  double contourVal {1.0};

  std::string outputName {"contour_mesh"};
  bool skipContourOutput {false};
  std::string blueprintContourFile;

  RuntimePolicy policy {RuntimePolicy::seq};

  quest::MarchingCubesDataParallelism dataParallelism = quest::MarchingCubesDataParallelism::byPolicy;

  bool useBumpBackend {false};

  // Optional Umpire pool for MarchingCubes allocations.
  bool useDevicePool {false};
  int devicePoolInitialSizeGiB {0};

  // Distinct MarchingCubes objects count.
  int objectRepCount {1};
  // Contour generation count for each MarchingCubes object.
  int contourGenCount {1};
  // Number of masking cycles.
  int maskCount {1};

  std::string annotationMode {"none"};

private:
  bool _verboseOutput {false};

  // clang-format off
  const std::map<std::string, quest::MarchingCubesDataParallelism> s_validImplChoices
  {
    {"byPolicy", quest::MarchingCubesDataParallelism::byPolicy}
    , {"hybridParallel", quest::MarchingCubesDataParallelism::hybridParallel}
    , {"fullParallel", quest::MarchingCubesDataParallelism::fullParallel}
  };
  // clang-format on

public:
  bool isVerbose() const { return _verboseOutput; }

  void parse(int argc, char** argv, axom::CLI::App& app)
  {
    app.add_option("-p, --policy", policy)
      ->description("Set runtime policy for point query method")
      ->capture_default_str()
      ->transform(axom::CLI::CheckedTransformer(axom::runtime_policy::s_nameToPolicy));

    app.add_option("--dataParallelism", dataParallelism)
      ->description("Set full or partial data-parallelism, or by-policy (legacy backend only)")
      ->capture_default_str()
      ->transform(axom::CLI::CheckedTransformer(s_validImplChoices));

    auto* bumpOption =
      app.add_flag("--useBumpBackend", useBumpBackend)
        ->description("Use the Bump backend, which also supports unstructured topologies")
        ->capture_default_str();

#if defined(AXOM_USE_UMPIRE)
    app.add_flag("--useDevicePool", useDevicePool)
      ->description("Use an Umpire pool for MarchingCubes allocations")
      ->capture_default_str();

    app.add_option("--devicePoolInitialSizeGiB", devicePoolInitialSizeGiB)
      ->description("Initial size of the MarchingCubes pool in GiB")
      ->capture_default_str()
      ->check(axom::CLI::NonNegativeNumber);
#endif

    app.add_option("-m,--mesh-file", meshFile)
      ->description("Path to a Conduit Blueprint computational mesh")
      ->check(axom::CLI::ExistingFile)
      ->required();

    app.add_option("-t,--topology", topologyName)
      ->description("Name of the Blueprint topology to contour")
      ->capture_default_str();

    auto* fieldOption = app.add_option("-f,--field", fieldName)
                          ->description(
                            "Name of the vertex-associated float64 scalar field to contour; "
                            "required unless --list-fields is used");

    app.add_flag("--list-fields", listFields)
      ->description("List scalar fields, ranges, and contour eligibility for the selected backend")
      ->capture_default_str()
      ->excludes(fieldOption);

    app.add_flag("-v,--verbose,!--no-verbose", _verboseOutput)
      ->description("Enable/disable verbose output")
      ->capture_default_str();

    app.add_option("--contourVal", contourVal)->description("Contour value")->capture_default_str();

    app.add_option("-o,--output", outputName)
      ->description("Base name of the output contour mesh files")
      ->capture_default_str();

    auto* skipOutput = app.add_flag("--skip-contour-output", skipContourOutput)
                         ->description("Skip converting and writing the contour mesh")
                         ->capture_default_str();

    app.add_option("--blueprint-contour-file", blueprintContourFile)
      ->description("Also write the Bump backend's Blueprint contour to this file")
      ->needs(bumpOption)
      ->excludes(skipOutput);

    //
    // Number of repetitions to run
    //

    app.add_option("--objectReps", objectRepCount)
      ->description("Number of MarchingCube object repetitions to run")
      ->capture_default_str();

    app.add_option("--contourGenReps", contourGenCount)
      ->description("Number of contour repetitions to run for each MarchingCubes object")
      ->capture_default_str();

    app.add_option("--maskCount", maskCount)
      ->description(
        "Group the cells using this many masking groups to test masking "
        "(default to 1). The groups are stored in a generated element field "
        "named 'mask', so the input mesh must not already have a field of that name.")
      ->capture_default_str()
      ->check(axom::CLI::Range(1, std::numeric_limits<int>::max()));

#ifdef AXOM_USE_CALIPER
    app.add_option("--caliper", annotationMode)
      ->description(
        "Caliper annotation mode. Valid options include 'none' and 'report'. "
        "Use 'help' to see full list.")
      ->capture_default_str()
      ->check(axom::utilities::ValidCaliperMode);
#endif

    app.get_formatter()->column_width(60);

    // could throw an exception
    app.parse(argc, argv);

    if(fieldName.empty() && !listFields)
    {
      throw axom::CLI::RequiredError("--field");
    }

    if(!blueprintContourFile.empty())
    {
      // Each mask value makes a separate computeIsocontour() call.
      if(maskCount > 1)
      {
        throw axom::CLI::ValidationError("--blueprint-contour-file", "requires --maskCount 1");
      }
      const auto outputPath = [](const std::string& name) {
        auto path = std::filesystem::absolute(name).lexically_normal().string();
#ifdef _WIN32
        axom::utilities::string::toLower(path);
#endif
        return path;
      };
      if(outputPath(blueprintContourFile) == outputPath(outputName))
      {
        throw axom::CLI::ValidationError("--blueprint-contour-file", "must differ from --output");
      }
    }

    slic::setLoggingMsgLevel(_verboseOutput ? slic::message::Debug : slic::message::Info);
  }
};

//!@brief Our allocator id, based on execution policy.
static int s_allocatorId = axom::INVALID_ALLOCATOR_ID;  // Set in main.

#if defined(AXOM_USE_UMPIRE)
//!@brief Create an Umpire pool on top of \a allocatorId and return the pool's allocator id.
int makeMarchingCubesPoolAllocator(int allocatorId, int initialPoolSizeGiB)
{
  constexpr std::size_t nextPoolSize = 1 << 20;
  constexpr std::size_t alignment = 256;
  const std::size_t initialPoolSize =
    initialPoolSizeGiB > 0 ? static_cast<std::size_t>(initialPoolSizeGiB) << 30 : 1;

  auto& resourceManager = umpire::ResourceManager::getInstance();
  // Axom's malloc ID is not registered with Umpire. Back host pools with its HOST resource.
  auto allocator = (allocatorId == axom::MALLOC_ALLOCATOR_ID)
    ? resourceManager.getAllocator(umpire::resource::Host)
    : resourceManager.getAllocator(allocatorId);
  const std::string poolName = allocator.getName() + "_MC_POOL";
  auto pool = resourceManager.makeAllocator<umpire::strategy::QuickPool>(poolName,
                                                                         allocator,
                                                                         initialPoolSize,
                                                                         nextPoolSize,
                                                                         alignment);
  SLIC_INFO(axom::fmt::format("Using MarchingCubes pool allocator {} with {} initial bytes",
                              pool.getId(),
                              initialPoolSize));
  return pool.getId();
}
#endif

namespace
{

enum class ReductionOperation
{
  Min,
  Max,
  Sum,
  LogicalAnd
};

/*!
 * \brief Applies \a operation to \a value across all ranks.
 *
 * \return The reduced value, or \a value in builds without MPI.
 * \note Collective: All MPI ranks must call this function in the same order.
 */
template <typename T>
T allReduce(T value, ReductionOperation operation)
{
#ifdef AXOM_USE_MPI
  MPI_Op mpiOperation = MPI_OP_NULL;
  switch(operation)
  {
  case ReductionOperation::Min:
    mpiOperation = MPI_MIN;
    break;
  case ReductionOperation::Max:
    mpiOperation = MPI_MAX;
    break;
  case ReductionOperation::Sum:
    mpiOperation = MPI_SUM;
    break;
  case ReductionOperation::LogicalAnd:
    mpiOperation = MPI_LAND;
    break;
  }
  SLIC_ASSERT(mpiOperation != MPI_OP_NULL);

  T result {};
  MPI_Allreduce(&value, &result, 1, axom::mpi_traits<T>::type, mpiOperation, MPI_COMM_WORLD);
  return result;
#else
  AXOM_UNUSED_VAR(operation);
  return value;
#endif
}

}  // namespace

/// Computes the global min, max and sum of \a inVal.
/// \note Collective: All MPI ranks must call this function.
template <typename T>
void getMinMaxSum(T inVal, T& minVal, T& maxVal, T& sumVal)
{
  minVal = allReduce(inVal, ReductionOperation::Min);
  maxVal = allReduce(inVal, ReductionOperation::Max);
  sumVal = allReduce(inVal, ReductionOperation::Sum);
}

Input params;

/// Name of the element field the example generates to test masking.
const std::string s_maskFieldName {"mask"};

int myRank = -1, numRanks = -1;  // MPI stuff, set in main().

/*!
 * Conduit recognizes a Windows drive letter only when a backslash follows it ("C:\").
 * Otherwise it reads the colon as a file:subpath separator, so use native separators.
 */
std::string conduitPath(std::string path)
{
#ifdef _WIN32
  std::replace(path.begin(), path.end(), '/', '\\');
#endif
  return path;
}

/// Generic computational mesh, to hold cell and node data.
struct BlueprintStructuredMesh
{
public:
  /// Loads \a meshFile in parallel and computes global mesh properties.
  /// \note Collective: All MPI ranks must call this constructor.
  explicit BlueprintStructuredMesh(const std::string& meshFile, const std::string& topologyName)
    : _topologyName(topologyName)
    , _topologyPath("topologies/" + topologyName)
  {
    readBlueprintMesh(meshFile);
    if(params.isVerbose())
    {
      for(int d = 0; d < _mdMesh.number_of_children(); ++d)
      {
        if(isStructured(d))
        {
          SLIC_INFO(axom::fmt::format("dom[{}] size={}", d, domainLengths(d)));
        }
        else
        {
          SLIC_INFO(axom::fmt::format("dom[{}] cells={}, nodes={}", d, cellCount(d), nodeCount(d)));
        }
      }
    }
  }

  /// Return the blueprint mesh in a conduit::Node
  conduit::Node& asConduitNode() { return _mdMesh; }

  /// Get number of domains in the multidomain mesh
  axom::IndexType domainCount() const { return _domCount; }

  //// Whether mesh is empty locally.
  bool empty() const { return _domCount == 0; }

  /// Get domain group.
  conduit::Node& domain(axom::IndexType domainIdx)
  {
    SLIC_ASSERT(domainIdx >= 0 && domainIdx < _domCount);
    return _mdMesh.child(domainIdx);
  }

  const conduit::Node& domain(axom::IndexType domainIdx) const
  {
    SLIC_ASSERT(domainIdx >= 0 && domainIdx < _domCount);
    return _mdMesh.child(domainIdx);
  }

  template <int DIM>
  axom::quest::MeshViewUtil<DIM> getDomainView(axom::IndexType domainId)
  {
    return axom::quest::MeshViewUtil<DIM>(domain(domainId), _topologyName);
  }

  template <int DIM>
  axom::quest::MeshViewUtil<DIM> getDomainView(axom::IndexType domainId) const
  {
    return axom::quest::MeshViewUtil<DIM>(domain(domainId), _topologyName);
  }

  /*!
   * @brief Get the number of cells in each direction of a blueprint single domain.
   *
   * @param domId Index of domain
   * @lengths Space for dimension() numbers.
   */
  void domainLengths(axom::IndexType domId, axom::IndexType* lengths) const
  {
    const conduit::Node& dom = domain(domId);
    SLIC_ASSERT_MSG(dom.fetch_existing(_coordsetPath + "/type").as_string() == "explicit",
                    axom::fmt::format("Currently only supporting explicit coordinate types."
                                      "  '{}/type' is '{}'",
                                      _coordsetPath,
                                      dom.fetch_existing(_coordsetPath + "/type").as_string()));
    const conduit::Node& dimsNode = dom.fetch_existing(_topologyPath + "/elements/dims");
    for(int i = 0; i < _ndims; ++i)
    {
      lengths[i] = static_cast<axom::IndexType>(dimsNode[i].to_int64());
    }
  }

  axom::Array<axom::IndexType> domainLengths(axom::IndexType domainId) const
  {
    axom::Array<axom::IndexType> rval(_ndims, _ndims);
    domainLengths(domainId, rval.data());
    return rval;
  }

  /// Returns the number of cells in a domain
  int cellCount(axom::IndexType domId) const
  {
    return static_cast<int>(
      conduit::blueprint::mesh::topology::length(domain(domId).fetch_existing(_topologyPath)));
  }

  /// Returns the number of cells in all mesh domains
  int cellCount() const
  {
    int rval = 0;
    for(int domId = 0; domId < _mdMesh.number_of_children(); ++domId)
    {
      rval += cellCount(domId);
    }
    return rval;
  }

  /// Returns the number of nodes in a domain
  int nodeCount(axom::IndexType domId) const
  {
    if(isStructured(domId))
    {
      auto shape = domainLengths(domId);
      int rval = 1;
      for(const auto& l : shape)
      {
        rval *= 1 + l;
      }
      return rval;
    }
    return static_cast<int>(
      conduit::blueprint::mesh::coordset::length(domain(domId).fetch_existing(_coordsetPath)));
  }

  /// Returns the number of nodes in all mesh domains
  int nodeCount() const
  {
    int rval = 0;
    for(int domId = 0; domId < _mdMesh.number_of_children(); ++domId)
    {
      rval += nodeCount(domId);
    }
    return rval;
  }

  int dimension() const { return _ndims; }

  bool isStructured(axom::IndexType domId) const
  {
    return domain(domId).fetch_existing(_topologyPath + "/type").as_string() == "structured";
  }

  bool isStridedStructured(axom::IndexType domId) const
  {
    return isStructured(domId) &&
      domain(domId).fetch_existing(_topologyPath + "/elements/dims").has_child("strides");
  }

  /// Checks whether the blueprint is valid and prints diagnostics.
  /// \note Collective: All MPI ranks must call this function.
  bool isValid() const
  {
    conduit::Node info;
#ifdef AXOM_USE_MPI
    if(!conduit::blueprint::mpi::verify("mesh", _mdMesh, info, MPI_COMM_WORLD))
#else
    if(!conduit::blueprint::verify("mesh", _mdMesh, info))
#endif
    {
      SLIC_INFO("Invalid blueprint for mesh: \n" << info.to_yaml());
      slic::flushStreams();
      return false;
    }
    return true;
  }

  void printMeshInfo() const { _mdMesh.print(); }

  /// Copies all mesh arrays to the memory of \a allocId, which \a ExecSpace can access.
  template <typename ExecSpace>
  void copyMeshToMemorySpace(int allocId)
  {
    AXOM_ANNOTATE_SCOPE("copyMeshToMemorySpace");
    conduit::Node newMesh;
    axom::bump::utilities::copy<ExecSpace>(newMesh, _mdMesh, allocId);
    _mdMesh.swap(newMesh);
  }

private:
  int _ndims {-1};
  conduit::Node _mdMesh;
  axom::IndexType _domCount;
  const std::string _topologyName;
  const std::string _topologyPath;
  std::string _coordsetPath;

  /*!
    @brief Read a blueprint mesh into conduit::Node _mdMesh.
  */
  void readBlueprintMesh(const std::string& meshFilename)
  {
    SLIC_ASSERT(!meshFilename.empty());

    _mdMesh.reset();
#ifdef AXOM_USE_MPI
    conduit::relay::mpi::io::blueprint::load_mesh(conduitPath(meshFilename), _mdMesh, MPI_COMM_WORLD);
#else
    conduit::relay::io::blueprint::load_mesh(conduitPath(meshFilename), _mdMesh);
#endif
    SLIC_ASSERT(conduit::blueprint::mesh::is_multi_domain(_mdMesh));
    _domCount = conduit::blueprint::mesh::number_of_domains(_mdMesh);

    if(_domCount > 0)
    {
      if(!_mdMesh[0].has_path(_topologyPath))
      {
        const std::vector<std::string> topologyNames = _mdMesh[0].has_child("topologies")
          ? _mdMesh[0].fetch_existing("topologies").child_names()
          : std::vector<std::string> {};
        SLIC_ERROR(axom::fmt::format("Mesh has no topology '{}'. Its topologies are: [{}].",
                                     _topologyName,
                                     axom::fmt::join(topologyNames, ", ")));
      }
      auto coordsetName = _mdMesh[0].fetch_existing(_topologyPath + "/coordset").as_string();
      _coordsetPath = axom::fmt::format("coordsets/{}", coordsetName);
      SLIC_ASSERT(_mdMesh[0].has_path(_coordsetPath));
      const conduit::Node coordsetNode = _mdMesh[0].fetch_existing(_coordsetPath);
      _ndims = conduit::blueprint::mesh::coordset::dims(coordsetNode);
    }
    _ndims = allReduce(_ndims, ReductionOperation::Max);
    SLIC_ASSERT(_ndims > 0);

    SLIC_ASSERT(isValid());
  }
};  // BlueprintStructuredMesh

namespace
{

/// Returns the reason this domain cannot be contoured, or an empty string on success.
std::string contourDomainIssue(const BlueprintStructuredMesh& mesh, axom::IndexType domainIdx)
{
  const conduit::Node& domain = mesh.domain(domainIdx);
  if(domain.has_path("fields/" + s_maskFieldName))
  {
    return axom::fmt::format("field '{}' already exists and is reserved for masking",
                             s_maskFieldName);
  }

  const std::string path = "topologies/" + params.topologyName;
  if(!domain.has_path(path))
  {
    return axom::fmt::format("topology '{}' is missing", params.topologyName);
  }
  const conduit::Node& topology = domain.fetch_existing(path);
  const auto& coords =
    domain.fetch_existing("coordsets/" + topology.fetch_existing("coordset").as_string());
  const auto dim = conduit::blueprint::mesh::coordset::dims(coords);
  if((dim != 2 && dim != 3) || dim != mesh.dimension())
  {
    return "all domains must have the same dimension (2D or 3D)";
  }
  if(coords.has_child("values"))
  {
    for(const auto& component : coords.fetch_existing("values").children())
    {
      if(!component.dtype().is_float64())
      {
        return "coordinate values must be float64";
      }
    }
  }

  const std::string type = topology.fetch_existing("type").as_string();
  if(type == "structured")
  {
    return {};
  }

  if(type == "unstructured")
  {
    if(!topology.has_path("elements/shape"))
    {
      return "unstructured topology must have a single shape";
    }
    const std::string shape = topology.fetch_existing("elements/shape").as_string();
    if(shape != (dim == 3 ? "hex" : "quad"))
    {
      return axom::fmt::format("unsupported unstructured shape '{}'", shape);
    }
  }
  else if(type != "uniform" && type != "rectilinear")
  {
    return axom::fmt::format("unsupported topology type '{}'", type);
  }
  return params.useBumpBackend ? "" : "requires --useBumpBackend";
}

/// Returns the union of \a localStrings over all MPI ranks.
/// \note Collective: All MPI ranks must call this function.
std::set<std::string> allUnion(const std::set<std::string>& localStrings)
{
#ifdef AXOM_USE_MPI
  // Pack the strings into one null-separated buffer and all-gather the buffers.
  std::string packed = axom::fmt::format("{}", axom::fmt::join(localStrings, std::string(1, '\0')));
  if(!localStrings.empty())
  {
    packed.push_back('\0');
  }

  int localSize = static_cast<int>(packed.size());
  std::vector<int> sizes(numRanks);
  MPI_Allgather(&localSize, 1, MPI_INT, sizes.data(), 1, MPI_INT, MPI_COMM_WORLD);

  std::vector<int> displacements(numRanks);
  axom::exclusive_scan<axom::SEQ_EXEC>(sizes, displacements);

  std::string gathered(displacements.back() + sizes.back(), '\0');
  MPI_Allgatherv(packed.data(),
                 localSize,
                 MPI_CHAR,
                 gathered.data(),
                 sizes.data(),
                 displacements.data(),
                 MPI_CHAR,
                 MPI_COMM_WORLD);

  const auto strings = axom::utilities::string::split(gathered, '\0');
  return {strings.begin(), strings.end()};
#else
  return localStrings;
#endif
}

/// Returns the sorted names of the fields on any domain of any rank.
/// \note Collective: All MPI ranks must call this function.
std::vector<std::string> getFieldNames(const BlueprintStructuredMesh& mesh)
{
  std::set<std::string> localNames;
  for(axom::IndexType domainIdx = 0; domainIdx < mesh.domainCount(); ++domainIdx)
  {
    const conduit::Node& domain = mesh.domain(domainIdx);
    if(domain.has_child("fields"))
    {
      for(const auto& name : domain.fetch_existing("fields").child_names())
      {
        localNames.insert(name);
      }
    }
  }

  const std::set<std::string> globalNames = allUnion(localNames);
  return std::vector<std::string>(globalNames.begin(), globalNames.end());
}

using ScalarRange = axom::primal::BoundingBox<double, 1>;

/// Returns the string at \a field[\a child], or a placeholder if it is missing or not a string.
std::string stringOrPlaceholder(const conduit::Node& field, const std::string& child)
{
  if(!field.has_child(child))
  {
    return "<missing>";
  }
  const conduit::Node& node = field.fetch_existing(child);
  return node.dtype().is_string() ? node.as_string() : "<invalid>";
}

/// Metadata for one field. Inspecting it does not read the field values.
struct FieldInfo
{
  std::string centering;
  std::string topology;
  const conduit::Node* values {nullptr};
  std::vector<std::string> issues;
};

std::optional<FieldInfo> inspectField(const conduit::Node& domain, const std::string& fieldName)
{
  if(!domain.has_child("fields") || !domain.fetch_existing("fields").has_child(fieldName))
  {
    return std::nullopt;
  }

  const auto& field = domain.fetch_existing("fields").child(fieldName);
  FieldInfo info;
  info.topology = stringOrPlaceholder(field, "topology");
  info.centering = stringOrPlaceholder(field, "association");
  info.values = field.has_child("values") ? &field.fetch_existing("values") : nullptr;

  if(!info.values || !info.values->dtype().is_float64())
  {
    info.issues.push_back("type must be float64");
  }
  if(info.centering != "vertex")
  {
    info.issues.push_back("centering must be vertex");
  }
  if(info.topology != params.topologyName)
  {
    info.issues.push_back(axom::fmt::format("topology must be '{}'", params.topologyName));
  }
  if(params.useBumpBackend && info.issues.empty() && domain.has_path("topologies/" + info.topology))
  {
    const auto error = axom::bump::utilities::vertexFieldIndexingError(
      domain.fetch_existing("topologies/" + info.topology),
      field,
      fieldName);
    if(!error.empty())
    {
      info.issues.push_back(error);
    }
  }
  return info;
}

/*!
 * \brief Checks \a fieldName in each local domain and warns about invalid domains.
 *
 * \return True if every domain on every rank can contour the field.
 * \note Collective: All MPI ranks must call this function.
 */
bool validateContourField(const BlueprintStructuredMesh& mesh, const std::string& fieldName)
{
  bool localValid = true;
  for(axom::IndexType domainIdx = 0; domainIdx < mesh.domainCount(); ++domainIdx)
  {
    auto field = inspectField(mesh.domain(domainIdx), fieldName);
    auto reasons = field ? std::move(field->issues) : std::vector<std::string> {"field is missing"};
    const auto issue = contourDomainIssue(mesh, domainIdx);
    if(!issue.empty())
    {
      reasons.push_back(issue);
    }
    if(!reasons.empty())
    {
      localValid = false;
      // Warn rather than error so ranks report invalid domains before agreeing on an outcome below.
      SLIC_WARNING(axom::fmt::format("Cannot contour field '{}' in local domain {}: {}",
                                     fieldName,
                                     domainIdx,
                                     axom::fmt::join(reasons, "; ")));
    }
  }

  const bool globalValid = allReduce(localValid ? 1 : 0, ReductionOperation::LogicalAnd) != 0;
  SLIC_INFO_IF(
    !globalValid && myRank == 0,
    axom::fmt::format("Field '{}' cannot be contoured; see the warnings above.", fieldName));

  return globalValid;
}

struct FieldSummary
{
  int presentDomains {0};
  int numericDomains {0};
  int hasNan {0};
  ScalarRange valueRange;
  std::set<std::string> topologies;
  std::set<std::string> types;
  std::set<std::string> centerings;
  std::set<std::string> issues;
};

FieldSummary summarizeLocalField(const BlueprintStructuredMesh& mesh, const std::string& fieldName)
{
  FieldSummary summary;
  for(axom::IndexType domainIdx = 0; domainIdx < mesh.domainCount(); ++domainIdx)
  {
    const auto field = inspectField(mesh.domain(domainIdx), fieldName);
    if(!field)
    {
      continue;
    }

    ++summary.presentDomains;
    summary.topologies.insert(field->topology);
    summary.centerings.insert(field->centering);
    summary.types.insert(field->values ? field->values->dtype().name() : "<missing>");
    summary.issues.insert(field->issues.begin(), field->issues.end());

    const auto* values = field->values;
    if(values == nullptr || !values->dtype().is_number())
    {
      continue;
    }

    ++summary.numericDomains;
    const auto accessor = values->as_double_accessor();
    for(conduit::index_t valueIdx = 0; valueIdx < accessor.number_of_elements(); ++valueIdx)
    {
      const double value = accessor[valueIdx];
      if(std::isnan(value))
      {
        summary.hasNan = 1;
      }
      else
      {
        summary.valueRange.addPoint(ScalarRange::PointType {value});
      }
    }
  }
  return summary;
}

/*!
 * \brief Prints a table of numeric fields and their global properties on rank 0.
 *
 * \note Collective: All MPI ranks must call this function. Each rank performs the same sequence
 * of reductions for every field, including fields it does not have.
 */
void printFieldSummary(const BlueprintStructuredMesh& mesh)
{
  const auto fieldNames = getFieldNames(mesh);
  const int globalDomainCount =
    allReduce(static_cast<int>(mesh.domainCount()), ReductionOperation::Sum);

  // A conflict on any domain affects every field, including fields on other ranks.
  std::set<std::string> localIssues;
  for(axom::IndexType domainIdx = 0; domainIdx < mesh.domainCount(); ++domainIdx)
  {
    const auto issue = contourDomainIssue(mesh, domainIdx);
    if(!issue.empty())
    {
      localIssues.insert(issue);
    }
  }
  const auto domainIssues = allUnion(localIssues);

  std::string output = axom::fmt::format("Scalar fields across {} domain{}:\n",
                                         globalDomainCount,
                                         globalDomainCount == 1 ? "" : "s");
  using TableRow = std::array<std::string, 6>;
  std::vector<TableRow> rows {
    {{"Name", "Topology", "Type", "Centering", "Global range", "Marching Cubes"}}};

  for(const auto& fieldName : fieldNames)
  {
    const FieldSummary local = summarizeLocalField(mesh, fieldName);
    FieldSummary global;
    global.numericDomains = allReduce(local.numericDomains, ReductionOperation::Sum);
    if(global.numericDomains == 0)
    {
      continue;
    }

    global.presentDomains = allReduce(local.presentDomains, ReductionOperation::Sum);
    global.hasNan = allReduce(local.hasNan, ReductionOperation::Max);
    global.topologies = allUnion(local.topologies);
    global.types = allUnion(local.types);
    global.centerings = allUnion(local.centerings);
    global.issues = allUnion(local.issues);

    const int hasRange = allReduce(local.valueRange.isValid() ? 1 : 0, ReductionOperation::Max);
    if(hasRange != 0)
    {
      global.valueRange.addPoint(
        ScalarRange::PointType {allReduce(local.valueRange.getMin()[0], ReductionOperation::Min)});
      global.valueRange.addPoint(
        ScalarRange::PointType {allReduce(local.valueRange.getMax()[0], ReductionOperation::Max)});
    }

    std::string range = "empty";
    if(global.valueRange.isValid())
    {
      range = axom::fmt::format("[{:.3g}, {:.3g}]",
                                global.valueRange.getMin()[0],
                                global.valueRange.getMax()[0]);
      if(global.hasNan != 0)
      {
        range += " (contains NaN)";
      }
    }
    else if(global.hasNan != 0)
    {
      range = "NaN only";
    }

    std::vector<std::string> reasons;
    if(global.presentDomains != globalDomainCount)
    {
      reasons.push_back(axom::fmt::format("missing on {} of {} domains",
                                          globalDomainCount - global.presentDomains,
                                          globalDomainCount));
    }
    reasons.insert(reasons.end(), global.issues.begin(), global.issues.end());
    reasons.insert(reasons.end(), domainIssues.begin(), domainIssues.end());
    const std::string contourable =
      reasons.empty() ? "yes" : axom::fmt::format("no: {}", axom::fmt::join(reasons, "; "));

    rows.push_back({{fieldName,
                     axom::fmt::format("{}", axom::fmt::join(global.topologies, ", ")),
                     axom::fmt::format("{}", axom::fmt::join(global.types, ", ")),
                     axom::fmt::format("{}", axom::fmt::join(global.centerings, ", ")),
                     range,
                     contourable}});
  }

  std::array<std::size_t, 6> widths {};
  for(const auto& row : rows)
  {
    for(std::size_t column = 0; column < row.size(); ++column)
    {
      widths[column] = std::max(widths[column], row[column].size());
    }
  }
  for(const auto& row : rows)
  {
    for(std::size_t column = 0; column < row.size() - 1; ++column)
    {
      output += axom::fmt::format("{:<{}} | ", row[column], widths[column]);
    }
    output += row.back() + "\n";
  }

  if(rows.size() == 1)
  {
    output += "(none)\n";
  }

  if(myRank == 0)
  {
    SLIC_INFO(output);
  }
}

}  // namespace

/// Prints global timing statistics.
/// \note Collective: All MPI ranks must call this function.
void printTimingStats(axom::utilities::Timer& t, const std::string& description)
{
  {
    double minCompute, maxCompute, sumCompute;
    getMinMaxSum(t.elapsedTimeInSec(), minCompute, maxCompute, sumCompute);

    const auto count = t.cycleCount();
    if(count > 1)
    {
      SLIC_INFO(
        axom::fmt::format("'{}' took {{avg:{}, min:{}, max:{}}} seconds (avg of {} samples)",
                          description,
                          sumCompute / count / numRanks,
                          minCompute / count,
                          maxCompute / count,
                          count));
    }
    else
    {
      SLIC_INFO(axom::fmt::format("'{}' took {{avg:{}, min:{}, max:{}}} seconds",
                                  description,
                                  sumCompute / numRanks,
                                  minCompute,
                                  maxCompute,
                                  count));
    }
  }
}

/// Writes the blueprint mesh to disk.
/// \note Collective: All MPI ranks must call this function.
void saveMesh(const conduit::Node& mesh, const std::string& filename)
{
  AXOM_ANNOTATE_SCOPE("save mesh (conduit)");

#ifdef AXOM_USE_MPI
  conduit::relay::mpi::io::blueprint::save_mesh(mesh, conduitPath(filename), "hdf5", MPI_COMM_WORLD);
#else
  conduit::relay::io::blueprint::save_mesh(mesh, conduitPath(filename), "hdf5");
#endif
}

#if defined(AXOM_USE_SIDRE)
/// Writes the blueprint mesh to disk.
/// \note Collective: All MPI ranks must call this function.
void saveMesh(const sidre::Group& mesh, const std::string& filename)
{
  AXOM_ANNOTATE_SCOPE("save mesh (sidre)");

  conduit::Node tmpMesh;
  mesh.createNativeLayout(tmpMesh);
  {
    conduit::Node info;
  #ifdef AXOM_USE_MPI
    if(!conduit::blueprint::mpi::verify("mesh", tmpMesh, info, MPI_COMM_WORLD))
  #else
    if(!conduit::blueprint::verify("mesh", tmpMesh, info))
  #endif
    {
      SLIC_INFO("Invalid blueprint for mesh: \n" << info.to_yaml());
      slic::flushStreams();
      assert(false);
    }
    // info.print();
  }
  saveMesh(tmpMesh, filename);
}
#endif

template <int DIM, typename ExecSpace>
struct ContourRunner
{
  ContourRunner() : m_parentCellIdField("parentCellIds"), m_domainIdField("domainIdField") { }

  const std::string m_parentCellIdField;
  const std::string m_domainIdField;

  /// Runs the contour loops, prints statistics, and writes the output mesh.
  /// \note Collective: All MPI ranks must call this function.
  void run(BlueprintStructuredMesh& computationalMesh)
  {
    AXOM_ANNOTATE_SCOPE("run contour");

    // Conduit data is in host memory. Move the contour input to device memory when needed.
    if(s_allocatorId != axom::execution_space<axom::SEQ_EXEC>::allocatorID())
    {
      AXOM_ANNOTATE_SCOPE("move mesh to device memory");
      computationalMesh.copyMeshToMemorySpace<ExecSpace>(s_allocatorId);
    }

#if defined(AXOM_USE_UMPIRE)
    /*
      Make sure data is correctly on host or device.
      We don't test with Unified memory because it's too forgiving.
    */
    if(!computationalMesh.empty())
    {
      AXOM_ANNOTATE_SCOPE("move mesh from unified memory");

      std::string resourceName = "HOST";
      umpire::ResourceManager& rm = umpire::ResourceManager::getInstance();
      const std::string dataPath = axom::fmt::format("fields/{}/values", params.fieldName);
      void* dataPtr = computationalMesh.domain(0).fetch_existing(dataPath).data_ptr();
      bool dataFromUmpire = rm.hasAllocator(dataPtr);
      if(dataFromUmpire)
      {
        umpire::Allocator allocator = rm.getAllocator(dataPtr);
        resourceName = allocator.getName();
      }
      SLIC_INFO(axom::fmt::format("Running with policy {} and field '{}' on {}",
                                  params.policy,
                                  params.fieldName,
                                  resourceName));
      if(params.policy == axom::runtime_policy::Policy::seq)
      {
        SLIC_ASSERT(resourceName == "HOST");
      }
  #if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
      else if(params.policy == axom::runtime_policy::Policy::omp)
      {
        SLIC_ASSERT(resourceName == "HOST");
      }
  #endif
      else
      {
        SLIC_ASSERT(resourceName == "DEVICE");
      }
    }
#endif

    int mcAllocatorId = s_allocatorId;
#if defined(AXOM_USE_UMPIRE)
    if(params.useDevicePool)
    {
      mcAllocatorId = makeMarchingCubesPoolAllocator(s_allocatorId, params.devicePoolInitialSizeGiB);
    }
#endif

    // One-time initializations
    axom::utilities::Timer initializationTimer(false);

    // Entire objectRepCount loop.
    axom::utilities::Timer objectRepLoopTimer(false);

    // All contourGenCount loops.
    axom::utilities::Timer contourGenLoopTimer(false);

    // params.objectRepCount setMesh calls
    axom::utilities::Timer setMeshTimer(false);

    // Time steady-state computeIsocontour calls
    axom::utilities::Timer contourTimer(false);

    // Time first contourIsocontour call after setMesh
    axom::utilities::Timer contourTimerM(false);

    std::unique_ptr<quest::MarchingCubes> mcPtr;
    const auto objectLoopName = axom::fmt::format("objectRepLoop {}", params.objectRepCount);
    AXOM_ANNOTATE_BEGIN(objectLoopName);
    objectRepLoopTimer.start();
    for(int j = 0; j < params.objectRepCount; ++j)
    {
      if(!mcPtr)
      {
        AXOM_ANNOTATE_SCOPE("MCInit");
        initializationTimer.start();
        mcPtr =
          std::make_unique<quest::MarchingCubes>(params.policy, mcAllocatorId, params.dataParallelism);
        mcPtr->setBackend(params.useBumpBackend ? quest::MarchingCubesBackend::bump
                                                : quest::MarchingCubesBackend::legacy);
        mcPtr->setMesh(computationalMesh.asConduitNode(), params.topologyName, s_maskFieldName);
        initializationTimer.stop();
      }
      auto& mc = *mcPtr;

      // Clear and set MarchingCubes object for a "new" mesh.
      setMeshTimer.start();
      mc.setMesh(computationalMesh.asConduitNode(), params.topologyName, s_maskFieldName);
      setMeshTimer.stop();

#ifdef AXOM_USE_MPI
      MPI_Barrier(MPI_COMM_WORLD);
#endif

      contourGenLoopTimer.start();
      for(int i = 0; i < params.contourGenCount; ++i)
      {
        SLIC_DEBUG(axom::fmt::format("MarchingCubes object rep {} of {}, contour run {} of {}:",
                                     j,
                                     params.objectRepCount,
                                     i,
                                     params.contourGenCount));
        mc.clearOutput();
        mc.setFunctionField(params.fieldName);
        for(int iMask = 0; iMask < params.maskCount; ++iMask)
        {
          mc.setMaskValue(iMask);
          // Synchronize so the timer covers only this call's device work.
          axom::utilities::Timer& timer = (i == 0) ? contourTimerM : contourTimer;
          axom::synchronize<ExecSpace>();
          timer.start();
          mc.computeIsocontour(params.contourVal);
          axom::synchronize<ExecSpace>();
          timer.stop();
        }
      }
      contourGenLoopTimer.stop();
    }
    objectRepLoopTimer.stop();
    AXOM_ANNOTATE_END(objectLoopName);
    SLIC_INFO(axom::fmt::format("Finished {} object reps x {} contour reps",
                                params.objectRepCount,
                                params.contourGenCount));
    printTimingStats(initializationTimer, axom::fmt::format("init"));
    printTimingStats(setMeshTimer, axom::fmt::format("setMesh"));
    printTimingStats(contourTimer, axom::fmt::format("steady-contour"));
    printTimingStats(contourTimerM, axom::fmt::format("first-contour"));
    printTimingStats(contourGenLoopTimer, axom::fmt::format("contourGenLoop"));
    printTimingStats(objectRepLoopTimer, axom::fmt::format("objectRepLoop"));

    auto& mc = *mcPtr;
    const auto globalCellCount = printRunStats(mc);

    if(params.skipContourOutput)
    {
      return;
    }

    // Blueprint omits empty domains. All ranks must agree whether to call the collective writer.
    if(!params.blueprintContourFile.empty() && globalCellCount == 0)
    {
      SLIC_WARNING_IF(myRank == 0,
                      axom::fmt::format("Empty contour, no Blueprint output written to '{}'. "
                                        "Any existing file is unchanged.",
                                        params.blueprintContourFile));
    }
    else if(!params.blueprintContourFile.empty())
    {
      AXOM_ANNOTATE_SCOPE("write blueprint contour");
      conduit::Node contourMesh;
      mc.populateContourMeshBlueprint(contourMesh);
      // The contour is in the execution space's memory; relay writes from host memory.
      conduit::Node hostContourMesh;
      axom::bump::utilities::copy<axom::SEQ_EXEC>(
        hostContourMesh,
        contourMesh,
        axom::execution_space<axom::SEQ_EXEC>::allocatorID());
      saveMesh(hostContourMesh, params.blueprintContourFile);
      SLIC_INFO(axom::fmt::format("Wrote Blueprint contour mesh to {}", params.blueprintContourFile));
    }

    // Put contour mesh in a mint object for output.
    AXOM_ANNOTATE_BEGIN("contour output");

    AXOM_ANNOTATE_BEGIN("convert to mint mesh");

#ifdef AXOM_MINT_USE_SIDRE
    std::string sidreGroupName = "contour_mesh";
    sidre::DataStore objectDS;
    auto* meshGroup = objectDS.getRoot()->createGroup(sidreGroupName);
    axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE> contourMesh(
      DIM,
      DIM == 2 ? mint::CellType::SEGMENT : mint::CellType::TRIANGLE,
      meshGroup);
#else
    axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE> contourMesh(
      DIM,
      DIM == 2 ? mint::CellType::SEGMENT : mint::CellType::TRIANGLE);
#endif
    axom::utilities::Timer extractTimer(false);
    extractTimer.start();
    mc.populateContourMesh(contourMesh, m_parentCellIdField, m_domainIdField);
    extractTimer.stop();
    printTimingStats(extractTimer, "extract");

    {
      axom::Array<axom::IndexType, 2> facetNodeIds;
      axom::Array<double, 2> facetNodeCoords;
      axom::Array<axom::IndexType, 1> facetParentIds;
      axom::Array<axom::IndexType> facetDomainIds;
      mc.relinquishContourData(facetNodeIds, facetNodeCoords, facetParentIds, facetDomainIds);
      SLIC_ASSERT(mc.getContourFacetCount() == 0);
    }
    AXOM_ANNOTATE_END("convert to mint mesh");

#if defined(AXOM_MINT_USE_SIDRE)
    if(contourMesh.hasSidreGroup())
    {
      assert(contourMesh.getSidreGroup() == meshGroup);
      // Write contour mesh to file.
      saveMesh(*contourMesh.getSidreGroup(), params.outputName);
      SLIC_INFO(axom::fmt::format("Wrote contour mesh to {}", params.outputName));
    }
    objectDS.getRoot()->destroyGroupAndData(sidreGroupName);
#endif

    AXOM_ANNOTATE_END("contour output");
  }

  /// Reports contour sizes and returns the total cell count across all ranks.
  /// \note Collective: All MPI ranks must call this function.
  axom::IndexType printRunStats(const quest::MarchingCubes& mc)
  {
    axom::IndexType mn, mx, sum;
    getMinMaxSum(mc.getContourCellCount(), mn, mx, sum);
    SLIC_INFO(axom::fmt::format("Contour mesh has {{min:{}, max:{}, sum:{}, avg:{}}} cells",
                                mn,
                                mx,
                                sum,
                                (double)sum / numRanks));
    SLIC_INFO_IF(params.isVerbose(),
                 axom::fmt::format("Contour mesh has locally {} cells, {} nodes.",
                                   mc.getContourCellCount(),
                                   mc.getContourNodeCount()));
    return sum;
  }

  void addMaskField(BlueprintStructuredMesh& bpMesh)
  {
    axom::StackArray<axom::IndexType, DIM> zeros;
    for(int d = 0; d < DIM; ++d)
    {
      zeros[d] = 0;
    }
    for(axom::IndexType domId = 0; domId < bpMesh.domainCount(); ++domId)
    {
      // MeshViewUtil writes offsets and strides, which the Bump backend accepts only on
      // strided topologies. Other domains get a flat mask.
      if(!bpMesh.isStridedStructured(domId))
      {
        addMaskFieldFlat(bpMesh.domain(domId));
        continue;
      }

      auto domainView = bpMesh.getDomainView<DIM>(domId);
      auto cellCount = domainView.getCellCount();
      auto slowestDirs = domainView.getConstCoordsViews()[0].mapping().slowestDirs();
      axom::StackArray<axom::IndexType, DIM> fastestDirs;
      for(int d = 0; d < DIM; ++d)
      {
        fastestDirs[d] = slowestDirs[DIM - 1 - d];
      }
      domainView.createField(s_maskFieldName,
                             "element",
                             conduit::DataType::c_int(cellCount),
                             zeros,
                             zeros,
                             fastestDirs);
      auto maskView = domainView.template getFieldView<int>(s_maskFieldName);
      int maskCount = params.maskCount;
      axom::for_all<axom::SEQ_EXEC>(0, cellCount, [=] AXOM_HOST_DEVICE(axom::IndexType cellId) {
        maskView.flatIndex(cellId) = (cellId % maskCount);
      });
    }
  }

  void addMaskFieldFlat(conduit::Node& dom)
  {
    const auto cellCount = conduit::blueprint::mesh::topology::length(
      dom.fetch_existing("topologies/" + params.topologyName));

    conduit::Node& mask = dom["fields/" + s_maskFieldName];
    mask["association"] = "element";
    mask["topology"] = params.topologyName;
    mask["values"].set(conduit::DataType::c_int(cellCount));
    int* maskValues = mask["values"].as_int_ptr();
    for(conduit::index_t cellId = 0; cellId < cellCount; ++cellId)
    {
      maskValues[cellId] = static_cast<int>(cellId % params.maskCount);
    }
  }
};

///
int allocatorIdToTest(axom::runtime_policy::Policy policy)
{
#if defined(AXOM_USE_UMPIRE)
  //---------------------------------------------------------------------------
  // Memory resource.  For testing, choose device memory if appropriate.
  //---------------------------------------------------------------------------
  int allocatorID = policy == RuntimePolicy::seq ? axom::detail::getDefaultHostAllocatorID() :
  #if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
    policy == RuntimePolicy::omp ? axom::detail::getDefaultHostAllocatorID()
    :
  #endif
  #if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
    policy == RuntimePolicy::cuda ? axom::detail::getAllocatorID<axom::MemorySpace::Device>()
    :
  #endif
  #if defined(AXOM_RUNTIME_POLICY_USE_HIP)
    policy == RuntimePolicy::hip ? axom::detail::getAllocatorID<axom::MemorySpace::Device>()
                                 :
  #endif
                                 axom::INVALID_ALLOCATOR_ID;
#else
  AXOM_UNUSED_VAR(policy);
  int allocatorID = axom::getDefaultAllocatorID();
#endif
  return allocatorID;
}

/// Utility function to initialize the logger
void initializeLogger()
{
  // Initialize Logger
  slic::initialize();
  slic::setLoggingMsgLevel(slic::message::Info);

  slic::LogStream* logStream;

#ifdef AXOM_USE_MPI
  std::string fmt = "[<RANK>][<LEVEL>]: <MESSAGE>\n";
  #ifdef AXOM_USE_LUMBERJACK
  const int RLIMIT = 8;
  logStream = new slic::LumberjackStream(&std::cout, MPI_COMM_WORLD, RLIMIT, fmt);
  #else
  logStream = new slic::SynchronizedStream(&std::cout, MPI_COMM_WORLD, fmt);
  #endif
#else
  std::string fmt = "[<LEVEL>]: <MESSAGE>\n";
  logStream = new slic::GenericOutputStream(&std::cout, fmt);
#endif  // AXOM_USE_MPI

  slic::addStreamToAllMsgLevels(logStream);

  conduit::utils::set_error_handler(
    [](auto& msg, auto& file, int line) { slic::logErrorMessage(msg, file, line); });
  conduit::utils::set_warning_handler(
    [](auto& msg, auto& file, int line) { slic::logWarningMessage(msg, file, line); });
  conduit::utils::set_info_handler([](auto& msg, auto& file, int line) {
    slic::logMessage(slic::message::Info, msg, file, line);
  });
}

/// Utility function to finalize the logger
void finalizeLogger()
{
  if(slic::isInitialized())
  {
    slic::flushStreams();
    slic::finalize();
  }
}

//! Run contour extraction for one dimension and execution space.
//! \note Collective: All MPI ranks must call this function.
template <int DIM, typename ExecSpace>
void runNdimInstance(BlueprintStructuredMesh& computationalMesh)
{
  ContourRunner<DIM, ExecSpace> contour;
  contour.addMaskField(computationalMesh);

  if(params.isVerbose())
  {
    computationalMesh.printMeshInfo();
  }

  contour.run(computationalMesh);
  SLIC_INFO(banner("Normal exit."));
}

//------------------------------------------------------------------------------
int main(int argc, char** argv)
{
  axom::utilities::raii::MPIWrapper mpi_raii_wrapper(argc, argv);
  myRank = mpi_raii_wrapper.my_rank();
  numRanks = mpi_raii_wrapper.num_ranks();

  initializeLogger();
  //slic::setAbortOnWarning(true);

  //---------------------------------------------------------------------------
  // Set up and parse command line arguments
  //---------------------------------------------------------------------------
  axom::CLI::App app {"Marching Cubes isocontour example"};

  try
  {
    params.parse(argc, argv, app);
  }
  catch(const axom::CLI::ParseError& e)
  {
    int retval = -1;
    if(myRank == 0)
    {
      retval = app.exit(e);
    }

#ifdef AXOM_USE_MPI
    MPI_Bcast(&retval, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif

    finalizeLogger();
    return retval;
  }

  axom::utilities::raii::AnnotationsWrapper annotation_raii_wrapper(params.annotationMode);
  axom::utilities::Timer questMarchingCubesExample(false);
  questMarchingCubesExample.start();
  AXOM_ANNOTATE_SCOPE("quest marching cubes example");

  s_allocatorId = allocatorIdToTest(params.policy);

  //---------------------------------------------------------------------------
  // Load computational mesh.
  //---------------------------------------------------------------------------
  AXOM_ANNOTATE_BEGIN("load mesh");
  BlueprintStructuredMesh computationalMesh(params.meshFile, params.topologyName);
  AXOM_ANNOTATE_END("load mesh");

  if(params.listFields)
  {
    printFieldSummary(computationalMesh);
    finalizeLogger();
    return 0;
  }

  if(!validateContourField(computationalMesh, params.fieldName))
  {
    finalizeLogger();
    return 1;
  }

  const int dimension = computationalMesh.dimension();

  SLIC_INFO_IF(params.isVerbose(),
               axom::fmt::format("Computational mesh has {} cells in {} domains locally",
                                 computationalMesh.cellCount(),
                                 computationalMesh.domainCount()));
  slic::flushStreams();

  // Output some global mesh size stats
  {
    int mn, mx, sum;
    getMinMaxSum(computationalMesh.cellCount(), mn, mx, sum);
    SLIC_INFO(axom::fmt::format("Computational mesh has {{min:{}, max:{}, sum:{}, avg:{}}} cells",
                                mn,
                                mx,
                                sum,
                                (double)sum / numRanks));
  }
  {
    axom::IndexType mn, mx, sum;
    getMinMaxSum(computationalMesh.domainCount(), mn, mx, sum);
    SLIC_INFO(axom::fmt::format("Computational mesh has {{min:{}, max:{}, sum:{}, avg:{}}} domains",
                                mn,
                                mx,
                                sum,
                                (double)sum / numRanks));
  }

  slic::flushStreams();

  //---------------------------------------------------------------------------
  // Run contour extraction in the selected execution space.
  //---------------------------------------------------------------------------
  if(params.policy == axom::runtime_policy::Policy::seq)
  {
    if(dimension == 2)
    {
      runNdimInstance<2, axom::SEQ_EXEC>(computationalMesh);
    }
    else if(dimension == 3)
    {
      runNdimInstance<3, axom::SEQ_EXEC>(computationalMesh);
    }
  }
#if defined(AXOM_USE_RAJA)
  #ifdef AXOM_USE_OPENMP
  else if(params.policy == axom::runtime_policy::Policy::omp)
  {
    if(dimension == 2)
    {
      runNdimInstance<2, axom::OMP_EXEC>(computationalMesh);
    }
    else if(dimension == 3)
    {
      runNdimInstance<3, axom::OMP_EXEC>(computationalMesh);
    }
  }
  #endif
  #if defined(AXOM_USE_CUDA) && defined(AXOM_USE_UMPIRE)
  else if(params.policy == axom::runtime_policy::Policy::cuda)
  {
    if(dimension == 2)
    {
      runNdimInstance<2, axom::CUDA_EXEC<256>>(computationalMesh);
    }
    else if(dimension == 3)
    {
      runNdimInstance<3, axom::CUDA_EXEC<256>>(computationalMesh);
    }
  }
  #endif
  #if defined(AXOM_USE_HIP) && defined(AXOM_USE_UMPIRE)
  else if(params.policy == axom::runtime_policy::Policy::hip)
  {
    if(dimension == 2)
    {
      runNdimInstance<2, axom::HIP_EXEC<256>>(computationalMesh);
    }
    else if(dimension == 3)
    {
      runNdimInstance<3, axom::HIP_EXEC<256>>(computationalMesh);
    }
  }
  #endif
#endif

  questMarchingCubesExample.stop();
  printTimingStats(questMarchingCubesExample, "questMarchingCubesExample");
  finalizeLogger();

  return 0;
}
