// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file shaping_driver.cpp
 * \brief Driver application for shaping material volume fractions onto a simulation mesh
 */

// Axom includes
#include "axom/config.hpp"
#include "axom/core.hpp"
#ifdef AXOM_USE_BUMP
  #include "axom/bump.hpp"
#endif
#include "axom/slic.hpp"
#include "axom/primal.hpp"
#include "axom/sidre.hpp"
#include "axom/klee.hpp"
#include "axom/quest.hpp"

#include "axom/fmt.hpp"
#include "axom/CLI11.hpp"

// NOTE: The shaping driver requires Axom to be configured with conduit or mfem.
#if !defined(AXOM_USE_MFEM) && !(defined(AXOM_USE_CONDUIT) && defined(AXOM_USE_BUMP))
  #error Shaping functionality requires Axom to be configured with MFEM or Conduit+Bump
#endif

#ifdef CONDUIT_RELAY_IO_HDF5_ENABLED
  #ifdef CONDUIT_RELAY_MPI_ENABLED
    #include "conduit_relay_mpi_io_blueprint.hpp"
  #else
    #include "conduit_relay_io_blueprint.hpp"
  #endif
#endif

#if defined(AXOM_USE_MFEM)
  #include "mfem.hpp"
#endif

#ifdef AXOM_USE_MPI
  #include "mpi.h"
#endif

// C/C++ includes
#include <algorithm>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace klee = axom::klee;
namespace primal = axom::primal;
namespace quest = axom::quest;
namespace slic = axom::slic;
namespace sidre = axom::sidre;

using VolFracSampling = quest::shaping::VolFracSampling;
using SamplingMethod = quest::SamplingShaper::SamplingMethod;

namespace
{
using Point2D = primal::Point<double, 2>;
using Point3D = primal::Point<double, 3>;

enum class InlineMeshKind : int
{
  None,
  MFEM,
  Blueprint
};

enum class BlueprintTopologyType : int
{
  Structured,
  Unstructured
};

enum class BlueprintMeshBacking : int
{
  Sidre,
  Conduit
};

struct AxisymmetricProjector32
{
  AXOM_HOST_DEVICE Point2D operator()(Point3D pt) const
  {
    const double& x = pt[0];
    const double& y = pt[1];
    const double& z = pt[2];
    return Point2D {z, sqrt(x * x + y * y)};
  }
};

struct Projector23
{
  AXOM_HOST_DEVICE Point3D operator()(Point2D pt) const { return Point3D {pt[0], pt[1], 0.}; }
};
}  // namespace

//------------------------------------------------------------------------------
#if defined(AXOM_USE_CONDUIT) && defined(AXOM_USE_BUMP)
void printSummaryBlueprint(axom::quest::SamplingShaper*);
#endif
#if defined(AXOM_USE_MFEM)
void printSummaryMFEM(axom::quest::Shaper*);
#endif

//------------------------------------------------------------------------------

/// Struct to help choose our shaping method: sampling or intersection for now
enum class ShapingMethod : int
{
  Sampling,
  Intersection
};

using RuntimePolicy = axom::runtime_policy::Policy;

/// Struct to parse and store the input parameters
struct Input
{
public:
  std::string meshFile;

  // Inline mesh parameters
  std::vector<double> boxMins;
  std::vector<double> boxMaxs;
  std::vector<int> boxResolution;
  int boxDim {-1};
  InlineMeshKind inlineMeshKind {InlineMeshKind::None};
  BlueprintTopologyType blueprintTopologyType {BlueprintTopologyType::Structured};
  BlueprintMeshBacking blueprintMeshBacking {BlueprintMeshBacking::Sidre};

  std::string shapeFile;
  std::string luaInitializationFile;
  klee::ShapeSet shapeSet;

  ShapingMethod shapingMethod {ShapingMethod::Sampling};
  SamplingMethod samplingMethod {SamplingMethod::InOut};
  RuntimePolicy policy {RuntimePolicy::seq};
  std::vector<int> samplingResolution {5, 5, 5};
  // We set quadratureType to Invalid to select the default method.
  axom::numerics::QuadratureType quadratureType {axom::numerics::QuadratureType::Invalid};
  int outputOrder {2};
  int samplesPerKnotSpan {25};
  int refinementLevel {7};
  double weldThresh {1e-9};
  double percentError {-1.};
  std::string annotationMode {"none"};

  std::string backgroundMaterial;

  VolFracSampling vfSampling {VolFracSampling::SAMPLE_AT_QPTS};

private:
  bool m_verboseOutput {false};
  bool m_dumpOctreeVtk {false};

public:
  bool isVerbose() const { return m_verboseOutput; }
  bool usesInlineMFEMMesh() const { return inlineMeshKind == InlineMeshKind::MFEM; }
  bool usesInlineBlueprintMesh() const { return inlineMeshKind == InlineMeshKind::Blueprint; }

  bool dumpOctreeVtk() const { return m_dumpOctreeVtk; }

  /// Generate an mfem Cartesian mesh, scaled to the bounding box range
#if defined(AXOM_USE_MFEM)
  mfem::Mesh* createBoxMesh()
  {
    mfem::Mesh* mesh = nullptr;

    switch(boxDim)
    {
    case 2:
    {
      using BBox2D = primal::BoundingBox<double, 2>;
      using Pt2D = primal::Point<double, 2>;
      auto res = axom::NumericArray<int, 2>(boxResolution.data());
      auto bbox = BBox2D(Pt2D(boxMins.data()), Pt2D(boxMaxs.data()));

      SLIC_INFO_ROOT(
        axom::fmt::format("Creating inline box mesh of resolution {} and bounding box {}", res, bbox));

      mesh = quest::util::make_cartesian_mfem_mesh_2D(bbox, res, outputOrder);
    }
    break;
    case 3:
    {
      using BBox3D = primal::BoundingBox<double, 3>;
      using Pt3D = primal::Point<double, 3>;
      auto res = axom::NumericArray<int, 3>(boxResolution.data());
      auto bbox = BBox3D(Pt3D(boxMins.data()), Pt3D(boxMaxs.data()));

      SLIC_INFO_ROOT(
        axom::fmt::format("Creating inline box mesh of resolution {} and bounding box {}", res, bbox));

      mesh = quest::util::make_cartesian_mfem_mesh_3D(bbox, res, outputOrder);
    }
    break;
    default:
      SLIC_ERROR_ROOT("Only 2D and 3D meshes are currently supported.");
      break;
    }

    // Handle conversion to parallel mfem mesh
  #if defined(AXOM_USE_MPI) && defined(MFEM_USE_MPI)
    {
      int* partitioning = nullptr;
      int part_method = 0;
      mfem::Mesh* pmesh = new mfem::ParMesh(MPI_COMM_WORLD, *mesh, partitioning, part_method);
      delete[] partitioning;
      delete mesh;
      mesh = pmesh;
    }
  #endif

    return mesh;
  }
#endif

#if defined(AXOM_USE_CONDUIT)
  /// Generate a Blueprint Cartesian mesh, scaled to the bounding box range
  std::unique_ptr<sidre::DataStore> createBlueprintBoxMesh()
  {
    auto ds = std::make_unique<sidre::DataStore>();
    auto* meshGrp = ds->getRoot()->createGroup("mesh");
    meshGrp->setDefaultArrayAllocator(axom::policyToDefaultAllocatorID(policy));

    switch(boxDim)
    {
    case 2:
    {
      using BBox2D = primal::BoundingBox<double, 2>;
      using Pt2D = primal::Point<double, 2>;
      auto res = axom::NumericArray<int, 2>(boxResolution.data());
      auto bbox = BBox2D(Pt2D(boxMins.data()), Pt2D(boxMaxs.data()));

      SLIC_INFO_ROOT(
        axom::fmt::format("Creating inline Blueprint box mesh of resolution {} and "
                          "bounding box {}",
                          res,
                          bbox));

      if(blueprintTopologyType == BlueprintTopologyType::Structured)
      {
        quest::util::make_structured_blueprint_box_mesh_2d(meshGrp, bbox, res, "mesh", "coords", policy);
      }
      else
      {
        quest::util::make_unstructured_blueprint_box_mesh_2d(meshGrp, bbox, res, "mesh", "coords", policy);
      }
    }
    break;
    case 3:
    {
      using BBox3D = primal::BoundingBox<double, 3>;
      using Pt3D = primal::Point<double, 3>;
      auto res = axom::NumericArray<int, 3>(boxResolution.data());
      auto bbox = BBox3D(Pt3D(boxMins.data()), Pt3D(boxMaxs.data()));

      SLIC_INFO_ROOT(
        axom::fmt::format("Creating inline Blueprint box mesh of resolution {} and "
                          "bounding box {}",
                          res,
                          bbox));

      if(blueprintTopologyType == BlueprintTopologyType::Structured)
      {
        quest::util::make_structured_blueprint_box_mesh_3d(meshGrp, bbox, res, "mesh", "coords", policy);
      }
      else
      {
        quest::util::make_unstructured_blueprint_box_mesh_3d(meshGrp, bbox, res, "mesh", "coords", policy);
      }
    }
    break;
    default:
      SLIC_ERROR_ROOT("Only 2D and 3D meshes are currently supported.");
      break;
    }

    return ds;
  }
#endif

  int numberOfBoxMeshElements() const
  {
    switch(boxDim)
    {
    case 3:
      return boxResolution[0] * boxResolution[1] * boxResolution[2];
      break;
    case 2:
      return boxResolution[0] * boxResolution[1];
      break;
    }
    return 0;
  }

#if defined(AXOM_USE_MFEM)
  std::unique_ptr<sidre::MFEMSidreDataCollection> loadComputationalMesh()
  {
    constexpr bool dc_owns_data = true;
    mfem::Mesh* mesh = usesInlineMFEMMesh() ? createBoxMesh() : nullptr;
    std::string name = usesInlineMFEMMesh() ? "mesh" : getDCMeshName();

    auto dc = std::unique_ptr<sidre::MFEMSidreDataCollection>(
      new sidre::MFEMSidreDataCollection(name, mesh, dc_owns_data));
  #if defined(AXOM_USE_MPI) && defined(MFEM_USE_MPI)
    dc->SetComm(MPI_COMM_WORLD);
  #endif

    if(!meshFile.empty())
    {
      dc->Load(meshFile, "sidre_hdf5");
    }

    return dc;
  }
#endif

  std::string getDCMeshName() const
  {
    using axom::utilities::string::removeSuffix;

    // Remove the parent directories and file suffix
    std::string name = axom::Path(meshFile).baseName();
    name = removeSuffix(name, ".root");

    return name;
  }

  void parse(int argc, char** argv, axom::CLI::App& app)
  {
    app.add_option("-i,--shape-file", shapeFile)
      ->description("Path to Klee input file (YAML or Lua)")
      ->check(axom::CLI::ExistingFile)
      ->required();

    app.add_option("--lua-init-file", luaInitializationFile)
      ->description("Path to a Lua file that returns a table of globals for the Lua deck")
      ->check(axom::CLI::ExistingFile);

    app.add_flag("-v,--verbose,!--no-verbose", m_verboseOutput)
      ->description("Enable/disable verbose output")
      ->capture_default_str();

    app.add_option("-n,--segments-per-knot-span", samplesPerKnotSpan)
      ->description("(2D only) Number of linear segments to generate per NURBS knot span")
      ->capture_default_str()
      ->check(axom::CLI::PositiveNumber);

    app.add_option("-t,--weld-threshold", weldThresh)
      ->description("Threshold for welding")
      ->check(axom::CLI::NonNegativeNumber)
      ->capture_default_str();

    app.add_option("-e,--percent-error", percentError)
      ->description(
        "Percent error used for calculating curve refinement and revolved volume.\n"
        "If this value is provided then dynamic curve refinement will be used\n"
        "instead of segment-based curve refinement.")
      ->check(axom::CLI::PositiveNumber)
      ->capture_default_str();

    std::map<std::string, ShapingMethod> methodMap {{"sampling", ShapingMethod::Sampling},
                                                    {"intersection", ShapingMethod::Intersection}};
    app.add_option("--method", shapingMethod)
      ->description("Determines the shaping method -- either sampling or intersection")
      ->capture_default_str()
      ->transform(axom::CLI::CheckedTransformer(methodMap, axom::CLI::ignore_case));

    std::map<std::string, SamplingMethod> sMethodMap {
      {"inout", SamplingMethod::InOut},
      {"windingnumber", SamplingMethod::WindingNumber}};
    app.add_option("--sampling", samplingMethod)
      ->description(
        "Determines the sampling method for the sampling shaper -- either inout or windingnumber")
      ->capture_default_str()
      ->transform(axom::CLI::CheckedTransformer(sMethodMap, axom::CLI::ignore_case));

#ifdef AXOM_USE_CALIPER
    app.add_option("--caliper", annotationMode)
      ->description(
        "caliper annotation mode. Valid options include 'none' and 'report'. "
        "Use 'help' to see full list.")
      ->capture_default_str()
      ->check(axom::utilities::ValidCaliperMode);
#endif

    // use either an input mesh file or a simple inline Cartesian mesh
    {
      auto* mesh_file =
        app.add_option("-m,--mesh-file", meshFile)
          ->description(
            "Path to computational mesh. \n"
            "Alternatively, use the `inline_mesh` or `inline_mesh_blueprint` subcommands.")
          ->check(axom::CLI::ExistingFile);

      auto* inline_mesh_subcommand = app.add_subcommand("inline_mesh")
                                       ->description("Options for setting up a simple inline mesh")
                                       ->fallthrough();
      inline_mesh_subcommand->callback([this]() { inlineMeshKind = InlineMeshKind::MFEM; });

      inline_mesh_subcommand->add_option("--min", boxMins)
        ->description("Min bounds for box mesh (x,y[,z])")
        ->expected(2, 3)
        ->required();
      inline_mesh_subcommand->add_option("--max", boxMaxs)
        ->description("Max bounds for box mesh (x,y[,z])")
        ->expected(2, 3)
        ->required();

      inline_mesh_subcommand->add_option("--res,--resolution", boxResolution)
        ->description("Resolution of the box mesh (i,j[,k])")
        ->expected(2, 3)
        ->required();

      auto* inline_mesh_dim = inline_mesh_subcommand->add_option("-d,--dimension", boxDim)
                                ->description("Dimension of the box mesh")
                                ->check(axom::CLI::PositiveNumber)
                                ->required();

#if defined(AXOM_USE_CONDUIT)
      std::map<std::string, BlueprintTopologyType> blueprintTopoMap {
        {"structured", BlueprintTopologyType::Structured},
        {"unstructured", BlueprintTopologyType::Unstructured}};
      std::map<std::string, BlueprintMeshBacking> blueprintBackingMap {
        {"sidre", BlueprintMeshBacking::Sidre},
        {"conduit", BlueprintMeshBacking::Conduit}};

      auto* inline_mesh_blueprint_subcommand =
        app.add_subcommand("inline_mesh_blueprint")
          ->description("Options for setting up a simple inline Blueprint mesh")
          ->fallthrough();
      inline_mesh_blueprint_subcommand->callback(
        [this]() { inlineMeshKind = InlineMeshKind::Blueprint; });

      inline_mesh_blueprint_subcommand->add_option("--min", boxMins)
        ->description("Min bounds for box mesh (x,y[,z])")
        ->expected(2, 3)
        ->required();
      inline_mesh_blueprint_subcommand->add_option("--max", boxMaxs)
        ->description("Max bounds for box mesh (x,y[,z])")
        ->expected(2, 3)
        ->required();
      inline_mesh_blueprint_subcommand->add_option("--res,--resolution", boxResolution)
        ->description("Resolution of the box mesh (i,j[,k])")
        ->expected(2, 3)
        ->required();
      auto* inline_mesh_blueprint_dim =
        inline_mesh_blueprint_subcommand->add_option("-d,--dimension", boxDim)
          ->description("Dimension of the box mesh")
          ->check(axom::CLI::PositiveNumber)
          ->required();
      inline_mesh_blueprint_subcommand->add_option("--topology", blueprintTopologyType)
        ->description("Blueprint topology type for the inline mesh")
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(blueprintTopoMap, axom::CLI::ignore_case));
      inline_mesh_blueprint_subcommand->add_option("--backing", blueprintMeshBacking)
        ->description("Inline Blueprint mesh backing used to construct the shaper")
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(blueprintBackingMap, axom::CLI::ignore_case));
#endif

      // we want either the mesh_file or an inline mesh
      mesh_file->excludes(inline_mesh_dim);
      inline_mesh_dim->excludes(mesh_file);
#if defined(AXOM_USE_CONDUIT)
      mesh_file->excludes(inline_mesh_blueprint_dim);
      inline_mesh_blueprint_dim->excludes(mesh_file);
      inline_mesh_blueprint_subcommand->excludes(mesh_file);
      inline_mesh_blueprint_subcommand->excludes(inline_mesh_subcommand);
#endif
    }

    app.add_option("--background-material", backgroundMaterial)
      ->description("Sets the name of the background material");

    // parameters that only apply to the sampling method
    {
      auto* sampling_options =
        app.add_option_group("sampling", "Options related to sampling-based queries");

      sampling_options->add_option("-o,--order", outputOrder)
        ->description("Order of the output grid function")
        ->capture_default_str()
        ->check(axom::CLI::NonNegativeNumber);

      sampling_options->add_option("--sampling-resolution", samplingResolution)
        ->description(
          "Sampling resolution per element for the inout field (x,y,[z]). \n"
          "Determines number of samples per element in determining volume fraction field")
        ->expected(1, 3)
        ->check(axom::CLI::PositiveNumber);

      std::map<std::string, VolFracSampling> vfsamplingMap {
        {"qpts", VolFracSampling::SAMPLE_AT_QPTS},
        {"dofs", VolFracSampling::SAMPLE_AT_DOFS}};
      sampling_options->add_option("-s,--sampling-type", vfSampling)
        ->description(
          "Sampling strategy. \n"
          "Sampling either at quadrature points or collocated with degrees of freedom")
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(vfsamplingMap, axom::CLI::ignore_case));

      const auto& quadTypeMap = axom::numerics::stringToQuadratureType();
      sampling_options->add_option("-q,--quadrature-type", quadratureType)
        ->description(
          "Quadrature type. \n"
          "Selects the type of quadrature that determines point placement within elements.")
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(quadTypeMap, axom::CLI::ignore_case));

      sampling_options->add_flag("--dump-octree-vtk", m_dumpOctreeVtk)
        ->description("Writes InOutOctree visualization VTK files when using inout sampling")
        ->capture_default_str();
    }

    // parameters that only apply to the intersection method
    {
      auto* intersection_options =
        app.add_option_group("intersection", "Options related to intersection-based queries");

      intersection_options->add_option("-r, --refinements", refinementLevel)
        ->description("(3D only) Number of refinements to perform for revolved contour")
        ->capture_default_str()
        ->check(axom::CLI::NonNegativeNumber);

      std::stringstream pol_sstr;
      pol_sstr << "Set runtime policy for intersection-based sampling method.";
      pol_sstr << "\nSet to 'seq' or 0 to use the sequential policy.";
#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_OPENMP)
      pol_sstr << "\nSet to 'omp' or 1 to use the RAJA OpenMP policy.";
#endif
#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_UMPIRE) && defined(AXOM_USE_CUDA)
      pol_sstr << "\nSet to 'cuda' or 2 to use the RAJA CUDA policy.";
#endif
#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_UMPIRE) && defined(AXOM_USE_HIP)
      pol_sstr << "\nSet to 'hip' or 3 to use the RAJA HIP policy.";
#endif

      intersection_options->add_option("-p, --policy", policy, pol_sstr.str())
        ->capture_default_str()
        ->transform(axom::CLI::CheckedTransformer(axom::runtime_policy::s_nameToPolicy));
    }
    app.get_formatter()->column_width(50);

    // could throw an exception
    app.parse(argc, argv);

    slic::setLoggingMsgLevel(m_verboseOutput ? slic::message::Debug : slic::message::Info);
  }

  /**
   * Load the optional Lua initialization file selected on the command line.
   *
   * \return Lua input options containing the initialization source and label
   * \throws klee::KleeError if the initialization file cannot be read
   */
  klee::LuaInputOptions loadLuaInputOptions() const
  {
    klee::LuaInputOptions options;
    if(luaInitializationFile.empty())
    {
      return options;
    }

    std::ifstream stream {luaInitializationFile};
    if(!stream)
    {
      throw klee::KleeError(
        {axom::Path {luaInitializationFile}, "Could not read Lua initialization file"});
    }

    options.initialization =
      klee::LuaInitializationChunk {std::string {std::istreambuf_iterator<char> {stream}, {}},
                                    luaInitializationFile};
    return options;
  }
};

/**
 * \brief Print some info about the mesh
 *
 * \note In MPI-based configurations, this is a collective call, but only prints on rank 0
 */
#if defined(AXOM_USE_MFEM)
void printMeshInfo(mfem::Mesh* mesh, const std::string& prefixMessage = "")
{
  namespace primal = axom::primal;

  int myRank = 0;
  #ifdef AXOM_USE_MPI
  MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
  #endif

  int numElements = mesh->GetNE();

  mfem::Vector mins, maxs;
  #ifdef MFEM_USE_MPI
  auto* pmesh = dynamic_cast<mfem::ParMesh*>(mesh);
  if(pmesh != nullptr)
  {
    pmesh->GetBoundingBox(mins, maxs);
    numElements = pmesh->ReduceInt(numElements);
    myRank = pmesh->GetMyRank();
  }
  else
  #endif
  {
    mesh->GetBoundingBox(mins, maxs);
  }

  if(myRank == 0)
  {
    switch(mesh->Dimension())
    {
    case 2:
      SLIC_INFO(axom::fmt::format(
        axom::utilities::locale(),
        "{} mesh has {:L} elements and (approximate) bounding box {}",
        prefixMessage,
        numElements,
        primal::BoundingBox<double, 2>(primal::Point<double, 2>(mins.GetData()),
                                       primal::Point<double, 2>(maxs.GetData()))));
      break;
    case 3:
      SLIC_INFO(axom::fmt::format(
        axom::utilities::locale(),
        "{} mesh has {:L} elements and (approximate) bounding box {}",
        prefixMessage,
        numElements,
        primal::BoundingBox<double, 3>(primal::Point<double, 3>(mins.GetData()),
                                       primal::Point<double, 3>(maxs.GetData()))));
      break;
    }
  }

  slic::flushStreams();
}
#endif

/// \brief Utility function to initialize the logger
void initializeLogger()
{
  // Initialize Logger
  slic::initialize();
  slic::setLoggingMsgLevel(slic::message::Info);

  slic::LogStream* logStream {nullptr};

#ifdef AXOM_USE_MPI
  int num_ranks = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &num_ranks);

  int my_rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
  slic::setIsRoot(my_rank == 0);

  if(num_ranks > 1)
  {
    std::string fmt = "[<RANK>][<LEVEL>]: <MESSAGE>\n";
  #ifdef AXOM_USE_LUMBERJACK
    const int RLIMIT = 8;
    logStream = new slic::LumberjackStream(&std::cout, MPI_COMM_WORLD, RLIMIT, fmt);
  #else
    logStream = new slic::SynchronizedStream(&std::cout, MPI_COMM_WORLD, fmt);
  #endif
  }
  else
#endif  // AXOM_USE_MPI
  {
    std::string fmt = "[<LEVEL>]: <MESSAGE>\n";
    logStream = new slic::GenericOutputStream(&std::cout, fmt);
  }

  slic::addStreamToAllMsgLevels(logStream);
}

/// \brief Utility function to finalize the logger
void finalizeLogger()
{
  if(slic::isInitialized())
  {
    slic::flushStreams();
    slic::finalize();
  }
}

//------------------------------------------------------------------------------
//------------------------------------------------------------------------------
int main(int argc, char** argv)
{
  axom::utilities::raii::MPIWrapper mpi_raii_wrapper(argc, argv);
  const int my_rank = mpi_raii_wrapper.my_rank();

  initializeLogger();

  //---------------------------------------------------------------------------
  // Set up and parse command line arguments
  //---------------------------------------------------------------------------
  Input params;
  axom::CLI::App app {"Driver for Klee shaping query"};

  try
  {
    params.parse(argc, argv, app);
  }
  catch(const axom::CLI::ParseError& e)
  {
    int retval = -1;
    if(my_rank == 0)
    {
      retval = app.exit(e);
    }
    finalizeLogger();

#ifdef AXOM_USE_MPI
    MPI_Bcast(&retval, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif
    exit(retval);
  }

  axom::utilities::raii::AnnotationsWrapper annotations_raii_wrapper(params.annotationMode);

  AXOM_ANNOTATE_BEGIN("quest shaping example");
  AXOM_ANNOTATE_BEGIN("init");

  //---------------------------------------------------------------------------
  // Load the Klee input file and extract some information
  //---------------------------------------------------------------------------
  try
  {
    AXOM_ANNOTATE_SCOPE("read Klee shape set");
    params.shapeSet = klee::readShapeSet(params.shapeFile, params.loadLuaInputOptions());

    slic::flushStreams();
  }
  catch(klee::KleeError& error)
  {
    std::vector<std::string> errs;
    for(auto verificationError : error.getErrors())
    {
      errs.push_back(axom::fmt::format(" - '{}': {}",
                                       static_cast<std::string>(verificationError.path),
                                       verificationError.message));
    }

    SLIC_WARNING(
      axom::fmt::format("Error during parsing Klee input. Found the following errors:\n{}",
                        axom::fmt::join(errs, "\n")));

    finalizeLogger();
    exit(1);
  }

  AXOM_ANNOTATE_BEGIN("load mesh");
  //---------------------------------------------------------------------------
  // Load the computational mesh
  //---------------------------------------------------------------------------
#if defined(AXOM_USE_CONDUIT)
  std::unique_ptr<sidre::DataStore> originalBlueprintMeshDS;
  sidre::Group* originalBlueprintMeshGroup = nullptr;
  conduit::Node originalBlueprintMeshNode;
#endif
#if defined(AXOM_USE_MFEM)
  std::unique_ptr<sidre::MFEMSidreDataCollection> originalMeshDC;
#endif

  //---------------------------------------------------------------------------
  // Set up DataCollection for shaping
  //---------------------------------------------------------------------------
#if defined(AXOM_USE_MFEM)
  mfem::Mesh* shapingMesh = nullptr;
  constexpr bool dc_owns_data = true;
  sidre::MFEMSidreDataCollection shapingDC("shaping", shapingMesh, dc_owns_data);
#endif
  if(params.usesInlineBlueprintMesh())
  {
#if defined(AXOM_USE_CONDUIT)
    originalBlueprintMeshDS = params.createBlueprintBoxMesh();
    originalBlueprintMeshGroup = originalBlueprintMeshDS->getRoot()->getGroup("mesh");
    SLIC_ASSERT(originalBlueprintMeshGroup != nullptr);
    if(params.blueprintMeshBacking == BlueprintMeshBacking::Conduit)
    {
      originalBlueprintMeshGroup->createNativeLayout(originalBlueprintMeshNode);
    }
#else
    SLIC_ERROR_ROOT("inline_mesh_blueprint requires Axom to be configured with Conduit.");
#endif
  }
  else
  {
#if defined(AXOM_USE_MFEM)
    originalMeshDC = params.loadComputationalMesh();
    shapingDC.SetMeshNodesName("positions");

  #if defined(AXOM_USE_MPI) && defined(MFEM_USE_MPI)
    auto* pmesh = dynamic_cast<mfem::ParMesh*>(originalMeshDC->GetMesh());
    shapingMesh =
      (pmesh != nullptr) ? new mfem::ParMesh(*pmesh) : new mfem::Mesh(*originalMeshDC->GetMesh());
  #else
    shapingMesh = new mfem::Mesh(*originalMeshDC->GetMesh());
  #endif
    shapingDC.SetMesh(shapingMesh);
    printMeshInfo(shapingMesh, "After loading");
#else
    SLIC_ERROR_ROOT(
      "MFEM-backed meshes in shaping_driver require Axom to be configured with MFEM.");
#endif
  }
  AXOM_ANNOTATE_END("load mesh");

  //---------------------------------------------------------------------------
  // Initialize the shaping query object
  //---------------------------------------------------------------------------
  AXOM_ANNOTATE_BEGIN("setup shaping problem");
  quest::Shaper* shaper = nullptr;
  switch(params.shapingMethod)
  {
  case ShapingMethod::Sampling:
    if(params.usesInlineBlueprintMesh())
    {
      // NOTE: The SamplingShaper requires Conduit + Bump for Blueprint support.
#if defined(AXOM_USE_CONDUIT) && defined(AXOM_USE_BUMP)
      if(params.blueprintMeshBacking == BlueprintMeshBacking::Conduit)
      {
        shaper = new quest::SamplingShaper(params.policy,
                                           axom::policyToDefaultAllocatorID(params.policy),
                                           params.shapeSet,
                                           originalBlueprintMeshNode,
                                           "mesh");
      }
      else
      {
        shaper = new quest::SamplingShaper(params.policy,
                                           axom::policyToDefaultAllocatorID(params.policy),
                                           params.shapeSet,
                                           originalBlueprintMeshGroup,
                                           "mesh");
      }
#else
      SLIC_ERROR_ROOT(
        "Using inline_mesh_blueprint with SamplingShaper requires Axom to be configured with "
        "Conduit+Bump.");
#endif
    }
    else
    {
#if defined(AXOM_USE_MFEM)
      shaper = new quest::SamplingShaper(params.policy,
                                         axom::policyToDefaultAllocatorID(params.policy),
                                         params.shapeSet,
                                         &shapingDC);
#endif
    }
    break;
  case ShapingMethod::Intersection:
    if(params.usesInlineBlueprintMesh())
    {
      // NOTE: The IntersectionShaper requires Conduit for Blueprint support.
#if defined(AXOM_USE_CONDUIT)
      if(params.blueprintMeshBacking == BlueprintMeshBacking::Conduit)
      {
        shaper = new quest::IntersectionShaper(params.policy,
                                               axom::policyToDefaultAllocatorID(params.policy),
                                               params.shapeSet,
                                               originalBlueprintMeshNode,
                                               "mesh");
      }
      else
      {
        shaper = new quest::IntersectionShaper(params.policy,
                                               axom::policyToDefaultAllocatorID(params.policy),
                                               params.shapeSet,
                                               originalBlueprintMeshGroup,
                                               "mesh");
      }
#else
      SLIC_ERROR_ROOT(
        "Using inline_mesh_blueprint with IntersectionShaper requires Axom to be configured with "
        "Conduit.");
#endif
    }
    else
    {
#if defined(AXOM_USE_MFEM)
      shaper = new quest::IntersectionShaper(params.policy,
                                             axom::policyToDefaultAllocatorID(params.policy),
                                             params.shapeSet,
                                             &shapingDC);
#endif
    }
    break;
  }
  SLIC_ASSERT_MSG(shaper != nullptr, "Invalid shaping method selected!");

  // Set generic parameters for the base Shaper instance
  shaper->setSamplesPerKnotSpan(params.samplesPerKnotSpan);
  shaper->setVertexWeldThreshold(params.weldThresh);
  shaper->setVerbosity(params.isVerbose());
  if(params.percentError > 0.)
  {
    shaper->setPercentError(params.percentError);
    shaper->setRefinementType(quest::DiscreteShape::RefinementDynamic);
  }

  // Associate any fields that begin with "vol_frac" with "material" so when
  // the data collection is written, a matset will be created.
#if defined(AXOM_USE_MFEM)
  if(shaper->getDC() != nullptr)
  {
    shaper->getDC()->AssociateMaterialSet("vol_frac", "material");
  }
#endif

  // Set specific parameters for a SamplingShaper, if appropriate
  if(auto* samplingShaper = dynamic_cast<quest::SamplingShaper*>(shaper))
  {
    int res[3] = {5, 5, 5};
    if(params.samplingResolution.size() == 1)
    {
      res[0] = res[1] = res[2] = params.samplingResolution[0];
    }
    else
    {
      for(size_t i = 0; i < std::min(size_t {3}, params.samplingResolution.size()); i++)
      {
        res[i] = params.samplingResolution[i];
      }
    }
    int meshDim = -1;
#if defined(AXOM_USE_MFEM)
    if(shaper->getDC() != nullptr)
    {
      meshDim = shaper->getDC()->GetMesh()->Dimension();
    }
#endif
    if(meshDim < 0 && params.usesInlineBlueprintMesh())
    {
      meshDim = params.boxDim;
    }
    SLIC_ERROR_IF(meshDim < 0, "Unable to determine mesh dimension for sampling setup.");
    axom::ArrayView<int> sampleRes(res, meshDim);

    samplingShaper->setSamplingType(params.vfSampling);
    samplingShaper->setSamplingResolution(sampleRes);
    samplingShaper->setQuadratureType(params.quadratureType);
    samplingShaper->setVolumeFractionOrder(params.outputOrder);
    samplingShaper->setSamplingMethod(params.samplingMethod);
    samplingShaper->setInOutOctreeVtkOutputEnabled(params.dumpOctreeVtk());
    samplingShaper->setInOutOctreeVtkOutputDirectory("vis");

    // register point projectors
    meshDim = -1;
#if defined(AXOM_USE_MFEM)
    if(shaper->getDC() != nullptr)
    {
      meshDim = shaper->getDC()->GetMesh()->Dimension();
    }
    else
#endif
      if(params.usesInlineBlueprintMesh())
    {
      meshDim = params.boxDim;
    }

    if(meshDim == 3)
    {
      samplingShaper->setPointProjector32(AxisymmetricProjector32 {});
    }
    else if(meshDim == 2)
    {
      samplingShaper->setPointProjector23(Projector23 {});
    }
  }

  // Set specific parameters here for IntersectionShaper
  if(auto* intersectionShaper = dynamic_cast<quest::IntersectionShaper*>(shaper))
  {
    intersectionShaper->setLevel(params.refinementLevel);

    if(!params.backgroundMaterial.empty())
    {
      intersectionShaper->setFreeMaterialName(params.backgroundMaterial);
    }
  }

  //---------------------------------------------------------------------------
  // Project initial volume fractions, if applicable
  //---------------------------------------------------------------------------
  if(auto* samplingShaper = dynamic_cast<quest::SamplingShaper*>(shaper))
  {
    AXOM_ANNOTATE_SCOPE("import initial volume fractions");
    if(params.usesInlineBlueprintMesh())
    {
#if defined(AXOM_USE_CONDUIT) && defined(AXOM_USE_BUMP)

      // Generate a background material (w/ volume fractions set to 1) if user provided a name
      if(!params.backgroundMaterial.empty())
      {
        auto material = params.backgroundMaterial;
        auto name = quest::shaping::volumeFractionFieldName(material);

        const auto num_elements = params.numberOfBoxMeshElements();
        auto values = shaper->getBlueprintState()->createField(name, "mesh", num_elements);
        for(axom::IndexType i = 0; i < num_elements; i++)
        {
          values[i] = 1.;
        }
        conduit::Node& n_field = shaper->getBlueprintState()->getField(name);
        std::map<std::string, conduit::Node*> initial_grid_functions;
        initial_grid_functions[material] = &n_field;

        // Project provided volume fraction grid functions as quadrature point data
        samplingShaper->importInitialVolumeFractions(initial_grid_functions);
      }
#endif
    }
    else
    {
#if defined(AXOM_USE_MFEM)
      std::map<std::string, mfem::GridFunction*> initial_grid_functions;

      // Generate a background material (w/ volume fractions set to 1) if user provided a name
      if(!params.backgroundMaterial.empty())
      {
        auto material = params.backgroundMaterial;
        auto name = quest::shaping::volumeFractionFieldName(material);

        const int order = params.outputOrder;
        const int dim = shapingMesh->Dimension();
        const auto basis = mfem::BasisType::Positive;

        auto* coll = new mfem::L2_FECollection(order, dim, basis);
        auto* fes = new mfem::FiniteElementSpace(shapingDC.GetMesh(), coll);
        const int sz = fes->GetVSize();

        auto* view = shapingDC.AllocNamedBuffer(name, sz);
        auto* volFrac = new mfem::GridFunction(fes, view->getArray());
        volFrac->MakeOwner(coll);

        (*volFrac) = 1.;

        shapingDC.RegisterField(name, volFrac);

        initial_grid_functions[material] = shapingDC.GetField(name);
      }

      // Project provided volume fraction grid functions as quadrature point data
      samplingShaper->importInitialVolumeFractions(initial_grid_functions);
#endif
    }
  }
  AXOM_ANNOTATE_END("setup shaping problem");
  AXOM_ANNOTATE_END("init");

  //---------------------------------------------------------------------------
  // Process each of the shapes
  //---------------------------------------------------------------------------
  SLIC_INFO(axom::fmt::format("{:=^80}", "Sampling InOut fields for shapes"));
  AXOM_ANNOTATE_BEGIN("shaping");
  for(const auto& shape : params.shapeSet.getShapes())
  {
    const std::string shapeFormat = shape.getGeometry().getFormat();
    SLIC_INFO(
      axom::fmt::format("{:-^80}",
                        axom::fmt::format("Processing shape '{}' of material '{}' (format '{}')",
                                          shape.getName(),
                                          shape.getMaterial(),
                                          shapeFormat)));

    const klee::Dimensions shapeDim = shape.getGeometry().getInputDimensions();

    // Apply error checking
#ifndef AXOM_USE_C2C
    SLIC_ERROR_IF(shapeDim == klee::Dimensions::Two && shapeFormat == "c2c",
                  "Shaping with contour files requires an Axom configured with "
                  "the C2C library");
#endif

    // Load the shape from file. This also applies any transformations.
    shaper->loadShape(shape);
    slic::flushStreams();

    // Generate a spatial index over the shape
    shaper->prepareShapeQuery(shapeDim, shape);
    slic::flushStreams();

    // Query the mesh against this shape
    shaper->runShapeQuery(shape);
    slic::flushStreams();

    // Apply the replacement rules for this shape against the existing materials
    shaper->applyReplacementRules(shape);
    slic::flushStreams();

    // Finalize data structures associated with this shape and spatial index
    shaper->finalizeShapeQuery();
    slic::flushStreams();
  }
  AXOM_ANNOTATE_END("shaping");

  //---------------------------------------------------------------------------
  // After shaping in all shapes, generate/adjust the material volume fractions
  //---------------------------------------------------------------------------
  AXOM_ANNOTATE_BEGIN("adjust");
  SLIC_INFO(axom::fmt::format("{:=^80}", "Generating volume fraction fields for materials"));

  shaper->adjustVolumeFractions();
  AXOM_ANNOTATE_END("adjust");

  //---------------------------------------------------------------------------
  // Compute and print volumes of each material's volume fraction
  //---------------------------------------------------------------------------
  using axom::utilities::string::startsWith;
  if(params.usesInlineBlueprintMesh())
  {
#if defined(AXOM_USE_CONDUIT) && defined(AXOM_USE_BUMP)
    if(auto* samplingShaper = dynamic_cast<quest::SamplingShaper*>(shaper))
    {
      printSummaryBlueprint(samplingShaper);
    }
#endif
  }
#if defined(AXOM_USE_MFEM)
  else if(shaper->getDC() != nullptr)
  {
    printSummaryMFEM(shaper);
  }
#endif

  //---------------------------------------------------------------------------
  // Save meshes and fields
  //---------------------------------------------------------------------------
  if(params.isVerbose())
  {
    if(auto* samplingShaper = dynamic_cast<quest::SamplingShaper*>(shaper))
    {
      SLIC_INFO(axom::fmt::format("{:-^80}", ""));
      samplingShaper->printRegisteredFieldNames(" -- after shaping");
    }
  }

  {
    AXOM_ANNOTATE_SCOPE("save shaping results");
    shaper->saveResults(params.isVerbose());
  }

  delete shaper;

  //---------------------------------------------------------------------------
  // Cleanup and exit
  //---------------------------------------------------------------------------
  SLIC_INFO(axom::fmt::format("{:-^80}", ""));
  slic::flushStreams();

  AXOM_ANNOTATE_END("quest shaping example");

  finalizeLogger();

  return 0;
}

void printVolume(const std::string mat_name, double volume)
{
  SLIC_INFO(axom::fmt::format(axom::utilities::locale(),
                              "Volume of material '{}' is {:.6Lf}",
                              mat_name,
                              volume));
}

#if defined(AXOM_USE_CONDUIT) && defined(AXOM_USE_BUMP)
/*!
 * \brief Print the summary information for Blueprint meshes.
 *
 * \param shaper The shaper that was in use for shaping.
 *
 * \note At present, only compute volumes for the SamplingShaper.
 */
void printSummaryBlueprint(axom::quest::SamplingShaper* shaper)
{
  AXOM_ANNOTATE_SCOPE("printSummaryBlueprint");
  using ExecSpace = axom::SEQ_EXEC;

  // Make sure there is a fields node. If there isn't then we do not need to do any work.
  auto* bpState = shaper->getBlueprintState();
  conduit::Node& n_mesh = bpState->getBlueprintMeshNode();
  if(!n_mesh.has_path("fields"))
  {
    return;
  }

  const conduit::Node& n_topo = bpState->getBlueprintTopologyNode();
  conduit::Node& n_fields = n_mesh.fetch_existing("fields");

  // Compute the measure field.
  namespace views = axom::bump::views;
  const conduit::Node* n_coordset =
    conduit::blueprint::mesh::utils::find_reference_node(n_topo, "coordset");
  SLIC_ERROR_IF(n_coordset == nullptr, "Coordset could not be found.");
  views::dispatch_coordset(*n_coordset, [&](auto coordsetView) {
    using CoordsetView = decltype(coordsetView);

    // Only compute over quads or hexes, depending on the dimension.
    constexpr int selected_dimensions = views::select_dimensions(CoordsetView::dimension());
    constexpr int selected_shapes =
      (CoordsetView::dimension() == 2) ? (1 << views::Quad_ShapeID) : (1 << views::Hex_ShapeID);
    views::dispatch_topology<selected_dimensions, selected_shapes>(
      n_topo,
      [&](const std::string& AXOM_UNUSED_PARAM(shape), auto topologyView) {
        using TopologyView = decltype(topologyView);
        using ShapeAdaptor = axom::bump::PrimalAdaptor<TopologyView, CoordsetView>;

        ShapeAdaptor adaptor(topologyView, coordsetView);
        axom::bump::ComputeMeasure<ExecSpace, ShapeAdaptor> m(adaptor);
        m.execute("mesh", n_fields["measure"]);
      });
  });

  // Get the measure field.
  if(!n_fields.has_path("measure"))
  {
    SLIC_INFO(axom::fmt::format("Could not find measure field."));
    return;
  }
  const auto measure =
    axom::bump::utilities::make_array_view<double>(n_fields.fetch_existing("measure/values"));

  // Compute the volumes for all material volume-fraction fields.
  for(conduit::index_t i = 0; i < n_fields.number_of_children(); i++)
  {
    conduit::Node& n_field = n_fields[i];
    const std::string name = n_field.name();
    if(quest::shaping::isVolumeFractionFieldName(name))
    {
      const auto mat_name = quest::shaping::materialNameFromVolumeFractionFieldName(name);
      const auto values =
        axom::bump::utilities::make_array_view<double>(n_field.fetch_existing("values"));

      SLIC_ERROR_IF(values.size() != measure.size(), "Incompatible sizes");
      const auto n = values.size();
      double sum = 0.;
      for(axom::IndexType j = 0; j < n; j++)
      {
        sum += values[j] * measure[j];
      }
      const double volume = shaper->allReduceSum(sum);

      printVolume(mat_name, volume);
    }
  }
}
#endif

#if defined(AXOM_USE_MFEM)
/*!
 * \brief Print the summary information for MFEM meshes.
 *
 * \param shaper The shaper that was in use for shaping.
 */
void printSummaryMFEM(axom::quest::Shaper* shaper)
{
  AXOM_ANNOTATE_SCOPE("printSummaryMFEM");

  for(auto& kv : shaper->getDC()->GetFieldMap())
  {
    if(quest::shaping::isVolumeFractionFieldName(kv.first))
    {
      const auto mat_name = quest::shaping::materialNameFromVolumeFractionFieldName(kv.first);
      auto* gf = kv.second;

      mfem::ConstantCoefficient one(1.0);
      mfem::LinearForm vol_form(gf->FESpace());
      vol_form.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));
      vol_form.Assemble();

      const double volume = shaper->allReduceSum(*gf * vol_form);

      printVolume(mat_name, volume);
    }
  }
}
#endif
