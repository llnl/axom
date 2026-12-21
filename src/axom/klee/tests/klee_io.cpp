// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/klee/io/IO.hpp"
#include "axom/klee/GeometryOperators.hpp"
#include "axom/klee/KleeError.hpp"

#include "axom/config.hpp"
#include "axom/core/utilities/FileUtilities.hpp"
#include "axom/slic.hpp"

#include "KleeMatchers.hpp"

#include "gtest/gtest.h"

#include <array>
#include <fstream>
#include <sstream>

namespace klee = axom::klee;
namespace inlet = axom::inlet;
namespace test = axom::klee::test;
namespace primal = axom::primal;

using klee::CompositeOperator;
using klee::Dimensions;
using klee::InputFormat;
using klee::KleeError;
using klee::LengthUnit;
using klee::LuaInitializationChunk;
using klee::LuaInputOptions;
using klee::Rotation;
using klee::Scale;
using klee::ShapeSet;
using klee::SliceOperator;
using klee::TransformableGeometryProperties;
using klee::Translation;
using klee::UnitConverter;
using primal::Point3D;
using primal::Vector3D;
using test::AlmostEqPoint;
using test::AlmostEqVector;
using ::testing::Contains;
using ::testing::HasSubstr;
using ::testing::Not;
using ::testing::Truly;

namespace
{
ShapeSet readShapeSetFromString(const std::string& input)
{
  std::istringstream istream(input);
  return klee::readShapeSet(istream);
}

ShapeSet readShapeSetFromString(const std::string& input, InputFormat format)
{
  std::istringstream istream(input);
  return klee::readShapeSet(istream, format);
}

ShapeSet readShapeSetFromString(const std::string& input,
                                InputFormat format,
                                const LuaInputOptions& options)
{
  std::istringstream istream(input);
  return klee::readShapeSet(istream, format, options);
}

#ifdef AXOM_USE_LUA
// Each once(value) closure rejects duplicate calls. The tests check the resulting
// operators to verify that each field was also evaluated at least once.
ShapeSet readLuaWithOnce(const std::string& deck)
{
  return readShapeSetFromString(R"(
    local function once(value)
      local called = false
      return function()
        assert(not called, "callback evaluated more than once")
        called = true
        return value
      end
    end
  )" + deck,
                                InputFormat::Lua);
}

std::string makeLuaSliceCallbackInput(const std::string& sliceFields)
{
  std::ostringstream input;
  input << R"(
    dimensions = 2
    shapes = {
      {
        name = "slice_callback",
        material = "steel",
        geometry = {
          format = "stl",
          path = "slice_callback.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            {
              slice = {
  )" << sliceFields
        << R"(
              }
            }
          }
        }
      }
    }
  )";
  return input.str();
}

std::string makeLuaRotationCallbackInput(const std::string& rotationFields)
{
  std::ostringstream input;
  input << R"(
    dimensions = 3
    shapes = {
      {
        name = "rotation_callback",
        material = "steel",
        geometry = {
          format = "stl",
          path = "rotation_callback.stl",
          units = "cm",
          operators = {
            {
  )" << rotationFields
        << R"(
            }
          }
        }
      }
    }
  )";
  return input.str();
}

std::string makeLuaStringOperatorCallbackInput(const std::string& fieldName,
                                               const std::string& returnExpression)
{
  std::ostringstream input;
  input << R"(
    dimensions = 2

    named_operators = {
      {
        name = "shift3d",
        start_dimensions = 3,
        units = "cm",
        value = {
          { translate = {1, 2, 3} }
        }
      }
    }

    shapes = {
      {
        name = "string_callback",
        material = "steel",
        geometry = {
          format = "stl",
          path = "string_callback.stl",
          units = "cm",
          operators = {
            {
  )" << fieldName
        << " = function() return " << returnExpression << R"( end
            }
          }
        }
      }
    }
  )";
  return input.str();
}
#endif
}  // end namespace

TEST(IOTest, readShapeSet_noShapes)
{
  auto shapeSet = readShapeSetFromString(R"(
        dimensions: 2
        shapes: [])");
  EXPECT_TRUE(shapeSet.getShapes().empty());
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  EXPECT_NE(Dimensions::Three, shapeSet.getDimensions());
  EXPECT_NE(Dimensions::Unspecified, shapeSet.getDimensions());
}

TEST(IOTest, readShapeSet_invalidDimensions)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions: 5
      shapes: [])");
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("dimensions"));
  }
}

TEST(IOTest, readShapeSet_shapeWithNoReplacementLists)
{
  auto shapeSet = readShapeSetFromString(R"(
        dimensions: 2
        shapes:
          - name: wheel
            material: steel
            geometry:
              format: test_format
              path: path/to/file.format
    )");

  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());

  auto& shape = shapes[0];
  EXPECT_TRUE(shape.replaces("mat1"));
  EXPECT_TRUE(shape.replaces("mat2"));
  EXPECT_EQ("wheel", shape.getName());
  EXPECT_EQ("steel", shape.getMaterial());

  auto& geometry = shape.getGeometry();
  EXPECT_EQ("test_format", geometry.getFormat());
  EXPECT_EQ("path/to/file.format", geometry.getPath());
  EXPECT_FALSE(geometry.getGeometryOperator());

  EXPECT_EQ(geometry.getInputDimensions(), Dimensions::Two);
  EXPECT_EQ(geometry.getOutputDimensions(), Dimensions::Two);
}

TEST(IOTest, readShapeSet_shapeWithReplacesList)
{
  auto shapeSet = readShapeSetFromString(R"(
        dimensions: 2
        shapes:
          - name: wheel
            material: steel
            replaces: [mat1, mat2]
            geometry:
              format: test_format
              path: path/to/file.format
)");

  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());

  auto& shape = shapes[0];
  EXPECT_TRUE(shape.replaces("mat1"));
  EXPECT_TRUE(shape.replaces("mat2"));
  EXPECT_FALSE(shape.replaces("material_not_in_list"));
}

TEST(IOTest, readShapeSet_shapeWithDoesNotReplaceList)
{
  auto shapeSet = readShapeSetFromString(R"(
        dimensions: 2
        shapes:
          - name: wheel
            material: steel
            does_not_replace: [mat1, mat2]
            geometry:
              format: test_format
              path: path/to/file.format
    )");

  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());

  auto& shape = shapes[0];
  EXPECT_FALSE(shape.replaces("mat1"));
  EXPECT_FALSE(shape.replaces("mat2"));
  EXPECT_TRUE(shape.replaces("material_not_in_list"));
}

TEST(IOTest, readShapeSet_missingName)
{
  auto input = R"(
    dimensions: 2

    shapes:
      - material: steel
        geometry:
          format: test_format
          path: path/to/my.file
  )";

  try
  {
    readShapeSetFromString(input);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("name"));
  }
}

TEST(IOTest, readShapeSet_missingMaterial)
{
  auto input = R"(
    dimensions: 2

    shapes:
      - name: wheel
        geometry:
          format: test_format
          path: path/to/my.file
  )";

  try
  {
    readShapeSetFromString(input);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("material"));
  }
}

TEST(IOTest, readShapeSet_missingGeometryPath)
{
  // Expect a validation error when 'geometry/path' is missing
  // and 'geometry/format' is not "none"
  {
    auto input = R"(
      dimensions: 2

      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
    )";

    try
    {
      readShapeSetFromString(input);
      FAIL() << "Should have thrown";
    }
    catch(const KleeError& err)
    {
      EXPECT_THAT(err.what(), HasSubstr("Provided format"));
    }
  }

  // Valid when 'geometry/path' is missing and 'geometry/format' is none
  {
    auto input = R"(
      dimensions: 2

      shapes:
        - name: wheel
          material: steel
          geometry:
            format: none
    )";

    try
    {
      readShapeSetFromString(input);
      SUCCEED();
    }
    catch(const KleeError& err)
    {
      FAIL() << "Should not have thrown. Error message: " << err.what();
    }
  }
}

TEST(IOTest, readShapeSet_formatGeometryFormat)
{
  auto input = R"(
    dimensions: 2

    shapes:
      - name: wheel
        material: steel
        geometry:
          path: my/file.format
  )";

  try
  {
    readShapeSetFromString(input);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("format"));
  }
}

TEST(IOTest, readShapeSet_file)
{
  std::string fileName = "testFile.yaml";

  std::string fileContents = R"(
    dimensions: 2

    shapes:
      - name: wheel
        material: steel
        geometry:
          format: test_format
          path: path/to/file.format)";
  std::ofstream fout {fileName};
  fout << fileContents;
  fout.close();

  auto shapeSet = klee::readShapeSet(fileName);
  EXPECT_EQ(1u, shapeSet.getShapes().size());
  EXPECT_EQ("testFile.yaml", shapeSet.getPath());
}

TEST(IOTest, readShapeSet_explicitYamlStreamFormat)
{
  auto shapeSet = readShapeSetFromString(R"(
    dimensions: 2
    shapes:
      - name: wheel
        material: steel
        geometry:
          format: test_format
          path: path/to/file.format
  )",
                                         InputFormat::YAML);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  EXPECT_EQ("wheel", shapeSet.getShapes()[0].getName());
}

TEST(IOTest, readShapeSet_fileWithoutExtensionDefaultsToYaml)
{
  const std::string fileName = "missingKleeInputWithoutExtension";
  ASSERT_FALSE(axom::utilities::filesystem::pathExists(fileName));
  try
  {
    klee::readShapeSet(fileName);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ(axom::Path {fileName}, error.getErrors()[0].path);
    EXPECT_THAT(error.what(), HasSubstr("Failed to parse YAML Klee input"));
  }
}

TEST(IOTest, readShapeSet_explicitYamlOverridesFileExtension)
{
  axom::utilities::filesystem::TempFile input {"explicitYaml", "lua"};
  input.write(R"(
    dimensions: 2
    shapes: [])");

  auto shapeSet = klee::readShapeSet(input.getPath(), InputFormat::YAML);
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  EXPECT_EQ(input.getPath(), shapeSet.getPath());
}

TEST(IOTest, readShapeSet_explicitFormatReportsParseFailure)
{
  axom::utilities::filesystem::TempFile input {"invalidExplicitYaml", "lua"};
  input.write("dimensions: [");
  try
  {
    klee::readShapeSet(input.getPath(), InputFormat::YAML);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ(axom::Path {input.getPath()}, error.getErrors()[0].path);
    EXPECT_THAT(error.what(), HasSubstr("Failed to parse YAML Klee input"));
  }
}

TEST(IOTest, readShapeSet_emptyStreamReportsParseFailure)
{
  try
  {
    readShapeSetFromString("", InputFormat::YAML);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ(axom::Path {"<stream>"}, error.getErrors()[0].path);
    EXPECT_STREQ("Failed to parse YAML Klee input from stream.", error.what());
  }
}

TEST(IOTest, readShapeSet_missingFileReportsParseFailure)
{
  const std::string fileName = "missingKleeInput.yaml";
  try
  {
    klee::readShapeSet(fileName);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ(axom::Path {fileName}, error.getErrors()[0].path);
    EXPECT_STREQ("Failed to parse YAML Klee input from file 'missingKleeInput.yaml'.", error.what());
  }
}

TEST(IOTest, readShapeSet_unsupportedFileExtension)
{
  try
  {
    klee::readShapeSet("testFile.json");
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("Unsupported Klee input file extension '.json'"));
    EXPECT_THAT(err.what(), HasSubstr(".yaml, .yml, and .lua"));
  }
}

TEST(IOTest, readShapeSet_streamDefaultsToYaml)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions = 2
      shapes = {}
    )");
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("dimensions"));
  }
}

TEST(IOTest, readShapeSet_yamlAcceptsEmptyLuaOptions)
{
  const std::string deck = "dimensions: 2\nshapes: []";
  const LuaInputOptions options {};
  EXPECT_EQ(Dimensions::Two,
            readShapeSetFromString(deck, InputFormat::YAML, options).getDimensions());

  axom::utilities::filesystem::TempFile input {"emptyOptions", "yaml"};
  input.write(deck);
  const auto shapeSet = klee::readShapeSet(input.getPath(), options);
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  EXPECT_EQ(input.getPath(), shapeSet.getPath());
}

TEST(IOTest, readShapeSet_yamlRejectsLuaInitialization)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {dimensions = 2}"};

  try
  {
    readShapeSetFromString(R"(
      dimensions: 2
      shapes: []
    )",
                           InputFormat::YAML,
                           options);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("Lua initialization"));
    EXPECT_THAT(err.what(), HasSubstr("Lua input decks"));
  }
}

#ifndef AXOM_USE_LUA
TEST(IOTest, readShapeSet_luaUnavailableDiagnostic)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions = 2
      shapes = {}
    )",
                           InputFormat::Lua);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_STREQ(
      "Lua input files require Axom configured with AXOM_ENABLE_LUA=ON and Sol library "
      "support. Rebuild Axom with Lua enabled or convert the file to YAML.",
      err.what());
  }
}
#endif

#ifdef AXOM_USE_LUA
TEST(IOTest, readShapeSet_scopesSlicErrorsToInputReading)
{
  axom::slic::ScopedAbortToThrow callerAbort;
  auto* const logger = axom::slic::Logger::getActiveLogger();
  const auto abortFunction = axom::slic::getAbortFunction();
  const auto abortOnWarning = axom::slic::isAbortOnWarningsEnabled();
  const auto logLevel = axom::slic::getLoggingMsgLevel();

  for(bool abortOnError : {false, true})
  {
    axom::slic::setAbortOnError(abortOnError);
    EXPECT_NO_THROW(readShapeSetFromString("dimensions = 2; shapes = {}", InputFormat::Lua));
    const auto streamCount = logger->getNumStreamsAtMsgLevel(axom::slic::message::Error);

    // Both Lua execution and return conversion failures must stop input reading,
    // even when the caller normally allows SLIC errors to continue.
    for(const char* callback : {"error('scoped callback failure')", "return {}"})
    {
      const auto fields = std::string {"rotate = function() "} + callback + " end, axis = {0, 0, 1}";
      try
      {
        readShapeSetFromString(makeLuaRotationCallbackInput(fields), InputFormat::Lua);
        FAIL() << "Expected KleeError";
      }
      catch(const KleeError& error)
      {
        ASSERT_EQ(1u, error.getErrors().size());
        EXPECT_EQ("rotate", error.getErrors()[0].path.baseName());
        EXPECT_THAT(error.what(), HasSubstr("shape 'rotation_callback' operator 1"));
        EXPECT_THAT(error.what(), HasSubstr("[Inlet] Lua function call failed"));
        // SLIC appends a stack trace to error messages; it is not input feedback.
        EXPECT_THAT(error.what(), Not(HasSubstr("StackTrace")));
      }
      EXPECT_EQ(logger, axom::slic::Logger::getActiveLogger());
      EXPECT_EQ(abortOnError, axom::slic::isAbortOnErrorsEnabled());
      EXPECT_EQ(abortOnWarning, axom::slic::isAbortOnWarningsEnabled());
      EXPECT_EQ(abortFunction, axom::slic::getAbortFunction());
      EXPECT_EQ(logLevel, axom::slic::getLoggingMsgLevel());
      EXPECT_EQ(streamCount, logger->getNumStreamsAtMsgLevel(axom::slic::message::Error));

      if(abortOnError)
      {
        EXPECT_THROW(SLIC_ERROR("outside Klee input"), axom::slic::SlicAbortException);
      }
      else
      {
        EXPECT_NO_THROW(SLIC_ERROR("outside Klee input"));
      }
    }
  }
}

TEST(IOTest, readShapeSet_respectsDisabledSlicLogging)
{
  // A fresh logger has all message levels disabled. The error stream will
  // never see the Lua failure, so intercept the caller's abort in this test.
  const auto previous = axom::slic::getActiveLoggerName();
  static const bool created = axom::slic::Logger::createLogger("klee_disabled_logging");
  ASSERT_TRUE(created);
  ASSERT_TRUE(axom::slic::activateLogger("klee_disabled_logging"));
  {
    axom::slic::ScopedAbortToThrow callerAbort;
    const auto input =
      makeLuaRotationCallbackInput("rotate = function() error('bad angle') end, axis = {0, 0, 1}");
    EXPECT_THROW(readShapeSetFromString(input, InputFormat::Lua), axom::slic::SlicAbortException);
  }
  ASSERT_TRUE(axom::slic::activateLogger(previous));
}

TEST(IOTest, readShapeSet_explicitLuaOverridesFileExtension)
{
  axom::utilities::filesystem::TempFile input {"explicitLua", "yaml"};
  input.write(R"(
    dimensions = dimensions or 3
    shapes = {})");

  EXPECT_EQ(Dimensions::Three, klee::readShapeSet(input.getPath(), InputFormat::Lua).getDimensions());

  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {dimensions = 2}"};
  auto shapeSet = klee::readShapeSet(input.getPath(), InputFormat::Lua, options);
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  EXPECT_EQ(input.getPath(), shapeSet.getPath());
}

TEST(IOTest, readShapeSet_luaFileCallbackErrorIncludesContext)
{
  axom::utilities::filesystem::TempFile input {"callbackError", "lua"};
  input.write(makeLuaRotationCallbackInput(
    "rotate = function() error('file callback failure') end, axis = {0, 0, 1}"));
  try
  {
    klee::readShapeSet(input.getPath());
    FAIL() << "Expected KleeError";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ("rotate", error.getErrors()[0].path.baseName());
    EXPECT_THAT(error.what(), HasSubstr("shape 'rotation_callback' operator 1"));
    EXPECT_THAT(error.what(), HasSubstr("file callback failure"));
  }
}

TEST(IOTest, readShapeSet_inferredLuaAcceptsInitializationOptions)
{
  axom::utilities::filesystem::TempFile input {"inferredLua", "lua"};
  input.write("shapes = {}");

  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {dimensions = 2}"};
  auto shapeSet = klee::readShapeSet(input.getPath(), options);
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  EXPECT_EQ(input.getPath(), shapeSet.getPath());
}

TEST(IOTest, readShapeSet_malformedLuaReportsParseFailure)
{
  try
  {
    readShapeSetFromString("dimensions =", InputFormat::Lua);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ(axom::Path {"<stream>"}, error.getErrors()[0].path);
    EXPECT_THAT(error.what(), HasSubstr("Failed to parse Lua Klee input from stream"));
  }
}

TEST(IOTest, readShapeSet_luaStreamMinimalShapeList)
{
  auto shapeSet = readShapeSetFromString(R"(
    dimensions = 2
    shapes = {
      {
        name = "wheel",
        material = "steel",
        geometry = {
          format = "test_format",
          path = "path/to/file.format"
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  const auto& shape = shapeSet.getShapes()[0];
  EXPECT_EQ("wheel", shape.getName());
  EXPECT_EQ("steel", shape.getMaterial());
  EXPECT_EQ("test_format", shape.getGeometry().getFormat());
  EXPECT_EQ("path/to/file.format", shape.getGeometry().getPath());
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
}

TEST(IOTest, readShapeSet_luaInitializationProvidesDimensionAndOperator)
{
  LuaInitializationChunk initialization {R"(
    local dim = 2
    local lift = 3.0

    return {
      dimensions = dim,
      shape_suffix = "2d",
      lift = lift,
      enabled = true
    }
  )",
                                         "runtime_initialization"};
  LuaInputOptions options;
  options.initialization = initialization;

  auto shapeSet = readShapeSetFromString(R"(
    local function shape_path()
      return "part_" .. shape_suffix .. ".stl"
    end

    shapes = {
      {
        name = "controlled",
        material = "steel",
        geometry = {
          format = "stl",
          path = enabled and shape_path() or "disabled.stl",
          units = "cm",
          operators = {
            { translate = (dimensions == 2) and {1.0, lift} or {1.0, 0.0, lift} }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua,
                                         options);

  ASSERT_EQ(Dimensions::Two, shapeSet.getDimensions());
  ASSERT_EQ(1u, shapeSet.getShapes().size());
  const auto& geometry = shapeSet.getShapes()[0].getGeometry();
  EXPECT_EQ("part_2d.stl", geometry.getPath());
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometry.getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());
  auto translation = std::dynamic_pointer_cast<const Translation>(composite->getOperators()[0]);
  ASSERT_TRUE(translation);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {1.0, 3.0, 0.0}));
}

TEST(IOTest, readShapeSet_luaInitializationExportsMutableGlobals)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {R"(
    return {
      dimensions = 2,
      settings = {
        lift = 3.0
      }
    }
  )"};

  auto shapeSet = readShapeSetFromString(R"(
    assert(dimensions == 2 and settings.lift == 3.0)
    dimensions = 3
    settings.lift = 7.0

    shapes = {
      {
        name = "overridden",
        material = "steel",
        geometry = {
          format = "stl",
          path = "part.stl",
          units = "cm",
          operators = {
            { translate = {1.0, 2.0, settings.lift} }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua,
                                         options);

  ASSERT_EQ(Dimensions::Three, shapeSet.getDimensions());
  ASSERT_EQ(1u, shapeSet.getShapes().size());
  const auto& geometry = shapeSet.getShapes()[0].getGeometry();
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometry.getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());
  auto translation = std::dynamic_pointer_cast<const Translation>(composite->getOperators()[0]);
  ASSERT_TRUE(translation);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {1.0, 2.0, 7.0}));
}

TEST(IOTest, readShapeSet_luaInitializationExportsVectorValues)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {R"(
    return {
      offset = Vector.new(1, 2),
      settings = {offset = Vector.new(3, 4)}
    }
  )"};

  auto shapeSet = readShapeSetFromString(R"(
    assert(type(offset) == "userdata" and type(settings.offset) == "userdata")
    dimensions = 2
    shapes = {
      {
        name = "vector_exports",
        material = "steel",
        geometry = {
          format = "stl",
          path = "part.stl",
          units = "cm",
          operators = {
            { translate = function() return offset end },
            { translate = function() return settings.offset end }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua,
                                         options);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  const std::array<Vector3D, 2> expectedOffsets {{{1, 2, 0}, {3, 4, 0}}};
  ASSERT_EQ(expectedOffsets.size(), composite->getOperators().size());
  for(std::size_t i = 0; i < expectedOffsets.size(); ++i)
  {
    SCOPED_TRACE(i);
    auto translation = std::dynamic_pointer_cast<const Translation>(composite->getOperators()[i]);
    ASSERT_TRUE(translation);
    EXPECT_THAT(translation->getOffset(), AlmostEqVector(expectedOffsets[i]));
  }
}

TEST(IOTest, readShapeSet_luaInitializationExportsCyclicHelper)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {R"(
    local settings = {dim = 2}
    settings.self = settings
    return {settings = settings}
  )"};

  const auto shapeSet = readShapeSetFromString(R"(
    assert(settings.self == settings)
    dimensions = settings.self.dim
    shapes = {}
  )",
                                               InputFormat::Lua,
                                               options);
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  EXPECT_TRUE(shapeSet.getShapes().empty());
}

TEST(IOTest, readShapeSet_luaInitializationIsolatesUnexportedGlobals)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {R"(
    unexported_value = "private"
    _G.also_unexported = "private"
    math = {sqrt = function() return -1 end}
    return {exported_value = 2}
  )"};

  const auto shapeSet = readShapeSetFromString(R"(
    assert(unexported_value == nil and also_unexported == nil)
    assert(math.sqrt(9) == 3)
    dimensions = exported_value
    shapes = {}
  )",
                                               InputFormat::Lua,
                                               options);

  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
}

TEST(IOTest, readShapeSet_luaInitializationCannotSetSchemaGlobalsWithoutExporting)
{
  for(const char* source : {"dimensions = 2; return {}", "_G.dimensions = 2; return {}"})
  {
    SCOPED_TRACE(source);
    LuaInputOptions options;
    options.initialization = LuaInitializationChunk {source};
    try
    {
      readShapeSetFromString("shapes = {}", InputFormat::Lua, options);
      FAIL() << "Expected missing dimensions";
    }
    catch(const KleeError& err)
    {
      EXPECT_THAT(err.what(), HasSubstr("dimensions"));
    }
  }
}

TEST(IOTest, readShapeSet_luaInitializationClosureRetainsEnvironment)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {R"(
    local base_offset = 1.5
    private_offset = 3.5

    return {
      dimensions = 2,
      offset = function()
        return {base_offset, private_offset}
      end
    }
  )"};

  auto shapeSet = readShapeSetFromString(R"(
    assert(base_offset == nil and private_offset == nil)
    shapes = {
      {
        name = "closure",
        material = "steel",
        geometry = {
          format = "stl",
          path = "closure.stl",
          units = "cm",
          operators = {
            { translate = offset }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua,
                                         options);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  const auto& geometry = shapeSet.getShapes()[0].getGeometry();
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometry.getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());
  auto translation = std::dynamic_pointer_cast<const Translation>(composite->getOperators()[0]);
  ASSERT_TRUE(translation);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {1.5, 3.5, 0.0}));
}

TEST(IOTest, readShapeSet_luaInitializationCallbackErrorIncludesLabel)
{
  LuaInputOptions options;
  options.initialization =
    LuaInitializationChunk {"return {angle = function() error('bad angle') end}", "rotation.lua"};

  try
  {
    readShapeSetFromString(makeLuaRotationCallbackInput("rotate = angle, axis = {0, 0, 1}"),
                           InputFormat::Lua,
                           options);
    FAIL() << "Expected KleeError";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ("rotate", error.getErrors()[0].path.baseName());
    EXPECT_THAT(error.what(), HasSubstr("shape 'rotation_callback' operator 1"));
    EXPECT_THAT(error.what(), HasSubstr("rotation.lua"));
    EXPECT_THAT(error.what(), HasSubstr("bad angle"));
  }
}

TEST(IOTest, readShapeSet_luaInitializationHelperErrorUsesDefaultLabel)
{
  LuaInputOptions options;
  options.initialization =
    LuaInitializationChunk {"return {dim = function() error('missing dimension') end}", ""};

  try
  {
    readShapeSetFromString("dimensions = dim(); shapes = {}", InputFormat::Lua, options);
    FAIL() << "Expected KleeError";
  }
  catch(const KleeError& error)
  {
    ASSERT_EQ(1u, error.getErrors().size());
    EXPECT_EQ(axom::Path {"<stream>"}, error.getErrors()[0].path);
    EXPECT_THAT(error.what(), HasSubstr("<lua initialization>"));
    EXPECT_THAT(error.what(), HasSubstr("missing dimension"));
  }
}

TEST(IOTest, readShapeSet_luaInitializationPreservesLuaInteger)
{
  // 2^53 + 1 loses precision if a Lua integer passes through a C++ double.
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {exact_integer = 9007199254740993}"};

  const auto shapeSet = readShapeSetFromString(R"(
    assert(exact_integer == 9007199254740993)
    dimensions = 2
    shapes = {}
  )",
                                               InputFormat::Lua,
                                               options);

  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
}

TEST(IOTest, readShapeSet_luaInitializationIsolationIsShallow)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {R"(
    math.initialization_count = (math.initialization_count or 0) + 1
    return {}
  )"};

  // The chunk and deck share math, but each read starts with fresh Lua state.
  for(int i = 0; i < 2; ++i)
  {
    SCOPED_TRACE(i);
    const auto shapeSet = readShapeSetFromString(R"(
      assert(math.initialization_count == 1)
      dimensions = 2
      shapes = {}
    )",
                                                 InputFormat::Lua,
                                                 options);
    EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
  }
}

TEST(IOTest, readShapeSet_luaInitializationRejectsInvalidChunks)
{
  struct FailureCase
  {
    const char* source;
    const char* expectedMessage;
  };
  const std::array<FailureCase, 8> cases {{
    {"", "empty"},
    {"return {", "syntax error"},
    {"error('initialization boom')", "initialization boom"},
    {"error({})", "runtime error"},
    {"local value = 2", "must return a table"},
    {"return 2", "must return a table"},
    {"return Vector.new(1, 2)", "must return a table"},
    {"return {[1] = 2}", "string keys"},
  }};

  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(testCase.source);
    LuaInputOptions options;
    options.initialization = LuaInitializationChunk {testCase.source, "init.lua"};
    try
    {
      readShapeSetFromString("dimensions = 2; shapes = {}", InputFormat::Lua, options);
      FAIL() << "Expected initialization to fail";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(axom::Path {"init.lua"}, err.getErrors()[0].path);
      EXPECT_THAT(err.what(), HasSubstr("init.lua"));
      EXPECT_THAT(err.what(), HasSubstr(testCase.expectedMessage));
    }
  }
}

TEST(IOTest, readShapeSet_luaInitializationAcceptsUnderscoresAndDigits)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {_shape_dim2 = 2}"};

  const auto shapeSet =
    readShapeSetFromString("dimensions = _shape_dim2; shapes = {}", InputFormat::Lua, options);
  EXPECT_EQ(Dimensions::Two, shapeSet.getDimensions());
}

TEST(IOTest, readShapeSet_luaInitializationRejectsInvalidExportNames)
{
  struct FailureCase
  {
    const char* name;
    const char* expectedMessage;
  };
  const std::array<FailureCase, 7> cases {{
    {"", "Lua identifiers"},
    {"shape-dim", "Lua identifiers"},
    {"2dim", "Lua identifiers"},
    {"function", "Reserved Lua keywords"},
    {"math", "conflicts with an existing Lua global"},
    {"Vector", "conflicts with an existing Lua global"},
    {"_G", "conflicts with an existing Lua global"},
  }};

  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(testCase.name);
    const std::string source = std::string {"return {['"} + testCase.name + "'] = 2}";
    LuaInputOptions options;
    options.initialization = LuaInitializationChunk {source, "init.lua"};
    try
    {
      readShapeSetFromString("dimensions = 2; shapes = {}", InputFormat::Lua, options);
      FAIL() << "Expected invalid export name";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(axom::Path {std::string {"init.lua/"} + testCase.name}, err.getErrors()[0].path);
      EXPECT_THAT(err.what(), HasSubstr("init.lua"));
      EXPECT_THAT(err.what(), HasSubstr(std::string {"'"} + testCase.name + "'"));
      EXPECT_THAT(err.what(), HasSubstr(testCase.expectedMessage));
    }
  }
}

TEST(IOTest, readShapeSet_luaInitializationAllowsOnlyExportedHelperNames)
{
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {dim = 2}"};
  try
  {
    readShapeSetFromString("dimensions = dim; extra = dim; shapes = {}", InputFormat::Lua, options);
    FAIL() << "Expected an unexpected global";
  }
  catch(const KleeError& err)
  {
    ASSERT_EQ(1u, err.getErrors().size());
    EXPECT_EQ(axom::Path {"extra"}, err.getErrors()[0].path);
    EXPECT_THAT(err.what(), HasSubstr("Unexpected global variable 'extra'"));
  }
}

TEST(IOTest, readShapeSet_luaInitializationScopesAllowedGlobalsToOneRead)
{
  // Both reads define a valid deck, but only initialization permits the global dim.
  const std::string deck = "dim = dim or 3; dimensions = dim; shapes = {}";
  axom::utilities::filesystem::TempFile input {"allowedGlobals", "lua"};
  input.write(deck);
  LuaInputOptions options;
  options.initialization = LuaInitializationChunk {"return {dim = 2}"};

  for(bool fromFile : {false, true})
  {
    SCOPED_TRACE(fromFile ? "file" : "stream");
    const auto read = [&](const LuaInputOptions& opts) {
      return fromFile ? klee::readShapeSet(input.getPath(), opts)
                      : readShapeSetFromString(deck, InputFormat::Lua, opts);
    };
    EXPECT_EQ(Dimensions::Two, read(options).getDimensions());
    try
    {
      read(LuaInputOptions {});
      FAIL() << "Expected an unexpected global";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(axom::Path {"dim"}, err.getErrors()[0].path);
      EXPECT_THAT(err.what(), HasSubstr("Unexpected global variable 'dim'"));
    }
  }
}

TEST(IOTest, readShapeSet_luaFileExtension)
{
  std::string fileName = "testFile.lua";

  std::string fileContents = R"(
    dimensions = 2
    shapes = {
      {
        name = "wheel",
        material = "steel",
        geometry = {
          format = "test_format",
          path = "relative/path.format"
        }
      }
    }
  )";
  std::ofstream fout {fileName};
  fout << fileContents;
  fout.close();

  auto shapeSet = klee::readShapeSet(fileName);
  ASSERT_EQ(1u, shapeSet.getShapes().size());
  EXPECT_EQ("testFile.lua", shapeSet.getPath());
  EXPECT_EQ("relative/path.format", shapeSet.getShapes()[0].getGeometry().getPath());
}

TEST(IOTest, readShapeSet_luaReplacementRules)
{
  auto replaces = readShapeSetFromString(R"(
    dimensions = 2
    shapes = {
      {
        name = "wheel",
        material = "steel",
        replaces = {"mat1", "mat2"},
        geometry = {
          format = "test_format",
          path = "path/to/file.format"
        }
      }
    }
  )",
                                         InputFormat::Lua);
  ASSERT_EQ(1u, replaces.getShapes().size());
  EXPECT_TRUE(replaces.getShapes()[0].replaces("mat1"));
  EXPECT_FALSE(replaces.getShapes()[0].replaces("mat3"));

  auto doesNotReplace = readShapeSetFromString(R"(
    dimensions = 2
    shapes = {
      {
        name = "wheel",
        material = "steel",
        does_not_replace = {"mat1", "mat2"},
        geometry = {
          format = "test_format",
          path = "path/to/file.format"
        }
      }
    }
  )",
                                               InputFormat::Lua);
  ASSERT_EQ(1u, doesNotReplace.getShapes().size());
  EXPECT_FALSE(doesNotReplace.getShapes()[0].replaces("mat1"));
  EXPECT_TRUE(doesNotReplace.getShapes()[0].replaces("mat3"));
}

TEST(IOTest, readShapeSet_luaGeometryOperators)
{
  auto shapeSet = readShapeSetFromString(R"(
    dimensions = 3
    shapes = {
      {
        name = "windshield",
        material = "glass",
        geometry = {
          format = "stl",
          path = "windshield.stl",
          start_units = "m",
          end_units = "cm",
          operators = {
            { rotate = 90, axis = {0, 1, 0}, center = {0, 0, -10} },
            { translate = {10, 20, 30} },
            { scale = {1.5, 2.5, 3.5}, center = {1, 2, 3} },
            { convert_units_to = "cm" }
          }
        }
      },
      {
        name = "slice",
        material = "steel",
        geometry = {
          format = "stl",
          path = "slice.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            { slice = { x = 10 } }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(2u, shapeSet.getShapes().size());
  const auto& geometryOperator = shapeSet.getShapes()[0].getGeometry().getGeometryOperator();
  ASSERT_TRUE(geometryOperator);
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometryOperator);
  ASSERT_TRUE(composite);
  ASSERT_EQ(4u, composite->getOperators().size());

  auto rotation = dynamic_cast<const Rotation*>(composite->getOperators()[0].get());
  ASSERT_NE(rotation, nullptr);
  EXPECT_EQ(rotation->getAngle(), 90);

  auto translation = dynamic_cast<const Translation*>(composite->getOperators()[1].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {10, 20, 30}));

  auto scale = dynamic_cast<const Scale*>(composite->getOperators()[2].get());
  ASSERT_NE(scale, nullptr);
  EXPECT_DOUBLE_EQ(1.5, scale->getXFactor());
  EXPECT_DOUBLE_EQ(2.5, scale->getYFactor());
  EXPECT_DOUBLE_EQ(3.5, scale->getZFactor());
  EXPECT_THAT(scale->getCenter(), AlmostEqPoint(Point3D {1, 2, 3}));
  EXPECT_EQ(LengthUnit::cm, composite->getEndProperties().units);

  auto sliceComposite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[1].getGeometry().getGeometryOperator());
  ASSERT_TRUE(sliceComposite);
  ASSERT_EQ(1u, sliceComposite->getOperators().size());
  EXPECT_TRUE(std::dynamic_pointer_cast<const SliceOperator>(sliceComposite->getOperators()[0]));
}

TEST(IOTest, readShapeSet_luaNamedGeometryOperatorsWithNestedRef)
{
  auto shapeSet = readShapeSetFromString(R"(
    dimensions = 2

    shapes = {
      {
        name = "wheel",
        material = "steel",
        geometry = {
          format = "test_format",
          path = "path/to/file.format",
          units = "m",
          operators = {
            { ref = "outer_operation" }
          }
        }
      }
    }

    named_operators = {
      {
        name = "inner_operation",
        units = "m",
        value = {
          { rotate = 90 }
        }
      },
      {
        name = "outer_operation",
        units = "m",
        value = {
          { ref = "inner_operation" },
          { translate = {10, 20} }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());
  auto referenced = dynamic_cast<const CompositeOperator*>(composite->getOperators()[0].get());
  ASSERT_NE(referenced, nullptr);
  ASSERT_EQ(2u, referenced->getOperators().size());
  auto nested = dynamic_cast<const CompositeOperator*>(referenced->getOperators()[0].get());
  ASSERT_NE(nested, nullptr);
  EXPECT_EQ(1u, nested->getOperators().size());
  auto translation = dynamic_cast<const Translation*>(referenced->getOperators()[1].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {10, 20, 0}));
}

TEST(IOTest, readShapeSet_luaNamedOperatorCallbackIsEvaluatedOnceAndReused)
{
  auto shapeSet = readShapeSetFromString(R"(
    local callback_calls = 0

    dimensions = 2

    named_operators = {
      {
        name = "shared_callback",
        units = "cm",
        value = {
          {
            translate = function()
              callback_calls = callback_calls + 1
              return {callback_calls, 2}
            end
          }
        }
      }
    }

    shapes = {
      {
        name = "first",
        material = "steel",
        geometry = {
          format = "stl",
          path = "first.stl",
          units = "cm",
          operators = {
            { ref = "shared_callback" }
          }
        }
      },
      {
        name = "second",
        material = "steel",
        geometry = {
          format = "stl",
          path = "second.stl",
          units = "cm",
          operators = {
            { ref = function() return "shared_callback" end }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(2u, shapeSet.getShapes().size());
  auto firstComposite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  auto secondComposite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[1].getGeometry().getGeometryOperator());
  ASSERT_TRUE(firstComposite);
  ASSERT_TRUE(secondComposite);
  ASSERT_EQ(1u, firstComposite->getOperators().size());
  ASSERT_EQ(1u, secondComposite->getOperators().size());

  // Both refs reuse the concrete named operator built before either shape.
  EXPECT_EQ(firstComposite->getOperators()[0], secondComposite->getOperators()[0]);
  auto sharedOperator =
    std::dynamic_pointer_cast<const CompositeOperator>(firstComposite->getOperators()[0]);
  ASSERT_TRUE(sharedOperator);
  ASSERT_EQ(1u, sharedOperator->getOperators().size());
  auto translation = std::dynamic_pointer_cast<const Translation>(sharedOperator->getOperators()[0]);
  ASSERT_TRUE(translation);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {1, 2, 0}));
}

TEST(IOTest, readShapeSet_luaCallbacksAreEachEvaluatedOnce)
{
  // The same function in two fields must be called once per field, in either order.
  const auto shapeSet = readShapeSetFromString(R"(
    local calls = 0
    local function next_vector()
      calls = calls + 1
      assert(calls <= 2, "extra callback evaluation")
      return {calls, 0, 0}
    end

    dimensions = 3
    shapes = {{
      name = "shared_function",
      material = "steel",
      geometry = {
        format = "stl",
        path = "part.stl",
        units = "cm",
        operators = {{ rotate = 45, axis = next_vector, center = next_vector }}
      }
    }}
  )",
                                               InputFormat::Lua);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  const auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());
  const auto rotation = std::dynamic_pointer_cast<const Rotation>(composite->getOperators()[0]);
  ASSERT_TRUE(rotation);
  EXPECT_THAT((std::array<double, 2> {rotation->getAxis()[0], rotation->getCenter()[0]}),
              ::testing::UnorderedElementsAre(1., 2.));
}

TEST(IOTest, readShapeSet_luaNamedOperatorCallbackErrorIncludesContext)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions = 2

      named_operators = {
        {
          name = "bad_named_operator",
          units = "cm",
          value = {
            {
              translate = function()
                error("named callback boom")
              end
            }
          }
        }
      }

      shapes = {
        {
          name = "placeholder",
          material = "steel",
          geometry = {
            format = "stl",
            path = "placeholder.stl",
            units = "cm"
          }
        }
      }
    )",
                           InputFormat::Lua);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("translate"));
    EXPECT_THAT(err.what(), HasSubstr("named operator"));
    EXPECT_THAT(err.what(), HasSubstr("bad_named_operator"));
    EXPECT_THAT(err.what(), HasSubstr("operator 1"));
    EXPECT_THAT(err.what(), HasSubstr("named callback boom"));
  }
}

TEST(IOTest, readShapeSet_luaDifferentDimensions)
{
  auto shapeSet = readShapeSetFromString(R"(
    dimensions = 2
    shapes = {
      {
        name = "flat",
        material = "steel",
        geometry = {
          format = "stl",
          path = "flat.stl",
          dimensions = 3,
          units = "cm"
        }
      },
      {
        name = "sliced",
        material = "glass",
        geometry = {
          format = "stl",
          path = "sliced.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            { slice = { z = 0 } }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(2u, shapeSet.getShapes().size());
  EXPECT_EQ(Dimensions::Three, shapeSet.getShapes()[0].getGeometry().getInputDimensions());
  EXPECT_EQ(Dimensions::Three, shapeSet.getShapes()[0].getGeometry().getOutputDimensions());
  EXPECT_EQ(Dimensions::Three, shapeSet.getShapes()[1].getGeometry().getInputDimensions());
  EXPECT_EQ(Dimensions::Two, shapeSet.getShapes()[1].getGeometry().getOutputDimensions());
}

TEST(IOTest, readShapeSet_luaGeneratedOrdinaryTableValues)
{
  auto shapeSet = readShapeSetFromString(R"(
    local dim = 2
    local r = 4.0
    local z = 8.0
    local x = 1.0
    local y = 2.0

    dimensions = dim

    shapes = {
      {
        name = "part",
        material = "steel",
        geometry = {
          format = "stl",
          path = "part.stl",
          units = "cm",
          operators = {
            { translate = (dim == 2) and {r, z} or {x, y, z} }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());
  auto translation = dynamic_cast<const Translation*>(composite->getOperators()[0].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {4, 8, 0}));
}

TEST(IOTest, readShapeSet_lua2dOperatorCallbacks)
{
  // Vector-valued callbacks in a 2D deck return two components and are padded to three.
  auto shapeSet = readShapeSetFromString(R"(
    dimensions = 2
    shapes = {
      {
        name = "part",
        material = "steel",
        geometry = {
          format = "stl",
          path = "part.stl",
          units = "cm",
          operators = {
            { translate = function() return {4, 8} end },
            { scale = function() return {2.0, 3.0} end }
          }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(2u, composite->getOperators().size());

  auto translation = dynamic_cast<const Translation*>(composite->getOperators()[0].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {4, 8, 0}));

  auto scale = dynamic_cast<const Scale*>(composite->getOperators()[1].get());
  ASSERT_NE(scale, nullptr);
  EXPECT_DOUBLE_EQ(2.0, scale->getXFactor());
  EXPECT_DOUBLE_EQ(3.0, scale->getYFactor());
  EXPECT_DOUBLE_EQ(1.0, scale->getZFactor());
}

TEST(IOTest, readShapeSet_luaOperatorCallbacks)
{
  auto shapeSet = readLuaWithOnce(R"(
    local dim = 3

    dimensions = dim

    shapes = {
      {
        name = "callbacks",
        material = "steel",
        geometry = {
          format = "stl",
          path = "callbacks.stl",
          units = "cm",
          operators = {
            {
              rotate = once(45),
              axis = once({0, 1e-9, 0}),
              center = once(Vector.new(1, 2, 3))
            },
            { translate = once({4, 5, 6}) },
            {
              scale = once({2.0}),
              center = once({3, 4, 5})
            },
            {
              scale = once({1.5, 2.5, 3.5}),
              center = once({1, 1, 1})
            }
          }
        }
      },
      {
        name = "slice_callbacks",
        material = "glass",
        geometry = {
          format = "stl",
          path = "slice_callbacks.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            {
              slice = {
                origin = once({1, 2, 3}),
                normal = once({0, 0, 1}),
                up = once({0, 1, 0})
              }
            }
          }
        }
      }
    }
  )");

  ASSERT_EQ(2u, shapeSet.getShapes().size());
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(4u, composite->getOperators().size());

  auto rotation = dynamic_cast<const Rotation*>(composite->getOperators()[0].get());
  ASSERT_NE(rotation, nullptr);
  EXPECT_DOUBLE_EQ(45.0, rotation->getAngle());
  EXPECT_DOUBLE_EQ(1e-9, rotation->getAxis()[1]);
  EXPECT_THAT(rotation->getCenter(), AlmostEqPoint(Point3D {1, 2, 3}));

  auto translation = dynamic_cast<const Translation*>(composite->getOperators()[1].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {4, 5, 6}));

  auto uniformScale = dynamic_cast<const Scale*>(composite->getOperators()[2].get());
  ASSERT_NE(uniformScale, nullptr);
  EXPECT_DOUBLE_EQ(2.0, uniformScale->getXFactor());
  EXPECT_DOUBLE_EQ(2.0, uniformScale->getYFactor());
  EXPECT_DOUBLE_EQ(2.0, uniformScale->getZFactor());
  EXPECT_THAT(uniformScale->getCenter(), AlmostEqPoint(Point3D {3, 4, 5}));

  auto vectorScale = dynamic_cast<const Scale*>(composite->getOperators()[3].get());
  ASSERT_NE(vectorScale, nullptr);
  EXPECT_DOUBLE_EQ(1.5, vectorScale->getXFactor());
  EXPECT_DOUBLE_EQ(2.5, vectorScale->getYFactor());
  EXPECT_DOUBLE_EQ(3.5, vectorScale->getZFactor());
  EXPECT_THAT(vectorScale->getCenter(), AlmostEqPoint(Point3D {1, 1, 1}));

  auto sliceComposite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[1].getGeometry().getGeometryOperator());
  ASSERT_TRUE(sliceComposite);
  ASSERT_EQ(1u, sliceComposite->getOperators().size());
  auto slice = std::dynamic_pointer_cast<const SliceOperator>(sliceComposite->getOperators()[0]);
  ASSERT_TRUE(slice);
  EXPECT_THAT(slice->getOrigin(), AlmostEqPoint(Point3D {1, 2, 3}));
  EXPECT_THAT(slice->getNormal(), AlmostEqVector(Vector3D {0, 0, 1}));
  EXPECT_THAT(slice->getUp(), AlmostEqVector(Vector3D {0, 1, 0}));
}

TEST(IOTest, readShapeSet_luaStringOperatorCallbacks)
{
  auto shapeSet = readLuaWithOnce(R"(
    local target_units = "cm"
    local selected_operator = "shift"

    dimensions = 2

    named_operators = {
      {
        name = "shift",
        units = "cm",
        value = {
          { translate = once({1, 2}) }
        }
      }
    }

    shapes = {
      {
        name = "string_callbacks",
        material = "steel",
        geometry = {
          format = "stl",
          path = "string_callbacks.stl",
          start_units = "m",
          end_units = "cm",
          operators = {
            { convert_units_to = once(target_units) },
            { ref = once(selected_operator) }
          }
        }
      }
    }
  )");

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
    shapeSet.getShapes()[0].getGeometry().getGeometryOperator());
  ASSERT_TRUE(composite);
  ASSERT_EQ(2u, composite->getOperators().size());

  auto converter = std::dynamic_pointer_cast<const UnitConverter>(composite->getOperators()[0]);
  ASSERT_TRUE(converter);
  EXPECT_EQ(LengthUnit::m, converter->getStartProperties().units);
  EXPECT_EQ(LengthUnit::cm, converter->getEndProperties().units);

  auto referenced = std::dynamic_pointer_cast<const CompositeOperator>(composite->getOperators()[1]);
  ASSERT_TRUE(referenced);
  ASSERT_EQ(1u, referenced->getOperators().size());
  auto translation = std::dynamic_pointer_cast<const Translation>(referenced->getOperators()[0]);
  ASSERT_TRUE(translation);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {1, 2, 0}));
}

TEST(IOTest, readShapeSet_luaStringOperatorCallbackErrorsIncludeContext)
{
  struct FailureCase
  {
    const char* field;
    const char* returnExpression;
    const char* expectedMessage;
  };
  const std::array<FailureCase, 5> cases {{
    {"convert_units_to", "{}", "function call"},
    {"convert_units_to", "\"parsec\"", "Unrecognized units"},
    {"ref", "{}", "function call"},
    {"ref", "\"missing_operator\"", "No operator named"},
    {"ref", "\"shift3d\"", "Operator 'shift3d' requires 3D input but the geometry is 2D"},
  }};

  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(testCase.expectedMessage);
    try
    {
      readShapeSetFromString(
        makeLuaStringOperatorCallbackInput(testCase.field, testCase.returnExpression),
        InputFormat::Lua);
      FAIL() << "Should have thrown";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(testCase.field, err.getErrors()[0].path.baseName());
      EXPECT_THAT(err.what(), HasSubstr(std::string {"callback for '"} + testCase.field + "'"));
      EXPECT_THAT(err.what(), HasSubstr("string_callback"));
      EXPECT_THAT(err.what(), HasSubstr("operator 1"));
      EXPECT_THAT(err.what(), HasSubstr(testCase.expectedMessage));
    }
  }
}

TEST(IOTest, readShapeSet_luaPerpendicularSliceCallbacks)
{
  auto shapeSet = readLuaWithOnce(R"(
    dimensions = 2

    shapes = {
      {
        name = "x_slice",
        material = "steel",
        geometry = {
          format = "stl",
          path = "x_slice.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            {
              slice = {
                x = once(10),
                origin = once({10, 2, 3}),
                normal = once({-2, 0, 0}),
                up = once({0, 1, 0})
              }
            }
          }
        }
      },
      {
        name = "y_slice",
        material = "steel",
        geometry = {
          format = "stl",
          path = "y_slice.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            { slice = { y = once(20) } }
          }
        }
      },
      {
        name = "z_slice",
        material = "steel",
        geometry = {
          format = "stl",
          path = "z_slice.stl",
          start_dimensions = 3,
          dimensions = 2,
          units = "cm",
          operators = {
            { slice = { z = once(30) } }
          }
        }
      }
    }
  )");

  const std::array<Point3D, 3> expectedOrigins {{{10, 2, 3}, {0, 20, 0}, {0, 0, 30}}};
  const std::array<Vector3D, 3> expectedNormals {{{-2, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  const std::array<Vector3D, 3> expectedUp {{{0, 1, 0}, {1, 0, 0}, {0, 1, 0}}};

  ASSERT_EQ(3u, shapeSet.getShapes().size());
  for(std::size_t i = 0; i < shapeSet.getShapes().size(); ++i)
  {
    SCOPED_TRACE(i);
    auto composite = std::dynamic_pointer_cast<const CompositeOperator>(
      shapeSet.getShapes()[i].getGeometry().getGeometryOperator());
    ASSERT_TRUE(composite);
    ASSERT_EQ(1u, composite->getOperators().size());
    auto slice = std::dynamic_pointer_cast<const SliceOperator>(composite->getOperators()[0]);
    ASSERT_TRUE(slice);
    EXPECT_THAT(slice->getOrigin(), AlmostEqPoint(expectedOrigins[i]));
    EXPECT_THAT(slice->getNormal(), AlmostEqVector(expectedNormals[i]));
    EXPECT_THAT(slice->getUp(), AlmostEqVector(expectedUp[i]));
  }
}

TEST(IOTest, readShapeSet_luaSliceAllowsRoundoff)
{
  for(const auto* fields : {"x = function() return 0.1 + 0.2 end, origin = {0.3, 0, 0}",
                            "x = 0.3, origin = function() return {0.1 + 0.2, 0, 0} end"})
  {
    SCOPED_TRACE(fields);
    EXPECT_NO_THROW(readShapeSetFromString(makeLuaSliceCallbackInput(fields), InputFormat::Lua));
  }
}

TEST(IOTest, readShapeSet_luaPerpendicularSliceCallbackWrongTypeIncludesContext)
{
  for(const char* axis : {"x", "y", "z"})
  {
    SCOPED_TRACE(axis);
    const auto sliceFields = std::string {axis} + " = function() return {1} end";
    try
    {
      readShapeSetFromString(makeLuaSliceCallbackInput(sliceFields), InputFormat::Lua);
      FAIL() << "Should have thrown";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(axis, err.getErrors()[0].path.baseName());
      EXPECT_EQ("slice", err.getErrors()[0].path.parent().baseName());
      EXPECT_THAT(err.what(), HasSubstr(std::string {"callback for '"} + axis + "'"));
      EXPECT_THAT(err.what(), HasSubstr("slice_callback"));
      EXPECT_THAT(err.what(), HasSubstr("operator 1"));
    }
  }
}

TEST(IOTest, readShapeSet_luaPerpendicularSliceCallbacksAreValidated)
{
  struct ValidationCase
  {
    const char* field;
    const char* sliceFields;
    const char* expectedMessage;
  };
  const std::array<ValidationCase, 5> cases {{
    {"x", "x = function() return 10 end, origin = {20, 0, 0}", "slice plane"},
    {"normal", "x = 10, normal = function() return {0, 1e-9, 0} end", "Invalid normal"},
    {"origin",
     "x = function() return 10 end, origin = function() return {20, 0, 0} end",
     "slice plane"},
    {"normal",
     "x = function() return 10 end, normal = function() return {1, 2, 3} end",
     "Invalid normal"},
    {"up", "x = function() return 10 end, up = function() return {1, 0, 0} end", "perpendicular"},
  }};

  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(testCase.field);
    try
    {
      readShapeSetFromString(makeLuaSliceCallbackInput(testCase.sliceFields), InputFormat::Lua);
      FAIL() << "Should have thrown";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(testCase.field, err.getErrors()[0].path.baseName());
      EXPECT_THAT(err.what(), HasSubstr(std::string {"callback for '"} + testCase.field + "'"));
      EXPECT_THAT(err.what(), HasSubstr("shape 'slice_callback'"));
      EXPECT_THAT(err.what(), HasSubstr("operator 1"));
      EXPECT_THAT(err.what(), HasSubstr(testCase.expectedMessage));
    }
  }
}

TEST(IOTest, readShapeSet_luaArbitrarySliceCallbackValidationErrorsIncludeContext)
{
  struct ValidationCase
  {
    const char* field;
    const char* sliceFields;
    const char* expectedMessage;
  };
  const std::array<ValidationCase, 4> cases {{
    {"up", "origin = {0, 0, 0}, normal = {1, 0, 0}, up = function() return {0, 0, 0} end", "zero"},
    {"up",
     "origin = {0, 0, 0}, normal = {1, 0, 0}, up = function() return {1e-12, 0, 0} end",
     "perpendicular"},
    {"normal",
     "origin = {0, 0, 0}, "
     "normal = function() return {0, 0, 0} end, "
     "up = {0, 1, 0}",
     "zero"},
    {"up",
     "origin = {0, 0, 0}, "
     "normal = {1, 0, 0}, "
     "up = function() return {1, 0, 0} end",
     "perpendicular"},
  }};

  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(testCase.field);
    try
    {
      readShapeSetFromString(makeLuaSliceCallbackInput(testCase.sliceFields), InputFormat::Lua);
      FAIL() << "Should have thrown";
    }
    catch(const KleeError& err)
    {
      ASSERT_EQ(1u, err.getErrors().size());
      EXPECT_EQ(testCase.field, err.getErrors()[0].path.baseName());
      EXPECT_THAT(err.what(), HasSubstr(std::string {"callback for '"} + testCase.field + "'"));
      EXPECT_THAT(err.what(), HasSubstr("shape 'slice_callback'"));
      EXPECT_THAT(err.what(), HasSubstr("operator 1"));
      EXPECT_THAT(err.what(), HasSubstr(testCase.expectedMessage));
    }
  }
}

TEST(IOTest, readShapeSet_luaRotationCallbacksAreValidated)
{
  struct ValidationCase
  {
    const char* fields;
    const char* field;
    const char* expectedMessage;
  };
  const std::array<ValidationCase, 6> cases {{
    {"rotate = 45, axis = function() return {0, 1e-30, 0} end", "axis", "zero"},
    {"rotate = 45, axis = function() return {0, math.huge, 0} end", "axis", "finite"},
    {"rotate = function() return {45} end, axis = {0, 0, 1}", "rotate", "function call"},
    {"rotate = 45, axis = function() return {0, 1} end", "axis", "Wrong size"},
    {"rotate = 45, axis = {0, 0, 1}, center = function() return {1, 2} end", "center", "Wrong size"},
    {"rotate = 45, axis = function() return {0, 0, 0} end", "axis", "zero"},
  }};

  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(testCase.expectedMessage);
    try
    {
      readShapeSetFromString(makeLuaRotationCallbackInput(testCase.fields), InputFormat::Lua);
      FAIL() << "Should have thrown";
    }
    catch(const KleeError& err)
    {
      EXPECT_THAT(err.what(), HasSubstr(std::string {"callback for '"} + testCase.field + "'"));
      EXPECT_THAT(err.what(), HasSubstr("rotation_callback"));
      EXPECT_THAT(err.what(), HasSubstr("operator 1"));
      EXPECT_THAT(err.what(), HasSubstr(testCase.expectedMessage));
    }
  }
}

TEST(IOTest, readShapeSet_luaCallbackErrorIncludesContext)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions = 2
      shapes = {
        {
          name = "bad_shape",
          material = "steel",
          geometry = {
            format = "stl",
            path = "bad.stl",
            units = "cm",
            operators = {
              {
                translate = function()
                  error("callback boom")
                end
              }
            }
          }
        }
      }
    )",
                           InputFormat::Lua);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    // The operator is identified by its Lua table key, which is 1-based
    EXPECT_THAT(err.what(),
                HasSubstr("Error evaluating callback for 'translate' in shape 'bad_shape' "
                          "operator 1"));
    EXPECT_THAT(err.what(), HasSubstr("callback boom"));
    EXPECT_THAT(err.what(), Not(HasSubstr("StackTrace")));
  }
}

TEST(IOTest, readShapeSet_luaCallbackWrongVectorDimensionIncludesContext)
{
  const char* fields[] = {"translate", "scale"};
  for(const auto* field : fields)
  {
    for(int dims : {2, 3})
    {
      SCOPED_TRACE(field);
      SCOPED_TRACE(dims);
      std::ostringstream input;
      input << "dimensions = " << dims << R"(
        shapes = {
          {
            name = "wrong_dim",
            material = "steel",
            geometry = {
              format = "stl",
              path = "wrong_dim.stl",
              units = "cm",
              operators = {
                { )"
            << field << " = function() return " << (dims == 2 ? "{1, 2, 3}" : "{1, 2}") << R"( end }
              }
            }
          }
        }
      )";
      try
      {
        readShapeSetFromString(input.str(), InputFormat::Lua);
        FAIL() << "Should have thrown";
      }
      catch(const KleeError& err)
      {
        ASSERT_EQ(1u, err.getErrors().size());
        EXPECT_EQ(field, err.getErrors()[0].path.baseName());
        EXPECT_EQ("1", err.getErrors()[0].path.parent().baseName());
        EXPECT_THAT(err.what(), HasSubstr(std::string {"callback for '"} + field + "'"));
        EXPECT_THAT(err.what(), HasSubstr("shape 'wrong_dim' operator 1"));
        EXPECT_THAT(err.what(), HasSubstr(std::string {"Wrong size for "} + field + "."));
        EXPECT_THAT(err.what(), HasSubstr(dims == 2 ? "Expected 2. Got 3." : "Expected 3. Got 2."));
      }
    }
  }
}

TEST(IOTest, readShapeSet_luaFunctionValueWrongTypeOutsideCallbackFields)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions = 2
      shapes = {
        {
          name = "bad_units",
          material = "steel",
          geometry = {
            format = "stl",
            path = "part.stl",
            units = function() return "cm" end
          }
        }
      }
    )",
                           InputFormat::Lua);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    EXPECT_THAT(err.what(), HasSubstr("units"));
    EXPECT_THAT(err.what(), HasSubstr("wrong type"));
  }
}

TEST(IOTest, readShapeSet_luaUnexpectedGlobalDiagnostic)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions = 2
      unexpected_global = {
        nested_value = 42
      }
      shapes = {}
    )",
                           InputFormat::Lua);
    FAIL() << "Should have thrown";
  }
  catch(const KleeError& err)
  {
    ASSERT_EQ(1u, err.getErrors().size());
    EXPECT_EQ(axom::Path {"unexpected_global"}, err.getErrors()[0].path);
    EXPECT_THAT(err.what(), HasSubstr("unexpected_global"));
  }
}

TEST(IOTest, readShapeSet_luaNestedUnexpectedFieldsMatchYamlValidation)
{
  auto shapeSet = readShapeSetFromString(R"(
    dimensions = 2
    shapes = {
      {
        name = "wheel",
        material = "steel",
        extra_shape_value = true,
        geometry = {
          format = "stl",
          path = "wheel.stl",
          extra_geometry_table = {
            nested_value = 42
          }
        }
      }
    }
  )",
                                         InputFormat::Lua);

  ASSERT_EQ(1u, shapeSet.getShapes().size());
  EXPECT_EQ("wheel", shapeSet.getShapes()[0].getName());
}
#endif

TEST(IOTest, readShapeSet_shapeWithReplacesAndDoesNotReplaceLists)
{
  auto input = R"(
      dimensions: 2
      shapes:
        - name: wheel
          material: steel
          replaces: [mat1, mat2]
          does_not_replace: [mat1, mat2]
          geometry:
            format: test_format
            path: path/to/file.format
  )";
  try
  {
    readShapeSetFromString(input);
  }
  catch(const KleeError& error)
  {
    EXPECT_THAT(error.getErrors(), Contains(Truly([](const inlet::VerificationError& err) {
                  return err.path == axom::Path {"shapes/_inlet_collection/0"} &&
                    err.messageContains("replaces") && err.messageContains("does_not_replace");
                })));
  }
}

TEST(IOTest, readShapeSet_geometryOperators)
{
  auto shapeSet = readShapeSetFromString(R"(
      dimensions: 2
      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
            path: path/to/file.format
            units: m
            operators:
              - rotate: 90
              - translate: [10, 20]
    )");
  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());
  auto& shape = shapes[0];
  auto& geometryOperator = shape.getGeometry().getGeometryOperator();
  ASSERT_TRUE(geometryOperator);
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometryOperator);
  ASSERT_TRUE(composite);

  EXPECT_EQ(2u, composite->getOperators().size());

  auto rotation = dynamic_cast<const Rotation*>(composite->getOperators()[0].get());
  ASSERT_NE(rotation, nullptr);
  EXPECT_EQ(rotation->getAngle(), 90);

  auto translation = dynamic_cast<const Translation*>(composite->getOperators()[1].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {10, 20, 0}));
  EXPECT_EQ(LengthUnit::m, translation->getEndProperties().units);
  EXPECT_EQ(shapeSet.getDimensions(), translation->getEndProperties().dimensions);
}

TEST(IOTest, readShapeSet_geometryOperators_scaleWithCenter)
{
  auto shapeSet = readShapeSetFromString(R"(
      dimensions: 2
      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
            path: path/to/file.format
            units: m
            operators:
              - scale: [1.5]
                center: [10, 20]
    )");
  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());
  auto& geometryOperator = shapes[0].getGeometry().getGeometryOperator();
  ASSERT_TRUE(geometryOperator);

  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometryOperator);
  ASSERT_TRUE(composite);
  ASSERT_EQ(1u, composite->getOperators().size());

  auto scale = dynamic_cast<const Scale*>(composite->getOperators()[0].get());
  ASSERT_NE(scale, nullptr);
  EXPECT_DOUBLE_EQ(1.5, scale->getXFactor());
  EXPECT_DOUBLE_EQ(1.5, scale->getYFactor());
  EXPECT_DOUBLE_EQ(1.5, scale->getZFactor());
  EXPECT_THAT(scale->getCenter(), AlmostEqPoint(Point3D {10, 20, 0}));
}

TEST(IOTest, readShapeSet_geometryOperatorsWithoutUnits)
{
  try
  {
    readShapeSetFromString(R"(
      dimensions: 2
      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
            path: path/to/file.format
            operators:
              - rotate: 90
              - translate: [10, 20]
    )");
    FAIL() << "Expected a failure";
  }
  catch(const KleeError& ex)
  {
    EXPECT_THAT(ex.what(), HasSubstr("operator"));
    EXPECT_THAT(ex.what(), HasSubstr("units"));
  }
}

TEST(IOTest, readShapeSet_geometryOperatorsWithUnits)
{
  auto shapeSet = readShapeSetFromString(R"(
      dimensions: 2
      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
            path: path/to/file.format
            units: mm
            operators:
              - rotate: 90
              - translate: [10, 20]
    )");
  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());

  auto& geometryOperator = shapes[0].getGeometry().getGeometryOperator();
  ASSERT_TRUE(geometryOperator);

  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometryOperator);
  ASSERT_TRUE(composite);

  EXPECT_EQ(2u, composite->getOperators().size());
  auto translation = dynamic_cast<const Translation*>(composite->getOperators()[1].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {10, 20, 0}));
}

TEST(IOTest, readShapeSet_differentDimensions)
{
  auto shapeSet = readShapeSetFromString(R"(
      dimensions: 2
      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
            path: path/to/file.format
            units: cm
            start_dimensions: 3
            operators:
              - slice:
                 x: 10
    )");
  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());
  auto& shape = shapes[0];
  auto& geometry = shape.getGeometry();
  TransformableGeometryProperties expectedStartProperties {Dimensions::Three, LengthUnit::cm};
  TransformableGeometryProperties expectedEndProperties {Dimensions::Two, LengthUnit::cm};
  EXPECT_EQ(expectedStartProperties, geometry.getStartProperties());
  EXPECT_EQ(expectedEndProperties, geometry.getEndProperties());
  EXPECT_EQ(shapeSet.getDimensions(), geometry.getEndProperties().dimensions);
  auto& geometryOperator = geometry.getGeometryOperator();
  ASSERT_TRUE(geometryOperator);
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometryOperator);
  ASSERT_TRUE(composite);
  EXPECT_EQ(1u, composite->getOperators().size());
  auto slice = std::dynamic_pointer_cast<const SliceOperator>(composite->getOperators()[0]);
  EXPECT_TRUE(slice);
}

TEST(IOTest, readShapeSet_explicitDimensions)
{
  // let's start w/ a global dimension of 2
  {
    auto shapeSet = readShapeSetFromString(R"(
      dimensions: 2
      shapes:
        - name: no_explicit_dims
          material: mat0
          geometry:
            format: test_format
            path: path/to/file0.format
            units: cm
        - name: explicit_dims_same_as_global
          material: mat1
          geometry:
            format: test_format
            path: path/to/file1.format
            units: cm
            dimensions: 2
        - name: explicit_dims_different_from_global
          material: mat2
          geometry:
            format: test_format
            path: path/to/file2.format
            units: cm
            dimensions: 3
        - name: explicit_dims_with_start_dim
          material: mat3
          geometry:
            format: test_format
            path: path/to/file3.format
            units: cm
            start_dimensions: 3
            dimensions: 2
            operators:
              - slice:
                 x: 10
    )");

    auto& shapes = shapeSet.getShapes();
    ASSERT_EQ(4u, shapes.size());

    const Dimensions exp_global_dims {Dimensions::Two};
    EXPECT_EQ(shapeSet.getDimensions(), exp_global_dims);

    // no_explicit_dims -- should be same as global dims
    {
      auto& geometry = shapes[0].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Two};
      const Dimensions exp_end_dims {Dimensions::Two};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
      EXPECT_EQ(geometry.getOutputDimensions(), exp_global_dims);
    }

    // explicit_dims_same_as_global -- should be same as global dims
    {
      auto& geometry = shapes[1].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Two};
      const Dimensions exp_end_dims {Dimensions::Two};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
    }

    // explicit_dims_different_from_global -- differs from global dims
    {
      auto& geometry = shapes[2].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Three};
      const Dimensions exp_end_dims {Dimensions::Three};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
    }

    // explicit_dims_with_start_dim -- changes dimension
    {
      auto& geometry = shapes[3].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Three};
      const Dimensions exp_end_dims {Dimensions::Two};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
    }
  }

  // next, we'll test a global dimension of 3
  {
    auto shapeSet = readShapeSetFromString(R"(
      dimensions: 3
      shapes:
        - name: no_explicit_dims
          material: mat0
          geometry:
            format: test_format
            path: path/to/file0.format
            units: cm
        - name: explicit_dims_same_as_global
          material: mat1
          geometry:
            format: test_format
            path: path/to/file1.format
            units: cm
            dimensions: 3
        - name: explicit_dims_different_from_global
          material: mat2
          geometry:
            format: test_format
            path: path/to/file2.format
            units: cm
            dimensions: 2
        - name: explicit_dims_with_start_dim
          material: mat3
          geometry:
            format: test_format
            path: path/to/file3.format
            units: cm
            start_dimensions: 3
            dimensions: 2
            operators:
              - slice:
                 x: 10
    )");

    auto& shapes = shapeSet.getShapes();
    ASSERT_EQ(4u, shapes.size());

    const Dimensions exp_global_dims {Dimensions::Three};
    EXPECT_EQ(shapeSet.getDimensions(), exp_global_dims);

    // no_explicit_dims -- should be same as global dims
    {
      auto& geometry = shapes[0].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Three};
      const Dimensions exp_end_dims {Dimensions::Three};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
      EXPECT_EQ(geometry.getOutputDimensions(), exp_global_dims);
    }

    // explicit_dims_same_as_global -- should be same as global dims
    {
      auto& geometry = shapes[1].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Three};
      const Dimensions exp_end_dims {Dimensions::Three};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
    }

    // explicit_dims_different_from_global -- differs from global dims
    {
      auto& geometry = shapes[2].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Two};
      const Dimensions exp_end_dims {Dimensions::Two};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
    }

    // explicit_dims_with_start_dim -- changes dimension
    {
      auto& geometry = shapes[3].getGeometry();
      const Dimensions exp_start_dims {Dimensions::Three};
      const Dimensions exp_end_dims {Dimensions::Two};
      EXPECT_EQ(exp_start_dims, geometry.getInputDimensions());
      EXPECT_EQ(exp_end_dims, geometry.getOutputDimensions());
    }
  }
}

TEST(IOTest, readShapeSet_wrongEndDimensions)
{
  try
  {
    readShapeSetFromString(R"(
        dimensions: 3
        shapes:
          - name: wheel
            material: steel
            geometry:
              format: test_format
              path: path/to/file.format
              start_dimensions: 2
      )");
    FAIL() << "Expected an error";
  }
  catch(const KleeError& ex)
  {
    EXPECT_THAT(ex.what(), HasSubstr("dimensions"));
  }
}

TEST(IOTest, readShapeSet_namedOperatorWithoutOperations)
{
  struct Deck
  {
    const char* text;
    InputFormat format;
  };
  const std::vector<Deck> decks {
    {R"(
      dimensions: 2
      shapes: []
      named_operators:
        - name: nothing
          units: m
          value: []
    )",
     InputFormat::YAML},
    {R"(
      dimensions: 2
      shapes: []
      named_operators:
        - name: nothing
          units: m
    )",
     InputFormat::YAML},
#ifdef AXOM_USE_LUA
    {R"(
      dimensions = 2
      shapes = {}
      named_operators = { { name = "nothing", units = "m", value = {} } }
    )",
     InputFormat::Lua},
#endif
  };

  for(const auto& deck : decks)
  {
    SCOPED_TRACE(deck.text);
    try
    {
      readShapeSetFromString(deck.text, deck.format);
      FAIL() << "Expected KleeError";
    }
    catch(const KleeError& err)
    {
      EXPECT_THAT(err.what(), HasSubstr("Named operator 'nothing' has no operations"));
    }
  }
}

TEST(IOTest, readShapeSet_namedGeometryOperators)
{
  auto shapeSet = readShapeSetFromString(R"(
      dimensions: 2

      shapes:
        - name: wheel
          material: steel
          geometry:
            format: test_format
            path: path/to/file.format
            units: m
            operators:
              - ref: my_operation

      named_operators:
        - name: my_operation
          units: m
          value:
            - rotate: 90
            - translate: [10, 20]
    )");
  auto& shapes = shapeSet.getShapes();
  ASSERT_EQ(1u, shapes.size());
  auto& shape = shapes[0];
  auto& geometryOperator = shape.getGeometry().getGeometryOperator();
  ASSERT_TRUE(geometryOperator);
  auto composite = std::dynamic_pointer_cast<const CompositeOperator>(geometryOperator);
  ASSERT_TRUE(composite);
  EXPECT_EQ(1u, composite->getOperators().size());
  auto referenced = dynamic_cast<const CompositeOperator*>(composite->getOperators()[0].get());
  EXPECT_EQ(2u, referenced->getOperators().size());
  auto translation = dynamic_cast<const Translation*>(referenced->getOperators()[1].get());
  ASSERT_NE(translation, nullptr);
  EXPECT_THAT(translation->getOffset(), AlmostEqVector(Vector3D {10, 20, 0}));
}

int main(int argc, char* argv[])
{
  ::testing::InitGoogleTest(&argc, argv);
  axom::slic::SimpleLogger logger;
  int result = RUN_ALL_TESTS();
  return result;
}
