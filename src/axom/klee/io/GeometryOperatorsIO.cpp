// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "GeometryOperatorsIO.hpp"
#include "IOUtil.hpp"

#include "axom/core/utilities/StringUtilities.hpp"
#include "axom/klee/Geometry.hpp"
#include "axom/klee/GeometryOperators.hpp"
#include "axom/klee/KleeError.hpp"
#include "axom/primal/constants.hpp"

#include "axom/fmt.hpp"

#include <cmath>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace axom::klee::internal
{
namespace
{
using OpPtr = CompositeOperator::OpPtr;
using primal::Point3D;
using primal::Vector3D;
using FieldSet = std::set<std::string>;

std::string childName(const inlet::Container& container, const std::string& name)
{
  std::string result = axom::utilities::string::removePrefix(container.name(), name);
  if(axom::utilities::string::startsWith(result, '/'))
  {
    result = result.substr(1);
  }
  return result;
}

/// Return whether the input supplied a callback for this field.
bool hasCallback(const inlet::Container& container, char const* fieldName)
{
  return container.contains(fieldName) && container[fieldName].type() == inlet::InletType::Function;
}

/// Return the field's full input path.
Path fieldPath(const inlet::Container& container, char const* fieldName)
{
  return Path::join({Path {container.name()}, Path {std::string {fieldName}}});
}

/**
 * Prefix callback errors with the field, operator, and owning shape or named operator.
 * Leave messages for concrete values unchanged.
 */
KleeError fieldError(const inlet::Container& container,
                     char const* fieldName,
                     const std::string& ownerLabel,
                     const std::string& message)
{
  const auto pathToField = fieldPath(container, fieldName);
  if(!hasCallback(container, fieldName))
  {
    return KleeError({pathToField, message});
  }

  const Path path {container.name()};
  // Slice fields live one level below their operator.
  const auto operatorIndex = path.baseName() == "slice" ? path.parent().baseName() : path.baseName();
  const auto operatorLabel = operatorIndex.empty() ? std::string {"operator at "} + container.name()
                                                   : std::string {"operator "} + operatorIndex;
  const auto owner = ownerLabel.empty() ? operatorLabel : ownerLabel + " " + operatorLabel;
  return KleeError(
    {pathToField,
     axom::fmt::format("Error evaluating callback for '{}' in {}: {}", fieldName, owner, message)});
}

/// Read either form, adding the field path and owner to callback failures.
template <typename Result>
Result evaluateField(const inlet::Container& container,
                     char const* fieldName,
                     const std::string& ownerLabel)
{
  try
  {
    return container[fieldName].evaluate<Result>();
  }
  catch(const KleeError& ex)
  {
    throw fieldError(container, fieldName, ownerLabel, ex.what());
  }
}

/// Throw KleeError if the vector does not have \a expectedDims components.
void checkVectorSize(const std::vector<double>& values,
                     const inlet::Container& container,
                     char const* fieldName,
                     Dimensions expectedDims,
                     const std::string& ownerLabel)
{
  auto actualSize = values.size();
  auto expectedSize = static_cast<std::size_t>(expectedDims);
  if(actualSize != expectedSize)
  {
    throw fieldError(
      container,
      fieldName,
      ownerLabel,
      fmt::format("Wrong size for {}. Expected {}. Got {}.", fieldName, expectedSize, actualSize));
  }
}

/// Read a point or vector and check its dimension before converting to \a T.
template <typename T>
T readArrayAs(const inlet::Container& parent,
              char const* fieldName,
              Dimensions expectedDims,
              const std::string& ownerLabel)
{
  auto values = evaluateField<std::vector<double>>(parent, fieldName, ownerLabel);
  checkVectorSize(values, parent, fieldName, expectedDims, ownerLabel);
  return T {values.data(), static_cast<int>(expectedDims)};
}

/// Read a point or vector, or return \a defaultValue if neither form is present.
template <typename T>
T readArrayAs(const inlet::Container& parent,
              char const* fieldName,
              Dimensions expectedDims,
              const T& defaultValue,
              const std::string& ownerLabel)
{
  if(parent.contains(fieldName))
  {
    return readArrayAs<T>(parent, fieldName, expectedDims, ownerLabel);
  }
  return defaultValue;
}

/// Match Vector::unitVector()'s lower bound and reject non-finite lengths.
bool canNormalize(const Vector3D& direction)
{
  const double lengthSquared = direction.squared_norm();
  return std::isfinite(lengthSquared) && lengthSquared >= primal::PRIMAL_TINY;
}

/// Get the names of all the children in the given container.
FieldSet getChildNames(const inlet::Container& container)
{
  FieldSet allChildren;

  std::vector<std::string> unexpectedNames = container.unexpectedNames();
  allChildren.insert(unexpectedNames.begin(), unexpectedNames.end());

  for(auto& child : container.getChildContainers())
  {
    if(child.second->exists())
    {
      allChildren.insert(childName(container, child.first));
    }
  }

  for(auto& child : container.getChildFields())
  {
    if(child.second->exists())
    {
      allChildren.insert(childName(container, child.first));
    }
  }

  return allChildren;
}

/**
 * Verify that a Container has the correct fields.
 *
 * While Inlet can do a lot of the verification, there are some situations
 * where we need some extra manual checks. For example, operators can look like this:
 *
 * \code{.yaml}
 *
 * operators:
 *   - translate: [10, 20, 30]
 *   - rotate: 90
 *     center: [1, 2, 3]
 *     axis: [4, 5, 6]
 *
 * \endcode
 *
 * In the above, "translate", "rotate", "center", and "axis" are all valid
 * entries, but not in arbitrary combinations. You can't specify both
 * "translate" and "axis", for example, or "translate" and "rotate" within
 * the same entry.
 *
 * This function can be used to handle cases like the above.
 *
 * \param containerToTest the Container to test
 * \param name the name of the container. This must be one of its fields.
 * \param additionalRequiredFields any additional required fields
 * \param optionalFields any additional optional fields
 * \throws KleeError if a required field is missing or an unexpected field is present
 */
void verifyObjectFields(const inlet::Container& containerToTest,
                        const std::string& name,
                        const FieldSet& additionalRequiredFields,
                        const FieldSet& optionalFields)
{
  FieldSet requiredFields {additionalRequiredFields};
  requiredFields.insert(name);

  for(auto& requiredField : requiredFields)
  {
    if(!containerToTest.contains(requiredField))
    {
      throw KleeError(
        {containerToTest.name(),
         axom::fmt::format("Missing required parameter '{}' for operator '{}'", requiredField, name)});
    }
  }

  for(auto& child : getChildNames(containerToTest))
  {
    if(requiredFields.find(child) != requiredFields.end())
    {
      continue;
    }
    if(optionalFields.find(child) != optionalFields.end())
    {
      continue;
    }

    throw KleeError({containerToTest.name(),
                     axom::fmt::format("Unexpected parameter '{}' for operator '{}'", child, name)});
  }
}

/**
 * Parse a "translate" operator.
 *
 * \param opContainer the Container from which to read the operator
 * \param startProperties the properties prior to this operator
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the operator fields or vector dimensions are invalid
 */
OpPtr parseTranslate(const inlet::Container& opContainer,
                     const TransformableGeometryProperties& startProperties,
                     const std::string& ownerLabel)
{
  verifyObjectFields(opContainer, "translate", {}, {});
  return std::make_shared<Translation>(
    readArrayAs<Vector3D>(opContainer, "translate", startProperties.dimensions, ownerLabel),
    startProperties);
}

/**
 * Parse a "rotate" operator.
 *
 * \param opContainer the Container from which to read the operator
 * \param startProperties the properties prior to this operator
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the rotation is invalid for the start dimensions or operator fields
 */
OpPtr parseRotate(const inlet::Container& opContainer,
                  const TransformableGeometryProperties& startProperties,
                  const std::string& ownerLabel)
{
  const auto dims = startProperties.dimensions;
  Vector3D axis {0, 0, 1};
  if(dims == Dimensions::Three)
  {
    verifyObjectFields(opContainer, "rotate", {"axis"}, {"center"});
    axis = readArrayAs<Vector3D>(opContainer, "axis", dims, ownerLabel);
    if(!canNormalize(axis))
    {
      throw fieldError(
        opContainer,
        "axis",
        ownerLabel,
        "The 'axis' vector is zero, too small to normalize or has non-finite length");
    }
  }
  else if(dims == Dimensions::Two)
  {
    verifyObjectFields(opContainer, "rotate", {}, {"center"});
  }
  else
  {
    throw KleeError({opContainer.name(), "Rotations can only be applied to 2D or 3D shapes"});
  }

  const auto angle = evaluateField<double>(opContainer, "rotate", ownerLabel);
  const auto center =
    readArrayAs<Point3D>(opContainer, "center", dims, Point3D {0, 0, 0}, ownerLabel);
  return std::make_shared<Rotation>(angle, center, axis, startProperties);
}

/**
 * Make a slice, ensuring all the values are valid.
 *
 * \param origin the origin of the coordinate system
 * \param normal a vector normal to the plane
 * \param up a vector which defines the positive Y direction
 * \param startProperties the properties before the slice
 * \param sliceContainer the Inlet container describing the slice
 * \param ownerLabel a description of the owning shape or named operator
 * \param planeNormal required direction for an axis-aligned slice, if any
 * \return the created operator
 * \throws KleeError if any value is invalid
 */
OpPtr makeCheckedSlice(Point3D origin,
                       Vector3D normal,
                       Vector3D up,
                       const TransformableGeometryProperties& startProperties,
                       const inlet::Container& sliceContainer,
                       const std::string& ownerLabel,
                       const Vector3D* planeNormal = nullptr)
{
  // Keep the slice path for literal inputs and identify the field for callback failures.
  const auto sliceError = [&](const char* field, const std::string& message) {
    if(hasCallback(sliceContainer, field))
    {
      return fieldError(sliceContainer, field, ownerLabel, message);
    }
    return KleeError({sliceContainer.name(), message});
  };

  if(!canNormalize(normal))
  {
    throw sliceError(
      "normal",
      "The 'normal' vector is zero, too small to normalize or has non-finite length");
  }
  if(!canNormalize(up))
  {
    throw sliceError("up",
                     "The 'up' vector is zero, too small to normalize or has non-finite length");
  }

  // Test directions independently of the lengths supplied in the deck.
  const auto unitNormal = normal.unitVector();
  if(planeNormal && !Vector3D::cross_product(unitNormal, *planeNormal).is_zero())
  {
    throw fieldError(sliceContainer, "normal", ownerLabel, "Invalid normal for the slice plane");
  }
  if(!utilities::isNearlyEqual(unitNormal.dot(up.unitVector()), 0.))
  {
    const char* field = hasCallback(sliceContainer, "up") ? "up" : "normal";
    throw sliceError(field, "The 'normal' and 'up' vectors must be perpendicular");
  }
  return std::make_shared<SliceOperator>(origin, normal, up, startProperties);
}

/**
 * Get the origin to use for a perpendicular slice.
 *
 * \param sliceContainer the Container describing the slice
 * \param planeName the name of the plane ("x", "y", or "z")
 * \param defaultNormal the default normal vector
 * \param ownerLabel description of the owning shape or named operator
 * \return the point to use as the origin
 * \throws KleeError if the specified origin is not on the slice plane
 */
primal::Point3D getPerpendicularSliceOrigin(const inlet::Container& sliceContainer,
                                            char const* planeName,
                                            const primal::Vector3D& defaultNormal,
                                            const std::string& ownerLabel)
{
  const double axisIntercept = evaluateField<double>(sliceContainer, planeName, ownerLabel);

  primal::Point3D defaultOrigin;
  int nonZeroIndex = -1;
  for(int i = 0; i < 3; ++i)
  {
    defaultOrigin[i] = axisIntercept * defaultNormal[i];
    if(!utilities::isNearlyEqual(defaultNormal[i], 0.0))
    {
      nonZeroIndex = i;
    }
  }

  if(!sliceContainer.contains("origin"))
  {
    return defaultOrigin;
  }

  primal::Point3D givenOrigin =
    readArrayAs<Point3D>(sliceContainer, "origin", Dimensions::Three, ownerLabel);
  if(!utilities::isNearlyEqual(givenOrigin[nonZeroIndex], axisIntercept))
  {
    // Report the intercept callback when the origin is a literal.
    const char* field =
      !hasCallback(sliceContainer, "origin") && hasCallback(sliceContainer, planeName) ? planeName
                                                                                       : "origin";
    throw fieldError(sliceContainer, field, ownerLabel, "The origin must be on the slice plane");
  }
  return givenOrigin;
}

/**
 * Read a perpendicular slice.
 *
 * \param sliceContainer the Container describing the slice
 * \param planeName the name of the plane ("x", "y", or "z")
 * \param defaultNormal the default normal vector for the type of plane being parsed
 * \param defaultUp the default up vector for the plane being parsed
 * \param startProperties the properties prior to this operator
 * \param ownerLabel description of the owning shape or named operator
 * \return the parsed plane
 * \throws KleeError if the slice fields or values are invalid
 */
OpPtr readPerpendicularSlice(const inlet::Container& sliceContainer,
                             char const* planeName,
                             Vector3D const& defaultNormal,
                             Vector3D const& defaultUp,
                             const TransformableGeometryProperties& startProperties,
                             const std::string& ownerLabel)
{
  verifyObjectFields(sliceContainer, planeName, {}, {"origin", "normal", "up"});
  const auto origin =
    getPerpendicularSliceOrigin(sliceContainer, planeName, defaultNormal, ownerLabel);
  const auto normal =
    readArrayAs<Vector3D>(sliceContainer, "normal", Dimensions::Three, defaultNormal, ownerLabel);
  const auto up =
    readArrayAs<Vector3D>(sliceContainer, "up", Dimensions::Three, defaultUp, ownerLabel);
  return makeCheckedSlice(origin, normal, up, startProperties, sliceContainer, ownerLabel, &defaultNormal);
}

/**
 * Parse a "slice" operator.
 *
 * \param opContainer the Container from which to read the operator
 * \param startProperties the properties prior to this operator
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the slice fields or values are invalid
 */
OpPtr parseSlice(const inlet::Container& opContainer,
                 const TransformableGeometryProperties& startProperties,
                 const std::string& ownerLabel)
{
  if(startProperties.dimensions != Dimensions::Three)
  {
    throw KleeError({opContainer.name(), "Cannot do a slice from 2D"});
  }
  verifyObjectFields(opContainer, "slice", {}, {});
  auto& sliceContainer = *opContainer.getChildContainers().at(opContainer.name() + "/slice").get();
  if(sliceContainer.contains("x"))
  {
    return readPerpendicularSlice(sliceContainer, "x", {1, 0, 0}, {0, 0, 1}, startProperties, ownerLabel);
  }
  else if(sliceContainer.contains("y"))
  {
    return readPerpendicularSlice(sliceContainer, "y", {0, 1, 0}, {1, 0, 0}, startProperties, ownerLabel);
  }
  else if(sliceContainer.contains("z"))
  {
    return readPerpendicularSlice(sliceContainer, "z", {0, 0, 1}, {0, 1, 0}, startProperties, ownerLabel);
  }

  verifyObjectFields(sliceContainer, "origin", {"normal", "up"}, {});

  auto origin = readArrayAs<Point3D>(sliceContainer, "origin", Dimensions::Three, ownerLabel);
  auto normal = readArrayAs<Vector3D>(sliceContainer, "normal", Dimensions::Three, ownerLabel);
  auto up = readArrayAs<Vector3D>(sliceContainer, "up", Dimensions::Three, ownerLabel);
  return makeCheckedSlice(origin, normal, up, startProperties, sliceContainer, ownerLabel);
}

/**
 * Parse a "scale" operator.
 *
 * \param opContainer the Container from which to read the operator
 * \param startProperties the properties prior to this operator
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the scale fields or vector dimensions are invalid
 */
OpPtr parseScale(const inlet::Container& opContainer,
                 const TransformableGeometryProperties& startProperties,
                 const std::string& ownerLabel)
{
  verifyObjectFields(opContainer, "scale", {}, {"center"});
  auto factors = evaluateField<std::vector<double>>(opContainer, "scale", ownerLabel);

  const auto center = readArrayAs<Point3D>(opContainer,
                                           "center",
                                           startProperties.dimensions,
                                           Point3D {0, 0, 0},
                                           ownerLabel);
  if(factors.size() == 1)
  {
    return std::make_shared<Scale>(factors[0], factors[0], factors[0], center, startProperties);
  }

  checkVectorSize(factors, opContainer, "scale", startProperties.dimensions, ownerLabel);
  if(startProperties.dimensions == Dimensions::Two)
  {
    factors.emplace_back(1.0);
  }
  return std::make_shared<Scale>(factors[0], factors[1], factors[2], center, startProperties);
}

/**
 * Parse a "convert_units_to" operator.
 *
 * \param opContainer the Container from which to read the operator
 * \param startProperties the properties prior to this operator
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the unit string or operator fields are invalid
 */
OpPtr parseConvertUnits(const inlet::Container& opContainer,
                        const TransformableGeometryProperties& startProperties,
                        const std::string& ownerLabel)
{
  verifyObjectFields(opContainer, "convert_units_to", {}, {});
  const auto unitName = evaluateField<std::string>(opContainer, "convert_units_to", ownerLabel);
  const auto path = fieldPath(opContainer, "convert_units_to");
  LengthUnit endUnits;
  try
  {
    endUnits = internal::parseLengthUnits(unitName, static_cast<std::string>(path));
  }
  catch(const KleeError& err)
  {
    throw fieldError(opContainer, "convert_units_to", ownerLabel, err.what());
  }
  return std::make_shared<UnitConverter>(endUnits, startProperties);
}

/**
 * Parse an operator specified via the "ref" command.
 *
 * \param opContainer the Container from which to read the operator
 * \param startProperties the properties before the "ref" command
 * \param namedOperators a map of named operators from which to get referenced operators
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the reference is missing, its dimensions differ or the fields are invalid
 */
OpPtr parseRef(const inlet::Container& opContainer,
               const TransformableGeometryProperties& startProperties,
               const NamedOperatorMap& namedOperators,
               const std::string& ownerLabel)
{
  verifyObjectFields(opContainer, "ref", {}, {});
  const auto operatorName = evaluateField<std::string>(opContainer, "ref", ownerLabel);
  auto opIter = namedOperators.find(operatorName);
  if(opIter == namedOperators.end())
  {
    const auto message = axom::fmt::format("No operator named '{}'", operatorName);
    throw fieldError(opContainer, "ref", ownerLabel, message);
  }
  const auto& referencedOperator = opIter->second;
  const auto& required = referencedOperator->getStartProperties();
  if(startProperties.dimensions != required.dimensions)
  {
    throw fieldError(opContainer,
                     "ref",
                     ownerLabel,
                     axom::fmt::format("Operator '{}' requires {}D input but the geometry is {}D",
                                       operatorName,
                                       static_cast<int>(required.dimensions),
                                       static_cast<int>(startProperties.dimensions)));
  }

  const bool startUnitsMatch = startProperties.units == required.units;
  const bool endUnitsMatch = startProperties.units == referencedOperator->getEndProperties().units;

  if(startUnitsMatch && endUnitsMatch)
  {
    return referencedOperator;
  }

  auto compositeWithConversions = std::make_shared<CompositeOperator>(startProperties);
  if(!startUnitsMatch)
  {
    compositeWithConversions->addOperator(
      std::make_shared<UnitConverter>(required.units, startProperties));
  }
  compositeWithConversions->addOperator(referencedOperator);
  if(!endUnitsMatch)
  {
    compositeWithConversions->addOperator(
      std::make_shared<UnitConverter>(startProperties.units, referencedOperator->getEndProperties()));
  }
  return compositeWithConversions;
}

/**
 * Convert a single operator.
 *
 * \param data the data from which to convert the operator
 * \param startProperties the properties before the operator
 * \param namedOperators a map of named operators from which to get referenced operators
 * \param ownerLabel description of the owning shape or named operator
 * \return the created operator
 * \throws KleeError if the operator type or fields are invalid
 */
OpPtr convertOperator(SingleOperatorData const& data,
                      TransformableGeometryProperties startProperties,
                      const NamedOperatorMap& namedOperators,
                      const std::string& ownerLabel)
{
  const auto& op = *data.m_container;
  if(op.contains("translate"))
  {
    return parseTranslate(op, startProperties, ownerLabel);
  }
  if(op.contains("rotate"))
  {
    return parseRotate(op, startProperties, ownerLabel);
  }
  if(op.contains("slice"))
  {
    return parseSlice(op, startProperties, ownerLabel);
  }
  if(op.contains("scale"))
  {
    return parseScale(op, startProperties, ownerLabel);
  }
  if(op.contains("convert_units_to"))
  {
    return parseConvertUnits(op, startProperties, ownerLabel);
  }
  if(op.contains("ref"))
  {
    return parseRef(op, startProperties, namedOperators, ownerLabel);
  }

  const auto fields = getChildNames(op);
  std::string message = "Invalid transformation";
  if(!fields.empty())
  {
    message += axom::fmt::format(". Found parameters: {}", axom::fmt::join(fields, ", "));
  }
  throw KleeError({op.name(), message});
}

}  // namespace

GeometryOperatorData::GeometryOperatorData(const Path& path)
  : m_path {path}
  , m_singleOperatorData {}
{ }

GeometryOperatorData::GeometryOperatorData(const Path& path,
                                           std::vector<SingleOperatorData>&& singleOperatorData)
  : m_path {path}
  , m_singleOperatorData {std::move(singleOperatorData)}
{ }

inlet::Container& GeometryOperatorData::defineSchema(inlet::Container& parent,
                                                     const std::string& fieldName,
                                                     const std::string& description,
                                                     bool enableLuaCallbacks)
{
  auto& opContainer = parent.addStructArray(fieldName, description).strict();

  // Both scalar fields and arrays declare callbacks through the value's schema.
  const auto allowCallback = [enableLuaCallbacks](auto& entry) {
    if(enableLuaCallbacks)
    {
      entry.orFunction();
    }
  };

  allowCallback(opContainer.addDoubleArray("translate"));
  allowCallback(opContainer.addDouble("rotate"));
  allowCallback(opContainer.addDoubleArray("center"));
  allowCallback(opContainer.addDoubleArray("axis"));
  allowCallback(opContainer.addDoubleArray("scale"));
  allowCallback(opContainer.addString("convert_units_to"));

  auto& slice = opContainer.addStruct("slice");
  allowCallback(slice.addDouble("x"));
  allowCallback(slice.addDouble("y"));
  allowCallback(slice.addDouble("z"));
  allowCallback(slice.addDoubleArray("origin"));
  allowCallback(slice.addDoubleArray("normal"));
  allowCallback(slice.addDoubleArray("up"));

  allowCallback(opContainer.addString("ref"));
  return opContainer;
}

std::shared_ptr<GeometryOperator> GeometryOperatorData::makeOperator(
  const TransformableGeometryProperties& startProperties,
  const NamedOperatorMap& namedOperators,
  const std::string& ownerLabel) const
{
  if(m_singleOperatorData.empty())
  {
    return nullptr;
  }
  if(startProperties.units == LengthUnit::unspecified)
  {
    throw KleeError({m_singleOperatorData[0].m_container->name(),
                     "Cannot specify operators without specifying units"});
  }
  auto composite = std::make_shared<CompositeOperator>(startProperties);
  for(auto& data : m_singleOperatorData)
  {
    composite->addOperator(
      convertOperator(data, composite->getEndProperties(), namedOperators, ownerLabel));
  }
  return composite;
}

void NamedOperatorData::defineSchema(inlet::Container& container, bool enableLuaCallbacks)
{
  container.addString("name").required();
  defineDimensionsField(container, "start_dimensions", "The initial dimensions of the operator");
  defineUnitsSchema(container,
                    "The units (both start and end) of the operator",
                    "The start units of the operator",
                    "The end units of the operator");
  GeometryOperatorData::defineSchema(container, "value", "The operation to apply", enableLuaCallbacks);
}

NamedOperatorMapData::NamedOperatorMapData(std::vector<NamedOperatorData>&& operatorData)
  : m_operatorData {std::move(operatorData)}
{ }

void NamedOperatorMapData::defineSchema(inlet::Container& parent,
                                        const std::string& name,
                                        bool enableLuaCallbacks)
{
  auto& container = parent.addStructArray(name);
  NamedOperatorData::defineSchema(container, enableLuaCallbacks);
}

NamedOperatorMap NamedOperatorMapData::makeNamedOperatorMap(Dimensions fileDimensions) const
{
  NamedOperatorMap namedOperators;

  for(auto& opData : m_operatorData)
  {
    Dimensions dimensions = fileDimensions;
    if(opData.startDimsSet)
    {
      dimensions = opData.startDims;
    }

    TransformableGeometryProperties startProperties {
      dimensions,
      opData.startUnits,
    };
    const auto ownerLabel = axom::fmt::format("named operator '{}'", opData.name);
    auto op = opData.value.makeOperator(startProperties, namedOperators, ownerLabel);
    if(!op)
    {
      throw KleeError({opData.value.getPath(),
                       axom::fmt::format("Named operator '{}' has no operations. "
                                         "List at least one in 'value'.",
                                         opData.name)});
    }

    if(op->getEndProperties().units != opData.endUnits)
    {
      throw KleeError({opData.value.getPath(), "Specified end units did not match actual units"});
    }
    namedOperators.insert({opData.name, op});
  }
  return namedOperators;
}

}  // namespace axom::klee::internal

template <>
struct FromInlet<axom::klee::internal::SingleOperatorData>
{
  axom::klee::internal::SingleOperatorData operator()(const axom::inlet::Container& base)
  {
    return axom::klee::internal::SingleOperatorData {&base};
  }
};

axom::klee::internal::GeometryOperatorData
FromInlet<axom::klee::internal::GeometryOperatorData>::operator()(const axom::inlet::Container& base)
{
  std::vector<axom::klee::internal::SingleOperatorData> v =
    base.get<std::vector<axom::klee::internal::SingleOperatorData>>();
  return axom::klee::internal::GeometryOperatorData {base.name(), std::move(v)};
}

axom::klee::internal::NamedOperatorData FromInlet<axom::klee::internal::NamedOperatorData>::operator()(
  const axom::inlet::Container& base)
{
  axom::klee::internal::NamedOperatorData data;
  std::tie(data.startUnits, data.endUnits) = axom::klee::internal::getStartAndEndUnits(base);
  data.name = base["name"];
  data.value = base["value"].get<axom::klee::internal::GeometryOperatorData>();
  if(base.contains("start_dimensions"))
  {
    data.startDimsSet = true;
    data.startDims = axom::klee::internal::toDimensions(base["start_dimensions"]);
  }
  else
  {
    data.startDimsSet = false;
  }
  return data;
}

axom::klee::internal::NamedOperatorMapData
FromInlet<axom::klee::internal::NamedOperatorMapData>::operator()(const axom::inlet::Container& base)
{
  return axom::klee::internal::NamedOperatorMapData {
    base.get<std::vector<axom::klee::internal::NamedOperatorData>>()};
}
