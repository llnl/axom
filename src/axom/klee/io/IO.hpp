// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/klee/ShapeSet.hpp"

#include <string>
#include <istream>

namespace axom::klee
{
/// Input file formats supported by Klee.
enum class InputFormat
{
  YAML,
  Lua
};

/**
 * Read a ShapeSet from an input stream.
 *
 * All readShapeSet overloads convert SLIC errors delivered to the active
 * logger's error stream during the read to KleeError. Applications that
 * initialize SLIC themselves must enable error logging for this to work.
 * The caller's abort settings are preserved.
 *
 * \param stream the stream from which to read the ShapeSet
 * \note This overload reads YAML for backward compatibility.
 * \return the ShapeSet read from the stream
 * \throws KleeError if parsing, schema verification, or semantic validation fails
 */
ShapeSet readShapeSet(std::istream& stream);

/**
 * Read a ShapeSet from an input stream.
 *
 * For Lua input, Klee evaluates zero-argument callbacks for supported
 * operator fields during parsing. The ShapeSet stores the resulting operators.
 *
 * \param stream the stream from which to read the ShapeSet
 * \param format the input file format to use
 * \return the ShapeSet read from the stream
 * \throws KleeError if parsing, validation, or callback evaluation fails,
 *         or if the requested input format is unsupported by this build
 */
ShapeSet readShapeSet(std::istream& stream, InputFormat format);

/**
 * Read a ShapeSet from a specified file
 *
 * \param filePath the file from which to read the ShapeSet
 * \note The input format is inferred from the file extension. Files without
 * an extension are read as YAML for backward compatibility.
 * \return the ShapeSet read from the file
 * \throws KleeError if the extension is unsupported or if parsing,
 *         validation, or callback evaluation fails
 */
ShapeSet readShapeSet(const std::string& filePath);

/**
 * Read a ShapeSet from a specified file using an explicit input format.
 *
 * \param filePath the file from which to read the ShapeSet
 * \param format the input file format to use, regardless of the file extension
 * \return the ShapeSet read from the file
 * \throws KleeError if parsing, validation, or callback evaluation fails,
 *         or if the requested input format is unsupported by this build
 */
ShapeSet readShapeSet(const std::string& filePath, InputFormat format);

}  // namespace axom::klee
