// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/bump/utilities/conduit_memory.hpp"

#include <conduit/conduit.hpp>
#include <string>

namespace axom
{
namespace bump
{
/*!
 * \brief This class provides a kind of schema over options, as well
 *        as default values, and some utilities functions.
 */
class Options
{
public:
  /*!
   * \brief Constructor
   *
   * \param nzones The total number of zones in the associated topology.
   * \param options The node that contains the options.
   */
  Options(const conduit::Node& options) : m_options(options) { }

  /*!
   * \brief Return the name of the topology to make in the output.
   * \param default_value The name to use if the option is not defined.
   * \return The name of the topology to make in the output.
   */
  std::string topologyName(const std::string& default_value = std::string()) const
  {
    std::string name(default_value);
    if(m_options.has_child("topologyName"))
    {
      name = utilities::hostReadString(m_options.fetch_existing("topologyName"));
    }
    return name;
  }

  /*!
   * \brief Return the name of the coordset to make in the output.
   * \param default_value The name to use if the option is not defined.
   * \return The name of the coordset to make in the output.
   */
  std::string coordsetName(const std::string& default_value = std::string()) const
  {
    std::string name(default_value);
    if(m_options.has_child("coordsetName"))
    {
      name = utilities::hostReadString(m_options.fetch_existing("coordsetName"));
    }
    return name;
  }

  /*!
   * \brief Return the name of the originalElements field.
   * return The name of the originalElements field.
   */
  std::string originalElementsField() const
  {
    std::string name("originalElements");
    if(m_options.has_child("originalElementsField"))
    {
      name = utilities::hostReadString(m_options.fetch_existing("originalElementsField"));
    }
    return name;
  }

  /*!
   * \brief Extract the names of the fields to process (and their output names) from the
   *        options or \a n_fields if the options do not contain fields.
   *
   * \param[out] f A map of the fields that will be processed, as well as their output name in the new fields.
   * \return True if the fields were present in the options. False otherwise.
   */
  bool fields(std::map<std::string, std::string>& f) const
  {
    bool retval = m_options.has_child("fields");
    f.clear();
    if(retval)
    {
      const conduit::Node& n_opt_fields = m_options.fetch_existing("fields");
      for(conduit::index_t i = 0; i < n_opt_fields.number_of_children(); i++)
      {
        if(n_opt_fields[i].dtype().is_string())
        {
          f[n_opt_fields[i].name()] = utilities::hostReadString(n_opt_fields[i]);
        }
        else
        {
          f[n_opt_fields[i].name()] = n_opt_fields[i].name();
        }
      }
    }
    return retval;
  }

  /**
   * \brief Return the options node reference.
   * \return The options node reference.
   */
  const conduit::Node& options() const { return m_options; }

  /**
   * \brief Get the name of the matset on which we'll operate.
   * \return The name of the matset.
   */
  std::string matset() const
  {
    return utilities::hostReadString(options().fetch_existing("matset"));
  }

  /**
   * \brief Return the name of the matset to make in the output.
   * \param default_value The name to use if the option is not defined.
   * \return The name of the matset to make in the output.
   */
  std::string matsetName(const std::string& default_value = std::string()) const
  {
    std::string name(default_value.empty() ? matset() : default_value);
    if(options().has_child("matsetName"))
    {
      name = utilities::hostReadString(options().fetch_existing("matsetName"));
    }
    return name;
  }

  /**
   * \brief Get whether the algorithm should issue verbose output.
   * \return True if the output should be verbose, false otherwise.
   */
  bool verbose() const { return flagValue("verbose", false); }

protected:
  /**
   * \brief Get whether the flag is set in the options.
   *
   * \param key The name of the key that contains the flag.
   * \param defaultValue The default value for the flag.
   *
   * \return True if key is present and set to non-zero, false otherwise.
   */
  bool flagValue(const std::string& key, bool defaultValue) const
  {
    bool retval = defaultValue;
    if(options().has_path(key))
    {
      retval = utilities::hostReadInt(options().fetch_existing(key)) != 0;
    }
    return retval;
  }

protected:
  const conduit::Node& m_options;  // A reference to the options node.
};

}  // end namespace bump
}  // end namespace axom
