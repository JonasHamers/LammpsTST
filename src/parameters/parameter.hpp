#ifndef _PARAMETER_HPP_
#define _PARAMETER_HPP_

#ifdef _MOCK_PARAMETER_HPP_
#include _MOCK_PARAMETER_HPP_
#else

#include <ostream>
#include <string>
#include <vector>
#include "simulation_parameters.hpp"

/** Collection of all TST parameters
 *
 * The individual parameters are public member variables of this class.
 * See src/parameters/parameters.hpp for the definitions.
 */
class Parameter : public SimulationParameters {
public:
  /** Create a Parameter object
   *
   * All parameters will be initialised to their defaults.
   */
  Parameter() = default;

  /** Read parameters from a text file
   *
   * @param filename Name of the file to read
   */
  void Read(std::string const &filename);
    
    /** Resolve an input path relative to the parameter file.
      *
      * Absolute paths are returned unchanged.
      */
     std::string ResolveInputPath(std::string const &path) const;


  /** Write parameters to a stream
   *
   * @param stream Stream to write to, e.g. std::cout or a std::ofstream.
   */
  void Write(std::ostream &stream) const;

private:
  /** Write a single parameter to a stream
   *
   * @param stream Stream to write to
   * @param name Name of the parameter
   * @param value Its value
   */
  template <typename Value>
  void WritePar(std::ostream &stream, std::string const &name,
                Value const &value) const;

  /** Write a comment to a stream
   *
   * @param text The text to write
   */
  void WriteComment(std::ostream &stream, std::string const &text) const;
    
    std::string parameter_directory;
};

#include "parameter.tpp"

#endif
#endif
