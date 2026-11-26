/*!
 * \file strangecalc_path.h
 * \ingroup wrapper
 *
 * Defines the paths where strangecalc models and data are installed
 *
 * \author Pieter Vancraeyveld <pieter.vancraeyveld@ugent.be>
 
 * \copyright
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation; either version 2 of
 * the License, or (at your option) any later version.
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details at
 * http://www.gnu.org/copyleft/gpl.html
 * 
 */

#ifndef STRANGECALC_PATH_H
#define STRANGECALC_PATH_H

#include <cstdlib>
#include <string>

#ifndef STRANGECALC_SHARE_DIR
#error "STRANGECALC_SHARE_DIR must be defined by the build system (CMake sets it to <prefix>/share/strangecalc-wrapper)"
#endif

/*
 * Location of the strangecalc data and models.
 *
 * The directory holding the "data" and "models" subdirectories defaults to the installation
 * directory chosen at build time, and can be overridden at run time with the environment
 * variable STRANGECALC_DATA. The same directory is substituted for the token ${STRANGECALC_SHARE}
 * in the first three lines of every fit_specification file.
 */
inline std::string strangecalc_share_dir()
{
  const char* env = std::getenv("STRANGECALC_DATA");
  std::string dir = (env && *env) ? env : STRANGECALC_SHARE_DIR;
  while (dir.size() > 1 && dir[dir.size() - 1] == '/') dir.erase(dir.size() - 1);
  return dir;
}

// Replace every occurrence of ${STRANGECALC_SHARE} in a path
inline std::string strangecalc_expand_path(std::string path)
{
  const std::string token = "${STRANGECALC_SHARE}";
  const std::string dir = strangecalc_share_dir();
  for (std::string::size_type pos = path.find(token); pos != std::string::npos;
       pos = path.find(token, pos + dir.size()))
    path.replace(pos, token.size(), dir);
  return path;
}

// Directory with the experimental datasets (ends with '/')
#define DATA_PATH   ((strangecalc_share_dir() + "/data/").c_str())

// Directory with the model parameter sets (no trailing '/')
#define MODELS_PATH ((strangecalc_share_dir() + "/models").c_str())

#endif
