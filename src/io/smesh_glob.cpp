#include "smesh_glob.hpp"

#include "smesh_base.hpp"

#ifndef _WIN32
#include <glob.h>
#include <sys/stat.h>
#else
#include "glob/glob.h"
#include <cassert>
#include <filesystem>
#include <iostream>
#endif

namespace smesh {

int create_directory(const Path &path) {
  return create_directory(path.to_string());
}

std::vector<std::string> find_files(const std::string_view &pattern) {
#ifndef _WIN32
  glob_t gl;
  glob(pattern.data(), GLOB_MARK, NULL, &gl);

  int n_files = gl.gl_pathc;
  std::vector<std::string> ret;
  for (int np = 0; np < n_files; np++) {
    ret.push_back(gl.gl_pathv[np]);
  }

  globfree(&gl);
  return ret;
#else
  std::vector<std::string> ret;
  for (auto path : glob::glob(pattern)) {
    ret.push_back(path.generic_string());
  }
  return ret;
#endif
}

size_t count_files(const std::string_view &pattern) {
  return find_files(pattern).size();
}

int create_directory(const std::string_view &path) {
#ifdef _WIN32
  namespace fs = std::filesystem;
  try {
    return fs::create_directory(path) ? SMESH_SUCCESS : SMESH_FAILURE;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return SMESH_FAILURE;
  }
#else
  struct stat st = {};
  if (stat(path.data(), &st) == -1) {
    return mkdir(path.data(), 0700) == 0 ? SMESH_SUCCESS : SMESH_FAILURE;
  }

  return SMESH_SUCCESS;
#endif
}

int create_directories(const Path &path) {
#ifdef _WIN32
  namespace fs = std::filesystem;
  std::error_code ec;
  fs::create_directories(path.to_string(), ec);
  return fs::is_directory(path.to_string(), ec) ? SMESH_SUCCESS : SMESH_FAILURE;
#else
  const std::string p = path.to_string();
  for (size_t i = 1; i <= p.size(); ++i) {
    if (i < p.size() && p[i] != '/') continue;
    const std::string prefix = p.substr(0, i);
    struct stat st = {};
    if (stat(prefix.c_str(), &st) == 0) continue;
    if (mkdir(prefix.c_str(), 0700) != 0) {
      // Made meanwhile (another process) is fine; anything else is not.
      if (stat(prefix.c_str(), &st) != 0) return SMESH_FAILURE;
    }
  }
  struct stat st = {};
  return stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode) ? SMESH_SUCCESS : SMESH_FAILURE;
#endif
}

size_t file_size(const Path &path) {
#ifdef _WIN32
  namespace fs = std::filesystem;
  return fs::file_size(path);
#else
  struct stat st = {};
  if (stat(path.c_str(), &st) == -1) {
    return 0;
  }
  return st.st_size;
#endif
}

} // namespace smesh
