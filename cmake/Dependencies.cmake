# Central dependency resolution for regenie.
#
# Policy: every external dependency is looked up with find_package first, so an
# existing system / conda / homebrew copy is reused and can be a shared library.
# Only header-only dependencies that ship no CMake package are downloaded, and
# then into the build tree -- never vendored into the source tree.
#
# Configure with -DREGENIE_FETCH_DEPS=OFF to forbid downloads entirely, which is
# what distribution packagers want: the configure step then fails with the name
# of the missing package instead of silently reaching for the network.

include(FetchContent)

option(REGENIE_FETCH_DEPS "Download header-only dependencies that are not installed" ON)

# Exposes a header-only dependency that has no installed CMake package as an
# INTERFACE target. SOURCE_SUBDIR deliberately names a directory that does not
# exist, so FetchContent populates the sources without ever add_subdirectory()ing
# the upstream CMakeLists -- which would otherwise drag in that project's tests,
# docs and cache variables (Eigen is the notorious example).
function(_regenie_fetch_headers name target repo tag include_subdir)

  if(NOT REGENIE_FETCH_DEPS)
    message(FATAL_ERROR
      "${name} was not found and REGENIE_FETCH_DEPS=OFF.\n"
      "Install it and point CMAKE_PREFIX_PATH at it, or allow downloads with "
      "-DREGENIE_FETCH_DEPS=ON.")
  endif()

  message(STATUS "regenie: ${name} not installed -- fetching ${tag}")

  FetchContent_Declare(${name}
    GIT_REPOSITORY ${repo}
    GIT_TAG        ${tag}
    GIT_SHALLOW    TRUE
    SOURCE_SUBDIR  headers-only-no-cmake-entry-point)
  FetchContent_MakeAvailable(${name})

  string(TOLOWER ${name} _lc)
  add_library(${target} INTERFACE IMPORTED GLOBAL)
  set_target_properties(${target} PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${${_lc}_SOURCE_DIR}/${include_subdir}")

endfunction()

######################################
# Linear algebra and numerics

find_package(Eigen3 3.4 CONFIG QUIET)
if(NOT Eigen3_FOUND)
  _regenie_fetch_headers(Eigen3 Eigen3::Eigen
    https://gitlab.com/libeigen/eigen.git 3.4.0 "")
endif()

######################################
# Header-only utilities

find_package(cxxopts CONFIG QUIET)
if(NOT cxxopts_FOUND)
  _regenie_fetch_headers(cxxopts cxxopts::cxxopts
    https://github.com/jarro2783/cxxopts.git v3.2.0 include)
endif()

# LBFGSpp's own `cmake --install` (as shipped by e.g. conda-forge) exports a
# package named `lbfgspp` with an un-namespaced `lbfgspp` target; accept that
# as well as a `LBFGSpp` package. Otherwise fetch the headers, which live at
# <root>/include/{LBFGS.h,LBFGSpp/*}.
find_package(LBFGSpp CONFIG QUIET)
if(NOT LBFGSpp_FOUND)
  find_package(lbfgspp CONFIG QUIET)
endif()
if(NOT TARGET LBFGSpp::LBFGSpp)
  if(TARGET lbfgspp)
    add_library(LBFGSpp::LBFGSpp INTERFACE IMPORTED GLOBAL)
    target_link_libraries(LBFGSpp::LBFGSpp INTERFACE lbfgspp)
  else()
    _regenie_fetch_headers(LBFGSpp LBFGSpp::LBFGSpp
      https://github.com/yixuan/LBFGSpp.git v0.4.0 include)
  endif()
endif()

######################################
# Boost: math and exception are header-only. Filesystem is no longer needed --
# std::filesystem (C++17) replaced it -- which also drops the one compiled,
# non-header-only Boost component this project used, and with it a class of
# Windows link failures (DLL import-lib naming/availability for Boost's
# compiled filesystem library) that came with it.

find_package(Boost 1.71 CONFIG QUIET)
if(NOT TARGET Boost::headers)
  # Header-only Boost installs (e.g. conda-forge's libboost-headers) ship no
  # BoostConfig.cmake, and CMake >= 3.30 dropped the FindBoost module. Only
  # headers are needed, so locate them directly.
  find_path(Boost_INCLUDE_DIR boost/version.hpp)
  if(NOT Boost_INCLUDE_DIR)
    message(FATAL_ERROR "regenie: Boost >= 1.71 headers not found")
  endif()
  file(STRINGS "${Boost_INCLUDE_DIR}/boost/version.hpp" _boost_ver
    REGEX "^#define BOOST_VERSION [0-9]+")
  string(REGEX REPLACE "^#define BOOST_VERSION ([0-9]+).*" "\\1" _boost_ver "${_boost_ver}")
  if(_boost_ver LESS 107100)
    message(FATAL_ERROR "regenie: Boost >= 1.71 required, found ${_boost_ver} in ${Boost_INCLUDE_DIR}")
  endif()
  add_library(Boost::headers INTERFACE IMPORTED GLOBAL)
  set_target_properties(Boost::headers PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${Boost_INCLUDE_DIR}")
  message(STATUS "regenie: using header-only Boost ${_boost_ver} from ${Boost_INCLUDE_DIR}")
endif()

######################################
# Compression and threading

find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)

# Geno.cpp decompresses zstd-compressed BGEN blocks itself (ZSTD_decompress),
# so zstd is a direct dependency, not something to inherit from BGEN::bgen.
find_package(zstd CONFIG REQUIRED)
if(TARGET zstd::libzstd_shared)
  set(REGENIE_ZSTD_TARGET zstd::libzstd_shared)
else()
  set(REGENIE_ZSTD_TARGET zstd::libzstd_static)
endif()

# Use whatever OpenMP the toolchain/prefix provides first (GCC's libgomp,
# conda's llvm-openmp, ...). Only if that fails on macOS, where Apple Clang
# ships without libomp, fall back to a Homebrew libomp -- unless the caller
# configured OpenMP explicitly.
if(DEFINED OpenMP_CXX_FLAGS)
  set(_regenie_omp_user_set TRUE)
endif()
find_package(OpenMP COMPONENTS CXX)
if(NOT OpenMP_CXX_FOUND AND APPLE AND NOT _regenie_omp_user_set)
  find_program(_brew brew)
  if(_brew)
    execute_process(COMMAND ${_brew} --prefix libomp
      OUTPUT_VARIABLE _libomp_prefix OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  endif()
  if(_libomp_prefix AND EXISTS "${_libomp_prefix}/include/omp.h")
    message(STATUS "regenie: using Homebrew libomp from ${_libomp_prefix}")
    unset(OpenMP_CXX_FLAGS CACHE)
    set(OpenMP_CXX_FLAGS     "-Xpreprocessor -fopenmp -I${_libomp_prefix}/include")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_omp_LIBRARY   "${_libomp_prefix}/lib/libomp.dylib")
    find_package(OpenMP COMPONENTS CXX)
  endif()
endif()

if(NOT OpenMP_CXX_FOUND)
  message(WARNING "regenie: OpenMP not found -- building single-threaded")
endif()

######################################
# BGEN reader and remote input, both from jpfeuffer/bgen-limix.
#
# BGEN::bgen keeps its zlib-ng/zstd dependencies private, and BGEN::s3 does
# curl-based SigV4. Variant metadata itself comes from bgen-limix's own
# metafile format, which needs neither zstd nor SQLite from regenie; SQLite is
# pulled in separately, only for WITH_BGI, to read (not write) the legacy .bgi
# format that older pipelines already have lying around.
#
# 4.11.0 is required for bgen_variant_begin/next/destroy and bgen_file_stream
# to be public API (bgen/variant.h, bgen/file.h) instead of internal-only.

find_package(bgen 4.11.0 CONFIG REQUIRED)

# Remote input (s3:// and http(s)://) is not optional: .bed reads go through
# the same s3stream-backed streambuf as bgen and (soon) pgen, so every build
# needs it available, not just ones that ask for it.
if(NOT TARGET BGEN::s3)
  message(FATAL_ERROR
    "regenie requires bgen-limix built with BGEN_ENABLE_S3=ON -- remote "
    "s3:// and http(s):// input support is not optional.")
endif()
# pgenlib carries its own copy of the same curl-based reader.
find_package(CURL REQUIRED)

set(REGENIE_HAVE_BGI OFF)
if(WITH_BGI)
  find_package(SQLite3 REQUIRED)
  set(REGENIE_HAVE_BGI ON)
  message(STATUS "regenie: .bgi reading enabled (SQLite3)")
endif()

######################################
# HTSlib, for the REMETA meta-analysis output. Optional.

set(REGENIE_HAVE_HTSLIB OFF)
set(REGENIE_HTSLIB_PATH "$ENV{HTSLIB_PATH}" CACHE PATH
  "Path to an HTSlib install (enables REMETA LD-matrix output)")

if(REGENIE_HTSLIB_PATH OR WITH_HTSLIB)
  find_package(PkgConfig QUIET)
  if(PkgConfig_FOUND AND NOT REGENIE_HTSLIB_PATH)
    pkg_check_modules(HTSLIB IMPORTED_TARGET htslib)
  endif()
  if(TARGET PkgConfig::HTSLIB)
    add_library(regenie::htslib ALIAS PkgConfig::HTSLIB)
    set(REGENIE_HAVE_HTSLIB ON)
  else()
    find_library(HTSLIB_LIBRARY NAMES hts HINTS "${REGENIE_HTSLIB_PATH}")
    if(HTSLIB_LIBRARY)
      add_library(regenie_htslib INTERFACE)
      add_library(regenie::htslib ALIAS regenie_htslib)
      target_link_libraries(regenie_htslib INTERFACE ${HTSLIB_LIBRARY})
      target_include_directories(regenie_htslib INTERFACE "${REGENIE_HTSLIB_PATH}/../include")
      set(REGENIE_HAVE_HTSLIB ON)
    endif()
  endif()
  if(NOT REGENIE_HAVE_HTSLIB)
    message(WARNING "regenie: HTSlib requested but not found -- REMETA output disabled")
  endif()
endif()

######################################
# BLAS / LAPACK backend for Eigen. Optional: without one, Eigen uses its own
# kernels, which is the default and is fine.

set(REGENIE_BLAS_BACKEND "none" CACHE STRING "BLAS backend: none, generic, mkl or openblas")
set_property(CACHE REGENIE_BLAS_BACKEND PROPERTY STRINGS none generic mkl openblas)

# Preserve the historical environment-variable spellings.
if(REGENIE_BLAS_BACKEND STREQUAL "none")
  if(NOT "$ENV{MKLROOT}" STREQUAL "")
    set(REGENIE_BLAS_BACKEND "mkl")
  elseif(NOT "$ENV{OPENBLAS_ROOT}" STREQUAL "")
    set(REGENIE_BLAS_BACKEND "openblas")
  endif()
endif()

if(REGENIE_BLAS_BACKEND STREQUAL "mkl")
  find_package(MKL CONFIG REQUIRED)
  message(STATUS "regenie: BLAS backend = Intel MKL")
elseif(REGENIE_BLAS_BACKEND MATCHES "^(openblas|generic)$")
  # "generic" links the reference-interface libblas/liblapack/liblapacke
  # (e.g. conda-forge's switchable BLAS metapackages, or a distro's
  # alternatives), so the implementation can be swapped at install time;
  # "openblas" insists on OpenBLAS. Both only need the standard BLAS + LAPACKE
  # symbols that Eigen's bindings call. -DBLA_VENDOR=... still overrides.
  if(NOT DEFINED BLA_VENDOR)
    if(REGENIE_BLAS_BACKEND STREQUAL "openblas")
      set(BLA_VENDOR OpenBLAS)
    else()
      set(BLA_VENDOR Generic)
    endif()
  endif()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
  find_library(LAPACKE_LIBRARY NAMES lapacke openblas REQUIRED)
  find_path(LAPACKE_INCLUDE_DIR lapacke.h PATH_SUFFIXES openblas REQUIRED)
  message(STATUS "regenie: BLAS backend = ${REGENIE_BLAS_BACKEND} (${BLAS_LIBRARIES})")
elseif(NOT REGENIE_BLAS_BACKEND STREQUAL "none")
  message(FATAL_ERROR "regenie: unknown REGENIE_BLAS_BACKEND '${REGENIE_BLAS_BACKEND}'")
endif()
