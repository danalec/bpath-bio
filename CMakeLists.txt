# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-Commercial
cmake_minimum_required(VERSION 3.16)
project(bpath_bio VERSION 0.3.0 LANGUAGES C)

if(MSVC)
  message(FATAL_ERROR
    "bpath-bio requires a POSIX C99 environment (pthreads, sysconf, clock_gettime, fstat). "
    "Build on Linux, macOS, FreeBSD, or an MSYS2/MinGW POSIX environment.")
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CheckCSourceCompiles)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(BPATH_BIO_WERROR "Treat compiler warnings as errors" ON)
option(BPATH_BIO_LTO "Enable Fat LTO on Release builds when supported" ON)
option(BPATH_BIO_BUILD_TESTS "Build C99 unit and property tests" ON)
option(BPATH_BIO_BUILD_FUZZER "Build Clang libFuzzer target for BPBIO001 loader" OFF)

find_package(Threads REQUIRED)

if(BPATH_BIO_LTO AND CMAKE_BUILD_TYPE STREQUAL "Release"
   AND NOT BPATH_BIO_BUILD_FUZZER
   AND NOT CMAKE_C_FLAGS MATCHES "-fsanitize="
   AND CMAKE_C_COMPILER_ID MATCHES "Clang|GNU")
  set(_bpath_bio_lto_ok TRUE)
  if(CMAKE_C_COMPILER_ID MATCHES "Clang" AND NOT APPLE)
    find_program(_bpath_bio_lld NAMES ld.lld lld)
    find_program(_bpath_bio_llvm_ar llvm-ar)
    find_program(_bpath_bio_llvm_ranlib llvm-ranlib)
    if(_bpath_bio_lld AND _bpath_bio_llvm_ar AND _bpath_bio_llvm_ranlib)
      set(CMAKE_AR "${_bpath_bio_llvm_ar}" CACHE FILEPATH "Archiver" FORCE)
      set(CMAKE_RANLIB "${_bpath_bio_llvm_ranlib}" CACHE FILEPATH "Ranlib" FORCE)
      set(CMAKE_C_COMPILER_AR "${_bpath_bio_llvm_ar}")
      set(CMAKE_C_COMPILER_RANLIB "${_bpath_bio_llvm_ranlib}")
      set(_bpath_bio_lto_flag "-flto")
      set(_bpath_bio_link_extra "-fuse-ld=lld")
    else()
      set(_bpath_bio_lto_ok FALSE)
    endif()
  elseif(CMAKE_C_COMPILER_ID STREQUAL "GNU")
    find_program(_bpath_bio_gcc_ar gcc-ar)
    find_program(_bpath_bio_gcc_ranlib gcc-ranlib)
    if(_bpath_bio_gcc_ar AND _bpath_bio_gcc_ranlib)
      set(CMAKE_AR "${_bpath_bio_gcc_ar}" CACHE FILEPATH "Archiver" FORCE)
      set(CMAKE_RANLIB "${_bpath_bio_gcc_ranlib}" CACHE FILEPATH "Ranlib" FORCE)
      set(CMAKE_C_COMPILER_AR "${_bpath_bio_gcc_ar}")
      set(CMAKE_C_COMPILER_RANLIB "${_bpath_bio_gcc_ranlib}")
      set(_bpath_bio_lto_flag "-flto=auto")
      set(_bpath_bio_link_extra "")
    else()
      set(_bpath_bio_lto_ok FALSE)
    endif()
  else()
    set(_bpath_bio_lto_flag "-flto")
    set(_bpath_bio_link_extra "")
  endif()

  if(_bpath_bio_lto_ok)
    set(CMAKE_REQUIRED_FLAGS "${_bpath_bio_lto_flag}")
    if(_bpath_bio_link_extra)
      set(CMAKE_REQUIRED_LINK_OPTIONS "${_bpath_bio_lto_flag}" "${_bpath_bio_link_extra}")
    else()
      set(CMAKE_REQUIRED_LINK_OPTIONS "${_bpath_bio_lto_flag}")
    endif()
    check_c_source_compiles("int main(void) { return 0; }" BPATH_BIO_HAVE_LTO)
    unset(CMAKE_REQUIRED_FLAGS)
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(BPATH_BIO_HAVE_LTO)
      add_compile_options("${_bpath_bio_lto_flag}")
      add_link_options("${_bpath_bio_lto_flag}")
      if(_bpath_bio_link_extra)
        add_link_options("${_bpath_bio_link_extra}")
      endif()
    endif()
  endif()
endif()

set(BPATH_DIR "${CMAKE_CURRENT_SOURCE_DIR}/deps/bpath")
set(BPATH_CORE_SOURCES
  "${BPATH_DIR}/src/common.c"
  "${BPATH_DIR}/src/dijkstra.c"
  "${BPATH_DIR}/src/dmmsy_opt.c"
  "${BPATH_DIR}/src/dmmsy_res.c"
  "${BPATH_DIR}/src/dmmsy_bound.c"
  "${BPATH_DIR}/src/bpath_dial.c"
  "${BPATH_DIR}/src/duan7.c"
  "${BPATH_DIR}/src/bpath.c"
  "${BPATH_DIR}/src/bpath_astar.c"
  "${BPATH_DIR}/src/bpath_routing.c"
  "${BPATH_DIR}/src/bpath_compact.c"
  "${BPATH_DIR}/src/workspace.c"
)

add_library(bpath_core STATIC ${BPATH_CORE_SOURCES})
target_include_directories(bpath_core PUBLIC
  $<BUILD_INTERFACE:${BPATH_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/bpath_bio>
)
if(UNIX)
  target_link_libraries(bpath_core PUBLIC m)
endif()

set(BPATH_BIO_WARN_FLAGS
  -Wall
  -Wextra
  -Wpedantic
  -Wshadow
  -Wstrict-prototypes
  -Wmissing-prototypes
  -Wold-style-definition
  -Wformat=2
  -Wundef
  -Wcast-qual
  -Wwrite-strings
  -Wpointer-arith
  -Wredundant-decls
  -Wvla
  -Wconversion
  -Wsign-conversion
)

add_library(bpath_bio STATIC src/bpath_bio.c)
add_library(bpath_bio::bpath_bio ALIAS bpath_bio)
target_include_directories(bpath_bio PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/bpath_bio>
)
target_link_libraries(bpath_bio PUBLIC bpath_core Threads::Threads)
if(UNIX)
  target_link_libraries(bpath_bio PUBLIC m)
endif()
target_compile_options(bpath_bio PRIVATE ${BPATH_BIO_WARN_FLAGS})
if(BPATH_BIO_WERROR)
  target_compile_options(bpath_bio PRIVATE -Werror)
endif()

add_executable(bpath_bio_cli src/bpath_bio_cli.c)
target_link_libraries(bpath_bio_cli PRIVATE bpath_bio)
target_compile_options(bpath_bio_cli PRIVATE ${BPATH_BIO_WARN_FLAGS})
if(BPATH_BIO_WERROR)
  target_compile_options(bpath_bio_cli PRIVATE -Werror)
endif()

if(BPATH_BIO_BUILD_TESTS)
  enable_testing()
  add_executable(test_bpath_bio tests/test_bpath_bio.c)
  target_link_libraries(test_bpath_bio PRIVATE bpath_bio)
  target_compile_options(test_bpath_bio PRIVATE ${BPATH_BIO_WARN_FLAGS})
  if(BPATH_BIO_WERROR)
    target_compile_options(test_bpath_bio PRIVATE -Werror)
  endif()
  add_test(NAME test_bpath_bio COMMAND test_bpath_bio)
endif()

if(BPATH_BIO_BUILD_FUZZER)
  if(NOT CMAKE_C_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "BPATH_BIO_BUILD_FUZZER requires Clang (-DCMAKE_C_COMPILER=clang)")
  endif()
  target_compile_options(bpath_core PRIVATE -O1 -g -fsanitize=fuzzer-no-link,address,undefined -fno-omit-frame-pointer)
  target_compile_options(bpath_bio PRIVATE -O1 -g -fsanitize=fuzzer-no-link,address,undefined -fno-omit-frame-pointer)
  add_executable(fuzz_load_bin fuzz/fuzz_load_bin.c)
  target_link_libraries(fuzz_load_bin PRIVATE bpath_bio)
  target_compile_options(fuzz_load_bin PRIVATE
    -O1 -g ${BPATH_BIO_WARN_FLAGS} -fsanitize=fuzzer,address,undefined -fno-omit-frame-pointer)
  if(BPATH_BIO_WERROR)
    target_compile_options(fuzz_load_bin PRIVATE -Werror)
  endif()
  target_link_options(fuzz_load_bin PRIVATE -fsanitize=fuzzer,address,undefined)
endif()

install(TARGETS bpath_core bpath_bio bpath_bio_cli
  EXPORT bpath_bioTargets
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)
install(FILES
  include/bpath_bio.h
  "${BPATH_DIR}/include/bpath.h"
  "${BPATH_DIR}/include/common.h"
  DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/bpath_bio"
)
install(EXPORT bpath_bioTargets
  FILE bpath_bioTargets.cmake
  NAMESPACE bpath_bio::
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/bpath_bio"
)
configure_package_config_file(
  cmake/bpath_bioConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/bpath_bioConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/bpath_bio"
)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/bpath_bioConfigVersion.cmake"
  VERSION "${PROJECT_VERSION}"
  COMPATIBILITY SameMajorVersion
)
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/bpath_bioConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/bpath_bioConfigVersion.cmake"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/bpath_bio"
)
