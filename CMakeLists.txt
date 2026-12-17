cmake_minimum_required(VERSION 3.16)
project(bpath_bio VERSION 0.2.0 LANGUAGES C)

if(MSVC)
  message(FATAL_ERROR
    "bpath-bio requires a POSIX C99 environment (pthreads, sysconf, clock_gettime, fstat). "
    "Build on Linux, macOS, FreeBSD, or an MSYS2/MinGW POSIX environment.")
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(BPATH_BIO_WERROR "Treat compiler warnings as errors" ON)
option(BPATH_BIO_BUILD_TESTS "Build C99 unit and property tests" ON)
option(BPATH_BIO_BUILD_FUZZER "Build Clang libFuzzer target for BPBIO001 loader" OFF)

find_package(Threads REQUIRED)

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
target_compile_options(bpath_bio PRIVATE -Wall -Wextra -Wpedantic)
if(BPATH_BIO_WERROR)
  target_compile_options(bpath_bio PRIVATE -Werror)
endif()

add_executable(bpath_bio_cli src/bpath_bio_cli.c)
target_link_libraries(bpath_bio_cli PRIVATE bpath_bio)
target_compile_options(bpath_bio_cli PRIVATE -Wall -Wextra -Wpedantic)
if(BPATH_BIO_WERROR)
  target_compile_options(bpath_bio_cli PRIVATE -Werror)
endif()

if(BPATH_BIO_BUILD_TESTS)
  enable_testing()
  add_executable(test_bpath_bio tests/test_bpath_bio.c)
  target_link_libraries(test_bpath_bio PRIVATE bpath_bio)
  target_compile_options(test_bpath_bio PRIVATE -Wall -Wextra -Wpedantic)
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
    -O1 -g -Wall -Wextra -Wpedantic -fsanitize=fuzzer,address,undefined -fno-omit-frame-pointer)
  target_link_options(fuzz_load_bin PRIVATE -fsanitize=fuzzer,address,undefined)
endif()

# Install & CMake package export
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
