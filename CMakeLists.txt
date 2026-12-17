cmake_minimum_required(VERSION 3.16)
project(bpath_bio LANGUAGES C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(BPATH_BIO_WERROR "Treat compiler warnings as errors" ON)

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
target_include_directories(bpath_core PUBLIC "${BPATH_DIR}/include")
if(UNIX)
  target_link_libraries(bpath_core PUBLIC m)
endif()

add_library(bpath_bio STATIC src/bpath_bio.c)
target_include_directories(bpath_bio PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(bpath_bio PUBLIC bpath_core Threads::Threads)
if(UNIX)
  target_link_libraries(bpath_bio PUBLIC m)
endif()

if(MSVC)
  target_compile_options(bpath_bio PRIVATE /W4)
  if(BPATH_BIO_WERROR)
    target_compile_options(bpath_bio PRIVATE /WX)
  endif()
else()
  target_compile_options(bpath_bio PRIVATE -Wall -Wextra -Wpedantic)
  if(BPATH_BIO_WERROR)
    target_compile_options(bpath_bio PRIVATE -Werror)
  endif()
endif()

add_executable(bpath_bio_cli src/bpath_bio_cli.c)
target_link_libraries(bpath_bio_cli PRIVATE bpath_bio)
if(NOT MSVC)
  target_compile_options(bpath_bio_cli PRIVATE -Wall -Wextra -Wpedantic)
  if(BPATH_BIO_WERROR)
    target_compile_options(bpath_bio_cli PRIVATE -Werror)
  endif()
endif()

enable_testing()
add_executable(test_bpath_bio tests/test_bpath_bio.c)
target_link_libraries(test_bpath_bio PRIVATE bpath_bio)
if(NOT MSVC)
  target_compile_options(test_bpath_bio PRIVATE -Wall -Wextra -Wpedantic)
  if(BPATH_BIO_WERROR)
    target_compile_options(test_bpath_bio PRIVATE -Werror)
  endif()
endif()
add_test(NAME test_bpath_bio COMMAND test_bpath_bio)
