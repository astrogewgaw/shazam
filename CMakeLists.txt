cmake_minimum_required(VERSION 3.15...3.27)

project(
  shazam
  VERSION 1.0
  LANGUAGES CXX
  DESCRIPTION "I/O for SPOTLIGHT ring buffers, with the power of SHAZAM!"
)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE
      Release
      CACHE STRING "Choose the type of build." FORCE
  )
  set_property(
    CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo"
  )
endif()

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${PROJECT_SOURCE_DIR}/cmake/")

option(SHAZAM_PYTHON "Build the Python extension." ${PROJECT_IS_TOP_LEVEL})
option(SHAZAM_TESTS "Build the C++ tests." OFF)
include(CPM)
include(LTO)
include(Misc)
include(Colors)
include(ConfigSafeGuards)

find_lto(CXX)

CPMAddPackage("gh:TheLartians/PackageProject.cmake@1.8.0")

add_library(
  ${PROJECT_NAME}
  ${PROJECT_SOURCE_DIR}/include/shazam/hdr.h ${PROJECT_SOURCE_DIR}/include/shazam/tel.h
  ${PROJECT_SOURCE_DIR}/include/shazam/frb.h ${PROJECT_SOURCE_DIR}/src/hdr.cc
  ${PROJECT_SOURCE_DIR}/src/tel.cc ${PROJECT_SOURCE_DIR}/src/frb.cc
)
add_library(${PROJECT_NAME}::${PROJECT_NAME} ALIAS ${PROJECT_NAME})
set_target_properties(
  ${PROJECT_NAME}
  PROPERTIES CXX_STANDARD 17
             CXX_EXTENSIONS NO
             CXX_STANDARD_REQUIRED YES
             POSITION_INDEPENDENT_CODE ON
)
target_enable_lto(${PROJECT_NAME} optimized)
target_link_libraries(${PROJECT_NAME})
target_include_directories(
  ${PROJECT_NAME} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
                         $<INSTALL_INTERFACE:include/${PROJECT_NAME}-${PROJECT_VERSION}>
)

string(TOLOWER ${PROJECT_NAME}/version.h VERSION_HEADER_LOCATION)
packageProject(
  NAME ${PROJECT_NAME}
  NAMESPACE ${PROJECT_NAME}
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
  BINARY_DIR ${PROJECT_BINARY_DIR}
  VERSION_HEADER "${VERSION_HEADER_LOCATION}"
  INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include
  INCLUDE_DESTINATION include/${PROJECT_NAME}-${PROJECT_VERSION}
)

if(SHAZAM_TESTS)
  enable_testing()
  CPMAddPackage("gh:doctest/doctest@2.5.3")
  add_executable(shazam_tests ${PROJECT_SOURCE_DIR}/tests/test_shazam.cc)
  set_target_properties(shazam_tests PROPERTIES CXX_STANDARD 17)
  target_link_libraries(shazam_tests PRIVATE ${PROJECT_NAME} doctest::doctest)
  add_test(NAME shazam_tests COMMAND shazam_tests)
endif()

if(SHAZAM_PYTHON)
  set(PYTHON_EXT_NAME core)
  if(CMAKE_VERSION VERSION_LESS 3.18)
    set(DEV_MODULE Development)
  else()
    set(DEV_MODULE Development.Module)
  endif()
  find_package(
    Python 3.10
    COMPONENTS Interpreter ${DEV_MODULE}
    REQUIRED
  )
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_STRIP_TRAILING_WHITESPACE
    OUTPUT_VARIABLE NB_DIR
  )
  list(APPEND CMAKE_PREFIX_PATH "${NB_DIR}")
  find_package(nanobind CONFIG REQUIRED)
  nanobind_add_module(${PYTHON_EXT_NAME} ${PROJECT_SOURCE_DIR}/python/shazam/bind.cc)
  target_link_libraries(${PYTHON_EXT_NAME} PRIVATE ${PROJECT_NAME})
  install(TARGETS ${PYTHON_EXT_NAME} LIBRARY DESTINATION ${PROJECT_NAME})
endif()
