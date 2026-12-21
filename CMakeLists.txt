cmake_minimum_required(VERSION 3.20...3.31)

# The version is defined once, in the C header
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/thebes/thebes_c.h" THEBES_VERSION_LINES REGEX "^#define THEBES_(VERSION_(MAJOR|MINOR|PATCH)|ABI_VERSION) ")
foreach(_part VERSION_MAJOR VERSION_MINOR VERSION_PATCH ABI_VERSION)
  string(REGEX MATCH "THEBES_${_part} ([0-9]+)" _match "${THEBES_VERSION_LINES}")
  if(NOT _match)
    message(FATAL_ERROR "THEBES_${_part} not found in include/thebes/thebes_c.h")
  endif()
  set(THEBES_${_part} ${CMAKE_MATCH_1})
endforeach()
project(thebes VERSION ${THEBES_VERSION_MAJOR}.${THEBES_VERSION_MINOR}.${THEBES_VERSION_PATCH} LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(THEBES_BUILD_TESTS "Build unit and validation tests" ON)
option(THEBES_BUILD_CAPI "Build the dynamic library with the C API (thebes.dll, libthebes.so, libthebes.dylib)" ON)
option(THEBES_BUILD_PYTHON "Build the pybind11 Python module" OFF)
option(THEBES_USE_OPENMP "Parallelize spectrum loops with OpenMP" ON)
option(THEBES_STATIC_CRT "Link the MSVC runtime statically (use with THEBES_BUILD_TESTS=OFF)" OFF)
option(THEBES_DEV_WARNINGS "Stricter compiler warnings, treated as errors (development and CI)" OFF)

# Warnings of THEBES's own targets: the usual set, or with THEBES_DEV_WARNINGS a stricter one that stops the build
function(thebes_warnings target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W3 $<$<BOOL:${THEBES_DEV_WARNINGS}>:/WX>)
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra)
    if(THEBES_DEV_WARNINGS)
      target_compile_options(${target} PRIVATE -Wpedantic -Wshadow -Wcast-align -Wformat=2 -Wimplicit-fallthrough -Werror
        $<$<COMPILE_LANGUAGE:CXX>:-Wnon-virtual-dtor -Wold-style-cast -Woverloaded-virtual -Wdouble-promotion>)
    endif()
  endif()
endfunction()

if(THEBES_STATIC_CRT)
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()

include(GNUInstallDirs)

# Eigen 3.4: an installed package if there is one (-DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON skips it), otherwise the 3.4.0
# release from its repository, checked against the commit of the release
find_package(Eigen3 3.4 CONFIG QUIET)
if(TARGET Eigen3::Eigen)
  if(Eigen3_VERSION VERSION_GREATER_EQUAL 4)
    message(WARNING "THEBES: using Eigen ${Eigen3_VERSION}; THEBES is validated with Eigen 3.4 (-DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON "
                    "downloads it)")
  endif()
else()
  include(FetchContent)
  set(THEBES_EIGEN_COMMIT 3147391d946bb4b6c68edd901f2add6ac1f31f8c)
  # SOURCE_SUBDIR without a CMakeLists.txt gets the headers without adding Eigen's own project
  FetchContent_Declare(eigen GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git GIT_TAG 3.4.0 GIT_SHALLOW TRUE
    SOURCE_SUBDIR thebes-headers-only)
  FetchContent_MakeAvailable(eigen)
  find_package(Git QUIET)
  if(GIT_FOUND AND EXISTS "${eigen_SOURCE_DIR}/.git")
    execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse HEAD WORKING_DIRECTORY "${eigen_SOURCE_DIR}" OUTPUT_VARIABLE _eigen_head
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(NOT _eigen_head STREQUAL THEBES_EIGEN_COMMIT)
      message(FATAL_ERROR "THEBES: the downloaded Eigen 3.4.0 is commit ${_eigen_head}, not ${THEBES_EIGEN_COMMIT}")
    endif()
  endif()
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  target_include_directories(Eigen3::Eigen INTERFACE ${eigen_SOURCE_DIR})
  message(STATUS "THEBES: Eigen 3.4.0 downloaded")
endif()

add_library(thebes_core STATIC
  src/version.cpp
  src/parallel.cpp
  src/quadrature.cpp
  src/incident.cpp
  src/geometry.cpp
  src/bessel_products.cpp
  src/mode_matrix.cpp
  src/pq.cpp
  src/cross_sections.cpp
  src/solve.cpp
  src/field_coeffs.cpp
  src/materials.cpp
  src/fields.cpp
  src/scattering_matrix.cpp
  src/orientation.cpp
)
target_include_directories(thebes_core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
set_target_properties(thebes_core PROPERTIES EXPORT_NAME core)
add_library(thebes::core ALIAS thebes_core)
target_link_libraries(thebes_core PUBLIC Eigen3::Eigen)
set_target_properties(thebes_core PROPERTIES POSITION_INDEPENDENT_CODE ON CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON)
if(MSVC)
  target_compile_options(thebes_core PUBLIC /bigobj /permissive- /utf-8)
  target_compile_definitions(thebes_core PUBLIC _USE_MATH_DEFINES NOMINMAX)
endif()
thebes_warnings(thebes_core)
# No fused multiply-add contraction, so that results are the same on every processor
if(NOT MSVC)
  target_compile_options(thebes_core PUBLIC $<BUILD_INTERFACE:-ffp-contract=off>)
endif()

if(THEBES_USE_OPENMP)
  # Apple Clang has no OpenMP of its own: use libomp from Homebrew or MacPorts
  if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang" AND NOT OpenMP_CXX_FLAGS)
    execute_process(COMMAND brew --prefix libomp OUTPUT_VARIABLE THEBES_BREW_LIBOMP OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    set(THEBES_LIBOMP_HINTS ${THEBES_BREW_LIBOMP} /opt/homebrew/opt/libomp /usr/local/opt/libomp /opt/local)
    find_path(THEBES_LIBOMP_INCLUDE omp.h HINTS ${THEBES_LIBOMP_HINTS} PATH_SUFFIXES include include/libomp)
    find_library(THEBES_LIBOMP_LIBRARY omp HINTS ${THEBES_LIBOMP_HINTS} PATH_SUFFIXES lib lib/libomp)
    if(THEBES_LIBOMP_INCLUDE AND THEBES_LIBOMP_LIBRARY)
      set(OpenMP_CXX_FLAGS "-Xclang -fopenmp -I${THEBES_LIBOMP_INCLUDE}" CACHE STRING "OpenMP flags for Apple Clang" FORCE)
      set(OpenMP_CXX_LIB_NAMES omp CACHE STRING "OpenMP libraries for Apple Clang" FORCE)
      set(OpenMP_omp_LIBRARY ${THEBES_LIBOMP_LIBRARY} CACHE FILEPATH "libomp for Apple Clang" FORCE)
    endif()
  endif()
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(thebes_core PUBLIC OpenMP::OpenMP_CXX)
    target_compile_definitions(thebes_core PUBLIC THEBES_HAVE_OPENMP)
    message(STATUS "THEBES: OpenMP enabled (${OpenMP_CXX_FLAGS})")
  else()
    message(WARNING "THEBES: OpenMP not found; spectra and scattering matrices will run on one core")
  endif()
endif()

if(THEBES_BUILD_CAPI)
  add_library(thebes SHARED src/capi/thebes_c.cpp)
  target_link_libraries(thebes PRIVATE thebes_core)
  target_include_directories(thebes PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
                                           $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
  target_compile_definitions(thebes PRIVATE THEBES_CAPI_EXPORTS)
  set_target_properties(thebes PROPERTIES CXX_VISIBILITY_PRESET hidden VERSION ${PROJECT_VERSION} SOVERSION ${THEBES_ABI_VERSION}
                                          EXPORT_NAME capi)
  add_library(thebes::capi ALIAS thebes)
  thebes_warnings(thebes)
endif()

# Installation (not for Python wheels, which install only the module): the C API library, the C and C++ headers, the static C++
# library, the Free Pascal unit and a CMake package, used with find_package(thebes) and the targets thebes::capi and thebes::core
if(NOT SKBUILD)
  include(CMakePackageConfigHelpers)
  set(THEBES_INSTALL_TARGETS thebes_core)
  if(THEBES_BUILD_CAPI)
    list(APPEND THEBES_INSTALL_TARGETS thebes)
    install(FILES bindings/pascal/thebes_api.pas DESTINATION ${CMAKE_INSTALL_DATADIR}/thebes/pascal)
  endif()
  install(TARGETS ${THEBES_INSTALL_TARGETS} EXPORT thebesTargets
          RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
          ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(DIRECTORY include/thebes DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} FILES_MATCHING PATTERN "*.h" PATTERN "*.hpp")
  install(FILES LICENSE NOTICE.md README.md CHANGES.md DESTINATION ${CMAKE_INSTALL_DOCDIR})
  set(THEBES_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/thebes)
  install(EXPORT thebesTargets NAMESPACE thebes:: DESTINATION ${THEBES_CMAKE_DIR})
  set(THEBES_CONFIG_OPENMP FALSE)
  if(OpenMP_CXX_FOUND)
    set(THEBES_CONFIG_OPENMP TRUE)
  endif()
  configure_package_config_file(cmake/thebesConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/thebesConfig.cmake INSTALL_DESTINATION ${THEBES_CMAKE_DIR})
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/thebesConfigVersion.cmake COMPATIBILITY SameMajorVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/thebesConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/thebesConfigVersion.cmake
          DESTINATION ${THEBES_CMAKE_DIR})
endif()

if(THEBES_BUILD_PYTHON)
  add_subdirectory(python)
endif()

if(THEBES_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
