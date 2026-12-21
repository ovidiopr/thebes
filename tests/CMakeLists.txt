# Catch2 3: an installed package if there is one, otherwise the v3.7.1 release
find_package(Catch2 3.4 CONFIG QUIET)
if(NOT TARGET Catch2::Catch2WithMain)
  include(FetchContent)
  FetchContent_Declare(Catch2 GIT_REPOSITORY https://github.com/catchorg/Catch2.git GIT_TAG v3.7.1 GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(Catch2)
  list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
  # its headers are not ours: no warnings from them
  foreach(_t Catch2 Catch2WithMain)
    get_target_property(_inc ${_t} INTERFACE_INCLUDE_DIRECTORIES)
    if(_inc)
      set_target_properties(${_t} PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${_inc}")
    endif()
  endforeach()
endif()
find_package(Threads REQUIRED)

add_executable(thebes_tests
  test_version.cpp
  test_parallel.cpp
  test_special.cpp
  test_quadrature.cpp
  test_angular.cpp
  test_incident.cpp
  test_incidence.cpp
  test_geometry.cpp
  test_tmatrix.cpp
  test_postprocessing.cpp
  test_near_field.cpp
  test_orientation.cpp
  test_estimate.cpp
)
target_link_libraries(thebes_tests PRIVATE thebes_core Catch2::Catch2WithMain Threads::Threads)
target_compile_definitions(thebes_tests PRIVATE THEBES_REFERENCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/reference")
thebes_warnings(thebes_tests)

include(Catch)
catch_discover_tests(thebes_tests)

# Programs that write the data of the validation figures (docs/validation); as tests they must run to the end. They write their
# files in build/tests/validation and are labelled "validation" (ctest -LE validation skips them)
set(THEBES_VALIDATION_DIR ${CMAKE_CURRENT_BINARY_DIR}/validation)
file(MAKE_DIRECTORY ${THEBES_VALIDATION_DIR})
foreach(prog lowlevel_dump validate_tmatrix scatmat_dump cylinder_compare spectra_dump)
  add_executable(${prog} ${prog}.cpp)
  target_link_libraries(${prog} PRIVATE thebes_core Catch2::Catch2)
  target_compile_definitions(${prog} PRIVATE THEBES_REFERENCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/reference")
  thebes_warnings(${prog})
  add_test(NAME validation_${prog} COMMAND ${prog} WORKING_DIRECTORY ${THEBES_VALIDATION_DIR})
  set_tests_properties(validation_${prog} PROPERTIES LABELS validation)
endforeach()

if(THEBES_BUILD_CAPI)
  enable_language(C)
  add_executable(capi_c_check capi_c_check.c)
  target_link_libraries(capi_c_check PRIVATE thebes)
  if(NOT MSVC)
    target_link_libraries(capi_c_check PRIVATE m)
  endif()
  thebes_warnings(capi_c_check)
  add_custom_command(TARGET capi_c_check POST_BUILD COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:thebes> $<TARGET_FILE_DIR:capi_c_check>)
  add_test(NAME capi_c_check COMMAND capi_c_check)
endif()

# The Python tests, on the module of this build, when it is built and pytest is installed
if(THEBES_BUILD_PYTHON)
  find_package(Python 3.10 COMPONENTS Interpreter)
  if(Python_Interpreter_FOUND)
    execute_process(COMMAND ${Python_EXECUTABLE} -c "import pytest" RESULT_VARIABLE _no_pytest OUTPUT_QUIET ERROR_QUIET)
    if(_no_pytest EQUAL 0)
      add_test(NAME python COMMAND ${Python_EXECUTABLE} -m pytest -q -p no:cacheprovider ${CMAKE_CURRENT_SOURCE_DIR}/python)
      set_tests_properties(python PROPERTIES ENVIRONMENT "PYTHEBES_BUILD=${CMAKE_BINARY_DIR}/python")
    else()
      message(STATUS "THEBES: pytest not found; the Python tests are not registered with ctest")
    endif()
  endif()
endif()

add_test(NAME pascal_constants COMMAND ${CMAKE_COMMAND} -DHEADER=${PROJECT_SOURCE_DIR}/include/thebes/thebes_c.h
         -DUNIT=${PROJECT_SOURCE_DIR}/bindings/pascal/thebes_api.pas -P ${CMAKE_CURRENT_SOURCE_DIR}/check_pascal_constants.cmake)
