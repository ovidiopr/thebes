find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)

pybind11_add_module(_core MODULE ${PROJECT_SOURCE_DIR}/src/python/module.cpp)
target_link_libraries(_core PRIVATE thebes_core)
thebes_warnings(_core)

if(SKBUILD)
  install(TARGETS _core LIBRARY DESTINATION thebes RUNTIME DESTINATION thebes)
else()
  # Development layout: build/python/thebes holds the extension and the package sources
  set(PYPKG ${CMAKE_BINARY_DIR}/python/thebes)
  set_target_properties(_core PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${PYPKG} LIBRARY_OUTPUT_DIRECTORY_RELEASE ${PYPKG}
                                         RUNTIME_OUTPUT_DIRECTORY ${PYPKG} RUNTIME_OUTPUT_DIRECTORY_RELEASE ${PYPKG})
  add_custom_command(TARGET _core POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${CMAKE_CURRENT_SOURCE_DIR}/thebes/__init__.py ${CMAKE_CURRENT_SOURCE_DIR}/thebes/utils.py ${PYPKG})
endif()
