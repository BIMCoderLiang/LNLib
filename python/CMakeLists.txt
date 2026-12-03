cmake_minimum_required(VERSION 3.16 FATAL_ERROR)
set(TARGET_NAME PyLNLib)
project(${TARGET_NAME} LANGUAGES CXX)

# CMAKE_CXX_STANDARD is the portable way to select the language standard.
# `add_compile_options(-std=c++17)` was silently ignored by MSVC (D9002) and
# duplicated the setting below.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_CONFIGURATION_TYPES "Debug;Release;RelWithDebInfo" CACHE STRING "" FORCE)
set_property(GLOBAL PROPERTY USE_FOLDERS ON)
set_property(GLOBAL PROPERTY PREDEFINED_TARGETS_FOLDER "CMakePredefinedTargets")

# A Python extension is a MODULE, not a SHARED library: it must not get an
# import library or a soname, and its file name must match the module name
# exactly (no "lib" prefix, platform-specific suffix).
add_library(${TARGET_NAME} MODULE "")
set_target_properties(${TARGET_NAME} PROPERTIES PREFIX "")
if(WIN32)
    set_target_properties(${TARGET_NAME} PROPERTIES SUFFIX ".pyd")
endif()

# Development.Module describes a Python *extension* and must not pull libpython
# into the link (that only matters for embedding). It requires CMake 3.18, so
# fall back to the older Development component when running on 3.16/3.17.
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.18)
    find_package(Python 3 REQUIRED COMPONENTS Interpreter Development.Module)
    set(PYLNLIB_PYTHON_LIBRARY Python::Module)
else()
    find_package(Python 3 REQUIRED COMPONENTS Interpreter Development)
    set(PYLNLIB_PYTHON_LIBRARY Python::Python)
endif()
message(STATUS "PyLNLib: Python ${Python_VERSION} (${Python_EXECUTABLE})")

# The vendored pybind11 headers are a git submodule; a missing checkout used to
# surface only as an obscure compile error inside pybind11 itself.
set(PYBIND11_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/pybind11/include)
if(NOT EXISTS "${PYBIND11_INCLUDE_DIR}/pybind11/pybind11.h")
    message(FATAL_ERROR
        "pybind11 headers not found at ${PYBIND11_INCLUDE_DIR}.\n"
        "Initialise the submodule first: git submodule update --init --recursive")
endif()
message(STATUS "PyLNLib: pybind11 headers at ${PYBIND11_INCLUDE_DIR}")

file(GLOB_RECURSE SRC_FILES
    LIST_DIRECTORIES false
    src/*.cpp
    src/*.h
)

foreach(FILE_PATH IN LISTS SRC_FILES)
    file(RELATIVE_PATH REL_PATH "${CMAKE_CURRENT_SOURCE_DIR}/src" "${FILE_PATH}")
    get_filename_component(DIR_PART "${REL_PATH}" PATH)
    
    if(DIR_PART STREQUAL "")
        source_group("" FILES "${FILE_PATH}")
    else()
        string(REPLACE "/" "\\" GROUP_NAME "${DIR_PART}")
        source_group("${GROUP_NAME}" FILES "${FILE_PATH}")
    endif()
endforeach()

target_sources(${TARGET_NAME} PRIVATE ${SRC_FILES})

target_include_directories(${TARGET_NAME} 
    PRIVATE 
        ${CMAKE_CURRENT_SOURCE_DIR}/../src/LNLib/include
        ${Python_INCLUDE_DIRS}
        ${PYBIND11_INCLUDE_DIR}
)

# NOTE: LNLIB_HOME is deliberately NOT defined here. This module *consumes* the
# LNLib shared library, so LNLIB_EXPORT must expand to dllimport in these
# translation units. Defining LNLIB_HOME made every LNLib class dllexport, which
# is what produced the C4251/C4273 warnings inside the bindings.

target_link_libraries(${TARGET_NAME} PRIVATE LNLib)
add_dependencies(${TARGET_NAME} LNLib)
target_link_libraries(${TARGET_NAME} PRIVATE ${PYLNLIB_PYTHON_LIBRARY})

# Installed next to the shared library; point PYTHONPATH (or copy the module
# into site-packages) to import it. Without this rule `cmake --install` shipped
# LNLib but silently dropped the Python module.
install(TARGETS ${TARGET_NAME}
        RUNTIME DESTINATION bin
        LIBRARY DESTINATION lib)
