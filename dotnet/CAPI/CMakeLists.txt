cmake_minimum_required(VERSION 3.16 FATAL_ERROR)
set(TARGET_NAME LNLibCApi)
project(${TARGET_NAME})

file(GLOB_RECURSE SRC_FILES
    LIST_DIRECTORIES false
    *.cpp
    *.h
)

foreach(FILE_PATH IN LISTS SRC_FILES)
    file(RELATIVE_PATH REL_PATH "${CMAKE_CURRENT_SOURCE_DIR}" "${FILE_PATH}")
    string(REPLACE "/" "\\" GROUP_PATH "${REL_PATH}")
    get_filename_component(DIR_PART "${REL_PATH}" PATH)
    
    if(DIR_PART STREQUAL "")
        source_group("" FILES "${FILE_PATH}")
    else()
        string(REPLACE "/" "\\" GROUP_NAME "${DIR_PART}")
        source_group("${GROUP_NAME}" FILES "${FILE_PATH}")
    endif()
endforeach()

add_library(${TARGET_NAME} SHARED ${SRC_FILES})

target_include_directories(${TARGET_NAME} 
    PUBLIC 
        ${CMAKE_CURRENT_SOURCE_DIR}/../../src/LNLib/include
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(${TARGET_NAME} LNLib)
add_dependencies(${TARGET_NAME} LNLib)
# PRIVATE, and a macro of its own (see include/CAPIDefinitions.h).
#
# This target both exports its LNLIB_* C functions and consumes the LNLib shared
# library, so it needs "dllexport" for its own symbols and "dllimport" for
# LNLib's. Keying both off LNLIB_HOME made every LNLib class dllexport inside
# these translation units. It also used to be PUBLIC, which propagated
# LNLIB_HOME to any downstream CMake target linking LNLibCApi.
target_compile_definitions(${TARGET_NAME} PRIVATE LNLIB_CAPI_BUILD)