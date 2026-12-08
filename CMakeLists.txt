cmake_minimum_required(VERSION 3.20)

################################################################################
# Global configuration types
################################################################################
set(CMAKE_CONFIGURATION_TYPES
    "Debug"
    "Release"
    CACHE STRING "" FORCE
)

################################################################################
# Global compiler options
################################################################################
if(MSVC)
    # remove default flags provided with CMake for MSVC
    set(CMAKE_CXX_FLAGS "")
    set(CMAKE_CXX_FLAGS_DEBUG "")
    set(CMAKE_CXX_FLAGS_RELEASE "")
endif()

################################################################################
# Global linker options
################################################################################
if(MSVC)
    # remove default flags provided with CMake for MSVC
    set(CMAKE_EXE_LINKER_FLAGS "")
    set(CMAKE_MODULE_LINKER_FLAGS "")
    set(CMAKE_SHARED_LINKER_FLAGS "")
    set(CMAKE_STATIC_LINKER_FLAGS "")
    set(CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS}")
    set(CMAKE_MODULE_LINKER_FLAGS_DEBUG "${CMAKE_MODULE_LINKER_FLAGS}")
    set(CMAKE_SHARED_LINKER_FLAGS_DEBUG "${CMAKE_SHARED_LINKER_FLAGS}")
    set(CMAKE_STATIC_LINKER_FLAGS_DEBUG "${CMAKE_STATIC_LINKER_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS_RELEASE "${CMAKE_EXE_LINKER_FLAGS}")
    set(CMAKE_MODULE_LINKER_FLAGS_RELEASE "${CMAKE_MODULE_LINKER_FLAGS}")
    set(CMAKE_SHARED_LINKER_FLAGS_RELEASE "${CMAKE_SHARED_LINKER_FLAGS}")
    set(CMAKE_STATIC_LINKER_FLAGS_RELEASE "${CMAKE_STATIC_LINKER_FLAGS}")
endif()

## Change default oneMKL interface
set(MKL_INTERFACE lp64)

## On Linux, GCC/Clang use the GNU OpenMP runtime (libgomp):
## MKL must use the same runtime to avoid mixing two OpenMP libraries
if(NOT WIN32)
    set(MKL_THREADING gnu_thread)
endif()

## specify the C++ standard
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED True)

set(PROJECT_NAME Giraffe)
## Project name and version
project(Giraffe VERSION 2.0.137 LANGUAGES CXX)

## Single-configuration generators (Makefiles/Ninja on Linux and macOS):
## build in Release when no build type is given
get_property(GIRAFFE_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT GIRAFFE_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

## Change startup project to Giraffe
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Giraffe)


## If true, the computer must have oneMKL installed,
# Otherwise, it is assumed that MKL DLLs will be used in .exe
# directory or its folder is already added to system path
option(USE_oneMKL "MKL -> oneMKL from Intel oneAPI" ON)

################################################################################
# Dependencies
################################################################################
#-- oneMKL
find_package(MKL CONFIG REQUIRED)

#-- OpenMP
if(NOT MSVC)
    find_package(OpenMP REQUIRED)
endif()

#-- Eigen and exprtk (header-only)
#   First choice: the copies cloned by install_dependencies into ./dependencies
#   Second choice (Linux/macOS): Eigen installed in the system (apt/brew)
set(EIGEN_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/dependencies/eigen")
if(NOT EXISTS "${EIGEN_INCLUDE_DIR}/Eigen/Dense")
    find_package(Eigen3 3.3 REQUIRED NO_MODULE)
    get_target_property(EIGEN_INCLUDE_DIR Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
endif()
set(EXPRTK_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/dependencies/exprtk")

#-- arpack-ng
if(WIN32)
    # Windows: package built by vcpkg inside ./dependencies (unchanged)
    set(ARPACK_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/dependencies/vcpkg/packages/arpack-ng_x64-windows/include/arpack")
    set(ARPACK_LIBRARY     "${CMAKE_CURRENT_SOURCE_DIR}/dependencies/vcpkg/packages/arpack-ng_x64-windows/lib/libarpack.lib")
else()
    # Linux/macOS: arpack-ng installed in the system (apt, dnf, brew...)
    find_path(ARPACK_INCLUDE_DIR arpack.hpp PATH_SUFFIXES arpack arpack-ng REQUIRED)
    find_library(ARPACK_LIBRARY NAMES arpack REQUIRED)
endif()

## Organize files in solution explorer with a "filter tree"
FILE(GLOB_RECURSE files
	${CMAKE_CURRENT_SOURCE_DIR}/src/*.h
	${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp
	)
#-- Create the tree in the VS solution explorer
set(TREE_FILES ${files})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES ${TREE_FILES})

## Other files to include in Visual Studio solution explorer
if(MSVC)
    set(FILES_TO_ADD README.md install_dependencies.bat build.bat)
else()
    set(FILES_TO_ADD "")
endif()

################################################################################
# Target
################################################################################
add_executable(${PROJECT_NAME} ${TREE_FILES} ${FILES_TO_ADD})
set(ROOT_NAMESPACE Giraffe)

set_target_properties(${PROJECT_NAME} PROPERTIES
    INTERPROCEDURAL_OPTIMIZATION_RELEASE "TRUE"
)

################################################################################
# Include directories
################################################################################
target_include_directories(${PROJECT_NAME} PUBLIC
	$<TARGET_PROPERTY:MKL::MKL,INTERFACE_INCLUDE_DIRECTORIES> # oneMKL
	${EXPRTK_INCLUDE_DIR}
	${EIGEN_INCLUDE_DIR}
	${ARPACK_INCLUDE_DIR}
)

target_link_libraries(${PROJECT_NAME}
PUBLIC
	$<LINK_ONLY:MKL::MKL>
	${ARPACK_LIBRARY}
	)

if(NOT MSVC)
    target_link_libraries(${PROJECT_NAME} PUBLIC OpenMP::OpenMP_CXX)
endif()

################################################################################
# Compile definitions
################################################################################
if(MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE
        "_CRT_SECURE_NO_WARNINGS;"
        "_MBCS"
    )
endif()

################################################################################
# Compile options
################################################################################
target_compile_options(${PROJECT_NAME}
  PUBLIC
	$<TARGET_PROPERTY:MKL::MKL,INTERFACE_COMPILE_OPTIONS>
	)

if(MSVC)
    # Visual Studio (unchanged)
    target_compile_options(${PROJECT_NAME} PRIVATE
        /W3
        $<$<CONFIG:Debug>:/Od /sdl /bigobj>
        $<$<CONFIG:Release>:/O2 /Oi /sdl- /Gy>
        /MP
        /openmp
    )
else()
    # GCC / Clang (Linux and macOS)
    target_compile_options(${PROJECT_NAME} PRIVATE
        -Wall
        $<$<CONFIG:Debug>:-O0 -g>
        $<$<CONFIG:Release>:-O2>
    )
endif()


## Visual Studio specific settings
if (MSVC)
	# Change the Visual Studio working directory
	set_target_properties(${PROJECT_NAME} PROPERTIES
		VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endif()
