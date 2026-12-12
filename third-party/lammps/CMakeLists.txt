#===============================================================================
# CMake Project
#===============================================================================
cmake_minimum_required(VERSION 2.8)
project(LAMMPS)

enable_language(CXX)
enable_language(Fortran)

#===============================================================================
# Misc. config for cmake
#===============================================================================
set(LAMMPS_CMAKE_DIR "${PROJECT_SOURCE_DIR}/cmake")
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${PROJECT_SOURCE_DIR}/cmake")
set(BUILD_SHARED_LIBS ON CACHE BOOL "Build shared libraries.")

#===============================================================================
# Version Number
#===============================================================================
# LAMMPS version number. An even minor number corresponds to releases.
set(LAMMPS_MAJOR_VERSION 1)
set(LAMMPS_MINOR_VERSION 0)
set(LAMMPS_BUILD_VERSION 0)

#===============================================================================
# Compilation options handling
#===============================================================================
macro(_get_flags_message type desc)
  if(${type} MATCHES "C..")
    set(${desc} "Flags used by the compiler during all build types.")
  elseif(${type} MATCHES "EXE_LINKER")
    set(${desc} "Flags used by the linker.")
  elseif(${type} MATCHES "SHARED_LINKER")
    set(${desc} "Flags used by the linker during the creation of dll's.")
  endif()
endmacro()

#===============================================================================

macro(add_flags type flag)
  string(TOUPPER ${type} _type)
  set(_var CMAKE_${_type}_FLAGS)
  _get_flags_message(${_type} _desc)
  if(NOT ${_var} MATCHES "${flag}")
    set(${_var} "${flag} ${${_var}}" CACHE STRING ${_desc} FORCE)
  endif()
endmacro()

#===============================================================================
# Options
#===============================================================================

add_flags(cxx -Wall)
add_flags(cxx -fPIC)
add_flags(SHARED_LINKER -fPIC)
if (CMAKE_CXX_COMPILER_ID MATCHES "Intel")
  add_flags(cxx -vec-report=0)
endif()

#===============================================================================
# EXTERNAL packages 
#===============================================================================

#find_package(FFTW REQUIRED)
#if (FFTW_FOUND)
#  add_definitions(-DFFT_FFTW)
#  list(APPEND LAMMPS_INCLUDE_DIRS ${FFTW_INCLUDE_PATH})
#  list(APPEND LAMMPS_EXTERNAL_LIBRARIES ${FFTW_LIBRARIES})
#endif (FFTW_FOUND)
add_definitions(-DFFT_NONE)

find_package(MPI REQUIRED)
if (MPI_FOUND)
  list(APPEND LAMMPS_INCLUDE_DIRS ${MPI_INCLUDE_PATH})
  list(APPEND LAMMPS_EXTERNAL_LIBRARIES ${MPI_LIBRARIES})
endif (MPI_FOUND)

option(LAMMPS_ZLIB "Activate the ZLIB compression feature" OFF)
if (LAMMPS_ZLIB)
  find_package(ZLIB REQUIRED)
  add_definitions(-DLAMMPS_GZIP)
  list(APPEND LAMMPS_EXTERNAL_LIBRARIES ${ZLIB_LIBRARIES})
endif(LAMMPS_ZLIB)

find_package(MPI REQUIRED)
if (MPI_FOUND)
  list(APPEND LAMMPS_INCLUDE_DIRS ${MPI_INCLUDE_PATH})
  list(APPEND LAMMPS_EXTERNAL_LIBRARIES ${MPI_LIBRARIES})
endif (MPI_FOUND)

option(LAMMPS_MEAM "activate meam potential" ON)
option(LAMMPS_COLLECT_FORCES "activate the force subset collection compute developped by Peter Spijker" OFF)


#===============================================================================
# LAMMPS 
#===============================================================================

# Tweak for when LAMMPS is a subproject
if(NOT LAMMPS_TARGETS_EXPORT)
  set(LAMMPS_TARGETS_EXPORT LAMMPSDepends)
endif()


add_subdirectory(lib)
add_subdirectory(src)

set(TMP ${LAMMPS_INCLUDE_DIRS})
set(LAMMPS_INCLUDE_DIRS ${TMP} CACHE INTERNAL "internal include directories to build lammps")

