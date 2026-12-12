#===============================================================================
# @file   akantu.cmake
#
# @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
# @author Till Junge <till.junge@epfl.ch>
# @author Nicolas Richart <nicolas.richart@epfl.ch>
#
# @date   Tue Jul 22 14:47:56 2014
#
# @brief  Akantu package
#
# @section LICENSE
#
# Copyright (©) 2010-2011 EPFL (Ecole Polytechnique Fédérale de Lausanne)
# Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
#
# LibMultiScale is free  software: you can redistribute it and/or  modify it under the
# terms  of the  GNU Lesser  General Public  License as  published by  the Free
# Software Foundation, either version 3 of the License, or (at your option) any
# later version.
#
# LibMultiScale is  distributed in the  hope that it  will be useful, but  WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
# A  PARTICULAR PURPOSE. See  the GNU  Lesser General  Public License  for more
# details.
#
# You should  have received  a copy  of the GNU  Lesser General  Public License
# along with LibMultiScale. If not, see <http://www.gnu.org/licenses/>.
#
#===============================================================================

package_declare(AKANTU EXTERNAL
  DESCRIPTION "Akantu support"
  SYSTEM OFF
  DEFAULT OFF
  )
package_get_name(AKANTU _pkg_name)
package_use_system(AKANTU _use_system)

if(NOT ${_use_system})
  package_get_option_name(AKANTU _option_name)
  if(${_option_name})

    set(AKANTU_TARGETS_EXPORT LibMultiScaleLibraryDepends)
    set(AKANTU_DISABLE_CPACK ON)
    set(AKANTU_USE_IOHELPER OFF CACHE BOOL "iohelper option in Akantu" FORCE)
    set(AKANTU_PARALLEL ON CACHE BOOL "Add parallel support in Akantu" FORCE)
    set(AKANTU_USE_LAPACK ON CACHE BOOL "Add lapack support in Akantu" FORCE)
    set(AKANTU_CORE_CXX11 ON CACHE BOOL "core package for Akantu" FORCE)

    # set the needed option to ON. Anciaux, do NOT comment this again
    set(AKANTU_IMPLICIT ON CACHE BOOL "Add the implicit support for Akantu" FORCE)
      
    add_subdirectory(third-party/akantu)
      
    get_cmake_property(_cache_variables CACHE_VARIABLES)

    # Set all akantu options as off and mark them as advanced
    mark_as_advanced(Akantu_DIR)
    foreach(_var ${_cache_variables})
      if(_var MATCHES "^AKANTU_")
        mark_as_advanced(${_var})
        get_property(_variable_type CACHE ${_var} PROPERTY TYPE)
        if("${_variable_type}" STREQUAL "BOOL")
          get_property(_variable_desc CACHE ${_var} PROPERTY HELPSTRING)
	  #          set(${_var} OFF CACHE BOOL ${_variable_desc} FORCE)
        endif()
      endif()
    endforeach()
      

    mark_as_advanced(SCOTCH_LIBRARY_METIS)
    package_set_libraries(AKANTU akantu)
    package_set_include_dir(AKANTU ${AKANTU_INCLUDE_DIRS})

    package_add_to_export_list(AKANTU akantu)
      
    if(AKANTU_EXCLUDE_SOURCE_FILES)
      set(_tmp "third-party/akantu/src/${AKANTU_EXCLUDE_SOURCE_FILES}")
      string(REPLACE ";" ";third-party/akantu/src/" _tmp "${_tmp}")
      list(APPEND _tmp ${LIBMULTISCALE_EXCLUDE_SOURCE_FILES})
      set(LIBMULTISCALE_EXCLUDE_SOURCE_FILES ${_tmp} CACHE INTERNAL "")
    endif()
      
    list(APPEND LIBMULTISCALE_TESTS_EXCLUDE_FILES ${AKANTU_TESTS_EXCLUDE_FILES})
    list(APPEND LIBMULTISCALE_DOC_EXCLUDE_FILES ${AKANTU_DOC_EXCLUDE_FILES})
    
  endif()
else()
  add_optional_external_package(Akantu "Plugin Akantu for continuum" TRUE FOUND Akantu)
endif()
