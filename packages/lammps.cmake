#===============================================================================
# @file   lammps.cmake
#
# @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
# @author Nicolas Richart <nicolas.richart@epfl.ch>
#
# @date   Mon Oct 28 19:23:14 2013
#
# @brief  LAMMPS package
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

package_declare(LAMMPS EXTERNAL
  DESCRIPTION "LAMMPS support"
  SYSTEM OFF
  DEFAULT OFF
  )

package_get_name(LAMMPS _pkg_name)
_package_use_system(${_pkg_name} _use_system)

if(NOT ${_use_system})
  _package_get_option_name(${_pkg_name} _option_name)
  if(${_option_name})

    set(LAMMPS_TARGETS_EXPORT LibMultiScaleLibraryDepends)
    
    #      if (LIBMULTISCALE_USE_ZLIB)
    #	option(LAMMPS_ZLIB "Activate the ZLIB compression feature" ON)    
    #      endif()
    
    add_subdirectory(third-party/lammps)
    set_target_properties(lmp_${LAMMPS_ARCH} PROPERTIES COMPILE_FLAGS "-w")
    
    foreach(_var ${_cache_variables})
      if(_var MATCHES "^LAMMPS_")
        mark_as_advanced(${_var})
      endif()
    endforeach()

    _package_set_libraries(${_pkg_name} lmp_${LAMMPS_ARCH})
    _package_set_include_dir(${_pkg_name} ${LAMMPS_INCLUDE_DIRS})

    package_add_to_export_list(LAMMPS lmp_${LAMMPS_ARCH} meam)
  endif()
else()
  add_optional_external_package(LAMMPS "Plugin LAMMPS for MD" FALSE FOUND LAMMPS)
endif()
