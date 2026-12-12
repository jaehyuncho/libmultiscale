#Copyright EPFL and INRIA
#
#author : Guillaume ANCIAUX (guillaume.anciaux@epfl.ch, g.anciaux@laposte.net)
#
#The LibMultiScale is a C++ parallel framework for the multiscale
#coupling methods dedicated to material simulations. This framework
#provides an API which makes it possible to program coupled simulations
#and integration of already existing codes.
#
#This Project is done in a collaboration between
#EPFL within ENAC-LSMS (http://lsms.epfl.ch/) and
#INRIA Bordeaux, ScAlApplix (http://www.labri.fr/projet/scalapplix/).
#
#This software is governed by the CeCILL-C license under French law and
#abiding by the rules of distribution of free software.  You can  use,
#modify and/ or redistribute the software under the terms of the CeCILL-C
#license as circulated by CEA, CNRS and INRIA at the following URL
#"http://www.cecill.info".
#
#As a counterpart to the access to the source code and  rights to copy,
#modify and redistribute granted by the license, users are provided only
#with a limited warranty  and the software's author,  the holder of the
#economic rights,  and the successive licensors  have only  limited
#liability.
#
#In this respect, the user's attention is drawn to the risks associated
#with loading,  using,  modifying and/or developing or reproducing the
#software by the user in light of its specific status of free software,
#that may mean  that it is complicated to manipulate,  and  that  also
#therefore means  that it is reserved for developers  and  experienced
#professionals having in-depth computer knowledge. Users are therefore
#encouraged to load and test the software's suitability as regards their
#requirements in conditions enabling the security of their systems and/or
#data to be ensured and,  more generally, to use and operate it in the
#same conditions as regards security.
#
#The fact that you are presently reading this means that you have had
#knowledge of the CeCILL-C license and that you accept its terms.

include(LibMultiScaleTests)

package_get_all_include_directories(
  LIBMULTISCALE_INCLUDE_DIRS
  )

package_get_all_external_informations(
  LIBMULTISCALE_EXTERNAL_INCLUDE_DIR
  LIBMULTISCALE_EXTERNAL_LIBRARIES
)

list(APPEND LIBMULTISCALE_INCLUDE_DIRS ${CMAKE_BINARY_DIR}/src)

include_directories(${LIBMULTISCALE_INCLUDE_DIRS} ${LIBMULTISCALE_EXTERNAL_INCLUDE_DIR})
package_get_all_definitions(LIBMULTISCALE_DEFINITIONS)
foreach(_dep ${LIBMULTISCALE_DEFINITIONS})
  add_definitions(-D${_dep})
endforeach()

find_package(GMSH)

if (CMAKE_VERSION VERSION_LESS "3.0")
  get_property(AMEL_PATH TARGET AMEL PROPERTY LOCATION)
else()
  set (AMEL_PATH ../../../clients/AMEL)
endif()

get_filename_component(MPIBIN ${MPIEXEC} PATH)
set(MPIRUN ${MPIBIN}/mpirun)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/run_test.sh.in
  ${CMAKE_CURRENT_BINARY_DIR}/run_test.sh @ONLY)

add_subdirectory(migration)
add_subdirectory(parser)
add_subdirectory(coupling)
add_subdirectory(single_scale)
add_subdirectory(spatial_grid)

add_custom_target(TEST_REFERENCE
  COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/make_reference.sh
  )

option(LIBMULTISCALE_TESTS_CHECK_REFERENCE "Check reference or not" OFF)
if(LIBMULTISCALE_TESTS_CHECK_REFERENCE)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/untar_test_reference)
  add_custom_target(UNTAR_TEST_REFERENCE ALL
    COMMAND tar xfz reference.tar.gz -C untar_test_reference
    DEPENDS TEST_REFERENCE ${CMAKE_CURRENT_BINARY_DIR}/reference.tar.gz
    )
endif()

mark_as_advanced(LIBMULTISCALE_TESTS_CHECK_REFERENCE)