#Copyright EPFL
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


set(DOXYGEN_INPUT ${CMAKE_CURRENT_BINARY_DIR}/libmultiscale.dox)
set(DOXYGEN_OUTPUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/html)
set(DOXYGEN_OUTPUT ${DOXYGEN_OUTPUT_DIR}/index.html)

foreach(_file ${LIBMULTISCALE_DEPEND_FILES})
  list(APPEND LIBMULTISCALE_DOXYGEN_SOURCE_DIRS ${_file})
endforeach()

list(APPEND LIBMULTISCALE_DOXYGEN_SOURCE_DIRS ${PROJECT_BINARY_DIR}/src/)
string(REGEX REPLACE ";" " " LIBMULTISCALE_DOXYGEN_SOURCE_DIRS "${LIBMULTISCALE_DOXYGEN_SOURCE_DIRS}")
string(REGEX REPLACE ":" " " LIBMULTISCALE_DOXYGEN_DEFINTIONS "${LIBMULTISCALE_DEFINITIONS}")

make_directory(${DOXYGEN_OUTPUT_DIR})
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/libmultiscale.dox.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/libmultiscale.dox)

add_custom_command(
  OUTPUT ${DOXYGEN_OUTPUT}
  COMMAND ${CMAKE_COMMAND} -E echo "${DOXYGEN_EXECUTABLE} ${DOXYGEN_INPUT}"
  COMMAND ${CMAKE_COMMAND} -E echo_append "Building libmultiscale Documentation..."
  COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_INPUT}
  COMMAND ${CMAKE_COMMAND} -E echo "Done."
  DEPENDS ${DOXYGEN_INPUT}
  )

add_custom_target(libmultiscale-doc-doxygen ALL DEPENDS ${DOXYGEN_OUTPUT})

add_custom_target(libmultiscale-doc-doxygen-forced
  COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_INPUT}
  )

install(DIRECTORY ${DOXYGEN_OUTPUT_DIR}
  DESTINATION share/libmultiscale-${libmultiscale_VERSION}/doc)
