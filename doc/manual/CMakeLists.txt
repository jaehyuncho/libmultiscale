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

set(Boost_USE_MULTITHREADED      OFF)
find_package(Boost COMPONENTS filesystem system regex REQUIRED)

SET(parser_doc_SRC 
libmultiscale_doc_parser.cc
generate_latex.cc
main.cc
)

if(Boost_FOUND)
  include_directories(${Boost_INCLUDE_DIRS})
  ADD_EXECUTABLE(parser_doc ${parser_doc_SRC})
  TARGET_LINK_LIBRARIES(parser_doc ${Boost_LIBRARIES})
endif()

find_package(Inkscape REQUIRED)
if (NOT INKSCAPE_FOUND)
  message(FATAL_ERROR "Documentation cannot be built without Inkscape installed")
endif()
mark_as_advanced(INKSCAPE CONVERT)


find_program(rubber "rubber")
mark_as_advanced(rubber)

if(NOT rubber)
  message(FATAL_ERROR "Documentation cannot be built without rubber installed")
endif()

find_program(latex2html "latex2html")
mark_as_advanced(latex2html)
if(NOT latex2html)
  message(FATAL_ERROR "Documentation cannot be built without latex2html installed")
endif()


set(file_list_source_files "${CMAKE_CURRENT_BINARY_DIR}/list_source_files")
file(WRITE "${file_list_source_files}" "")

package_get_all_source_files(
  LIBMULTISCALE_SRCS
  LIBMULTISCALE_PUBLIC_HDRS
  LIBMULTISCALE_PRIVATE_HDRS
  )

set(LIBMULTISCALE_DEPEND_FILES ${LIBMULTISCALE_SRCS} ${LIBMULTISCALE_PUBLIC_HDRS} ${LIBMULTISCALE_PRIVATE_HDRS})
foreach(_file ${LIBMULTISCALE_DEPEND_FILES})
  file(APPEND "${file_list_source_files}"
    "${_file}
")
endforeach()

include_directories(${PROJECT_BINARY_DIR}/src/)

set(MANUAL_HTML_OUTPUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/manual_html)
set(MANUAL_HTML_OUTPUT ${MANUAL_HTML_OUTPUT_DIR}/manual_html.html)
set(MANUAL_OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/manual.pdf)
set(GENERATED_TEX ${CMAKE_CURRENT_BINARY_DIR}/manual-generated.tex)

set(LATEX_SOURCE ${CMAKE_CURRENT_BINARY_DIR}/latex)

file(GLOB list_images 
  "${CMAKE_CURRENT_SOURCE_DIR}/images/*.svg"
  "${CMAKE_CURRENT_SOURCE_DIR}/images/*.png"
  "${CMAKE_CURRENT_SOURCE_DIR}/images/*.jpg"
)

file(GLOB list_tex 
  "${CMAKE_CURRENT_SOURCE_DIR}/*.tex"
  "${CMAKE_CURRENT_SOURCE_DIR}/*.cls"
  "${CMAKE_CURRENT_SOURCE_DIR}/*.sty"
)

file(COPY 
  ${list_tex}
  DESTINATION ${CMAKE_CURRENT_BINARY_DIR}
)
file(COPY
  ${list_images}
  DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/images/
)

file(GLOB list_svgs "${CMAKE_CURRENT_BINARY_DIR}/images/*.svg")
foreach(pic ${list_svgs})
  get_filename_component(path ${pic} PATH)
  get_filename_component(name ${pic} NAME_WE)
  list(APPEND list_pngs ${path}/${name}.png)
endforeach()

inkscape_generate_png_from_svg(${list_svgs})

add_custom_command(
  OUTPUT ${GENERATED_TEX}
  COMMAND ./parser_doc ${file_list_source_files}
  DEPENDS parser_doc ${LIBMULTISCALE_DEPEND_FILES} ${list_pngs}
  )

add_custom_target(libmultiscale-doc-tex DEPENDS ${GENERATED_TEX})

add_custom_command(
  OUTPUT ${MANUAL_OUTPUT}
  COMMAND cp ${list_tex} ${CMAKE_CURRENT_BINARY_DIR}/
  COMMAND rm -f manual.out
  COMMAND rm -f manual.aux
  COMMAND ${rubber} -d manual
  DEPENDS libmultiscale-doc-tex ${GENERATED_TEX} ${LIBMULTISCALE_DEPEND_FILES} ${list_images} manual.tex syntax.tex chapters.tex
  )

add_custom_command(
  OUTPUT ${MANUAL_HTML_OUTPUT}
  COMMAND cp ${list_tex} ${CMAKE_CURRENT_BINARY_DIR}/
  COMMAND rm -fr manual_html
  COMMAND ${rubber} -d manual_html.tex
  COMMAND ${latex2html} manual_html.tex 2>&1 > /dev/null | grep -v "No implementation found for"
  COMMAND rm manual_html.pdf
  DEPENDS libmultiscale-doc-tex ${GENERATED_TEX} ${list_images} ${LIBMULTISCALE_DEPEND_FILES} manual_html.tex syntax.tex chapters.tex 
  )

add_custom_target(libmultiscale-doc-pdf ALL DEPENDS ${MANUAL_OUTPUT})
add_custom_target(libmultiscale-doc-html ALL DEPENDS ${MANUAL_HTML_OUTPUT})


install(DIRECTORY ${MANUAL_OUTPUT_DIR}
  DESTINATION share/libmultiscale-${libmultiscale_VERSION}/doc)
