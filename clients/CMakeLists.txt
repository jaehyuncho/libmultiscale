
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

option(LIBMULTISCALE_COMPACT_STATUS
  "Produce more compact and better readable status updates in libmultiscale" OFF)
mark_as_advanced(LIBMULTISCALE_COMPACT_STATUS)
if (LIBMULTISCALE_COMPACT_STATUS)
  add_definitions(-DUSE_COMPACT_STATUS)
endif (LIBMULTISCALE_COMPACT_STATUS)


set_source_files_properties(${RELEASE_FILE} PROPERTIES GENERATED 1)

add_executable(AMEL AMEL.cc ${RELEASE_FILE})
add_executable(AMELCG AMELCG.cc ${RELEASE_FILE})
add_executable(LMPOST LMPOST.cc ${RELEASE_FILE})

add_dependencies(AMEL RELEASE_INFO)
add_dependencies(AMELCG RELEASE_INFO)
add_dependencies(LMPOST RELEASE_INFO)

target_link_libraries(AMEL multiscale)
target_link_libraries(AMELCG multiscale)
target_link_libraries(LMPOST multiscale)

install(TARGETS AMEL AMELCG LMPOST
  EXPORT LibMultiScaleLibraryDepends
  RUNTIME DESTINATION bin COMPONENT client
  LIBRARY DESTINATION lib COMPONENT lib
  ARCHIVE DESTINATION lib COMPONENT lib
  PUBLIC_HEADER DESTINATION include/libmultiscale/ COMPONENT dev
  )
