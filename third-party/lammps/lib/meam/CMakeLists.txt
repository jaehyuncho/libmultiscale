
set(meam_SRC 
  meam_data.F 
  meam_setup_done.F 
  meam_setup_global.F 
  meam_setup_param.F 
  meam_dens_init.F 
  meam_dens_final.F 
  meam_force.F 
  meam_cleanup.F
)

add_library(meam ${meam_SRC})

install(TARGETS meam
  EXPORT ${LAMMPS_TARGETS_EXPORT}
  LIBRARY DESTINATION lib COMPONENT shlib
  ARCHIVE DESTINATION lib COMPONENT shlib
  PUBLIC_HEADER DESTINATION include/lammps COMPONENT dev
  RUNTIME DESTINATION bin
  )
