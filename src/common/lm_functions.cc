/**
 * @file   lm_functions.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:40:22 2014
 *
 * @brief  This file contains the global scope functions
 *
 * @section LICENSE
 *
 * Copyright (©) 2010-2011 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 * Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 *
 * LibMultiScale is free  software: you can redistribute it and/or  modify it under the
 * terms  of the  GNU Lesser  General Public  License as  published by  the Free
 * Software Foundation, either version 3 of the License, or (at your option) any
 * later version.
 *
 * LibMultiScale is  distributed in the  hope that it  will be useful, but  WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
 * A  PARTICULAR PURPOSE. See  the GNU  Lesser General  Public License  for more
 * details.
 *
 * You should  have received  a copy  of the GNU  Lesser General  Public License
 * along with LibMultiScale. If not, see <http://www.gnu.org/licenses/>.
 *
 */

#include "lm_common.hh"
#include "geometry.hh"
#include "lm_parser.hh"
#include <mpi.h>
#include "geometry_manager.hh"

__BEGIN_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */
// MPI macros
/* -------------------------------------------------------------------------- */
void loadMPI(int argc, char ** argv) {
  int myrank, world;
  MPI_Init (&argc,&argv);
  MPI_Comm_rank (MPI_COMM_WORLD, &myrank);
  lm_my_proc_id = (UInt)myrank;
  MPI_Comm_size (MPI_COMM_WORLD, &world);
  lm_world_size = (UInt) world;
}

void closeMPI(){
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize();
}

/* -------------------------------------------------------------------------- */
//environment macro
/* -------------------------------------------------------------------------- */

void loadENV() {
  char * varenv = lm_getenv("DEBUG_LEVEL");
  if (varenv) global_level = lm_atoi(varenv);
  else global_level = DBG_WARNING;
  varenv = lm_getenv("DEBUG_PROC");
  if (varenv) global_proc = lm_atoi(varenv);
  else global_proc = UINT_MAX;
  varenv = lm_getenv("DEBUG_PROC1");
  if (varenv) global_proc1 = lm_atoi(varenv);
  else global_proc1 = UINT_MAX;
  varenv = lm_getenv("DEBUG_PROC2");
  if (varenv) global_proc2 = lm_atoi(varenv);
  else global_proc2 = UINT_MAX;
  varenv = lm_getenv("DEBUG_START");
  if (varenv) start_dump = lm_atoi(varenv);
  else start_dump = 0;
  varenv = lm_getenv("DEBUG_END");
  if (varenv) end_dump = lm_atoi(varenv);
  else end_dump = UINT_MAX;
  varenv = lm_getenv("HOSTNAME");
  if (varenv) my_hostname = varenv;
  else my_hostname = "";
  varenv = lm_getenv("JOB_ID");
  if (varenv) lm_job_id = lm_atoi(varenv);
  else lm_job_id = lm_world_size;
  varenv = lm_getenv("PRINT_CRAP_TO_FILE");
  if (varenv) print_crap_to_file = true;
  else print_crap_to_file = false;
  varenv = lm_getenv("CREATE_SEG_FAULT");
  if (varenv) create_seg_fault = true;
  else create_seg_fault = false;
  varenv = lm_getenv("WAIT_ON_FATAL");
  if (varenv) wait_on_fatal = true;
  else wait_on_fatal = false;
  varenv = lm_getenv("WAIT_AT_STARTUP");
  if (varenv) wait_at_startup = lm_atoi(varenv);
  else wait_at_startup = UINT_MAX;
  openGlobal();
}

/* -------------------------------------------------------------------------- */
/// EPSN init macro
/* -------------------------------------------------------------------------- */
#ifdef LIBMULTISCALE_USE_EPSN
#include "RedSYM..hh"
#include "Epsn..hh"
EXTERN char xmlepsnfile[255];
EXTERN EPSN::Simulation::Interface * epsn_itfc;

inline void loadEPSN() {
  epsn_itfc = NULL;
  epsn_itfc = new EPSN::Simulation::Interface;
  epsn_itfc->initORB(argc,argv);
}

inline closeEPSN(){
  epsn_itfc->finalize();
  epsn_itfc->killORB();
  delete  epsn_itfc;
}
#else
void loadEPSN(){}
void closeEPSN(){}
#endif

/* -------------------------------------------------------------------------- */
//init functions
/* -------------------------------------------------------------------------- */
void loadModules(int argc, char ** argv){
  loadMPI(argc,argv);
  loadEPSN();
  loadENV();
}

void closeModules(){
  GeometryManager::destroy();
  Parser::freeMemory();
  closeEPSN();
#ifdef LIBMULTISCALE_TIMER
  dumpTimes(lm_my_proc_id);
#endif
  closeMPI();
  (*global_out).flush();
}



__END_LIBMULTISCALE__
