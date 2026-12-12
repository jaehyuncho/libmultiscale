/* ./test/migration/test_migration.cc
**********************************
author : Guillaume ANCIAUX (guillaume.anciaux@epfl.ch, g.anciaux@laposte.net)

The LibMultiScale is a C++ parallel framework for the multiscale
coupling methods dedicated to material simulations. This framework
provides an API which makes it possible to program coupled simulations
and integration of already existing codes.

This Project is done in a collaboration between 
EPFL within ENAC-LSMS (http://lsms.epfl.ch/) and 
INRIA Bordeaux, ScAlApplix (http://www.labri.fr/projet/scalapplix/). 

This software is governed by the CeCILL-C license under French law and
abiding by the rules of distribution of free software.  You can  use, 
modify and/ or redistribute the software under the terms of the CeCILL-C
license as circulated by CEA, CNRS and INRIA at the following URL
"http://www.cecill.info". 

As a counterpart to the access to the source code and  rights to copy,
modify and redistribute granted by the license, users are provided only
with a limited warranty  and the software's author,  the holder of the
economic rights,  and the successive licensors  have only  limited
liability. 

In this respect, the user's attention is drawn to the risks associated
with loading,  using,  modifying and/or developing or reproducing the
software by the user in light of its specific status of free software,
that may mean  that it is complicated to manipulate,  and  that  also
therefore means  that it is reserved for developers  and  experienced
professionals having in-depth computer knowledge. Users are therefore
encouraged to load and test the software's suitability as regards their
requirements in conditions enabling the security of their systems and/or 
data to be ensured and,  more generally, to use and operate it in the 
same conditions as regards security. 

The fact that you are presently reading this means that you have had
knowledge of the CeCILL-C license and that you accept its terms.
***********************************/

/* -------------------------------------------------------------------------- */

#define TIMER
#define MAIN_SOURCE
#include <stdlib.h>
#include <math.h>
#include <iomanip>
#include "lm_common.hh"
#include "lib_md.hh"
#include "domain_multiscale.hh"
#include "algebraic_parser.hh"
#include "factory_multiscale.hh"
#include "reference_manager_interface.hh"
/* -------------------------------------------------------------------------- */
using namespace libmultiscale;
/* -------------------------------------------------------------------------- */

Real GaussianRand(){
    Real x1, x2, w;
    //UInt *seed = &randSeed;
    do{
        x1 = 2.0 * drand48() - 1.0;
        x2 = 2.0 * drand48() - 1.0;
        //x1 = RANDOM_abs1( seed );
        //x2 = RANDOM_abs1( seed );
        w = x1*x1 + x2*x2;
    }
    while( w >= 1.0 );

    w = sqrt( (-2.0 * log( w )) / w );

    return x1 * w;
}

/* -------------------------------------------------------------------------- */


int main(int argc, char ** argv)
{
  loadModules(argc,argv); // loading the modules macro

#ifdef LIBMULTISCALE_USE_LAMMPS
  MPI_Barrier(MPI_COMM_WORLD);

  DomainMultiScale & dom = DomainMultiScale::getManager();

  DOWAIT_AT_STARTUP;

  dom.build(argv[1]); 

  STOPTIMER("Init");	

  DomainLammps<3> & dL = static_cast<DomainLammps<3> &>(*dom.getModelByNumber(0));
  
  ContainerLammps<3> & c = dL.getContainer();
  ContainerLammps<3>::iterator it = c.getIterator();
  RefLammps<3> at;

  ContainerArray<RefLammps<3> > subset;
  dL.getContainer().getRefManager().addSubSet("everything-subset",subset);

  // build the subset to be attached to reference manager
  for (at = it.getFirst() ; !it.end() ; at = it.getNext()){
    subset.add(at);
  }

  ContainerArray<RefLammps<3> > subset2;
  dL.getContainer().getRefManager().addSubSet("half-subset",subset2);

  // build the subset to be attached to reference manager
  UInt cpt = 0;
  for (at = it.getFirst() ; !it.end() ; at = it.getNext(),++cpt){
    if (cpt %2 == 0)
      subset2.add(at);
  }

  std::vector<Real> v_p0;
  std::vector<Real> v2_p0;
  std::vector<Real> v3_p0;

  // build a vector to be migrated with the atoms
  cpt = 0;
  for (at = it.getFirst() ; !it.end() ; at = it.getNext(),++cpt){
    v_p0.push_back(at.position0(0));
    v_p0.push_back(at.position0(1));
    v_p0.push_back(at.position0(2));
    v2_p0.push_back(at.position0(0)*2);
    v2_p0.push_back(at.position0(1)*2);
    if (cpt %2 == 0){
      v3_p0.push_back(at.position0(0)*2);
      v3_p0.push_back(at.position0(1)*2);
    }
  }
  dL.getContainer().getRefManager().attachVector(v_p0,subset,3);
  dL.getContainer().getRefManager().attachVector(v2_p0,subset,2);
  dL.getContainer().getRefManager().attachVector(v3_p0,subset2,2);
  
  srand48(345);
  //  force random migrations

  for (at = it.getFirst() ; !it.end() ; at = it.getNext()){
    at.position(0) += GaussianRand(); 
    at.position(1) += GaussianRand(); 
    at.position(2) += GaussianRand();
  }

  // UInt index_pb = 4;
  // if (lm_my_proc_id == 0){
  //   at = subset.Get(index_pb);
  //   DUMP("atome " << index_pb << " coords " 
  // 	 << at.position0(0) << " "
  // 	 << at.position0(1) << " "
  // 	 << at.position0(2) << " " 
  // 	 << v_p0[3*index_pb],DBG_ERROR);
  // }

  dom.coupling(COUPLING_STEP3);
  dom.performStep1();
  ++current_step;
  dom.coupling(COUPLING_STEP3);



  // if (lm_my_proc_id == 0){
  //   at = subset.Get(index_pb);
  //   DUMP("atome " << index_pb << " coords " 
  // 	 << at.position0(0) << " "
  // 	 << at.position0(1) << " "
  // 	 << at.position0(2) << " "
  // 	 << v_p0[3*index_pb],DBG_ERROR);
  // }

  MPI_Barrier(MPI_COMM_WORLD);

  // test that all attached initial positions are still correct in v_p0

  UInt i = 0;
  ContainerArray<RefLammps<3> >::iterator it_subset = subset.getIterator();
  if (lm_my_proc_id == 0){
    for (i =0, at = it_subset.getFirst() ; !it_subset.end() ; at = it_subset.getNext(),++i){
      if (v_p0[3*i  ] != at.position0(0)) LM_FATAL("fail on x axis " << i << " " 
       						<< v_p0[3*i  ] << " " << at.position0(0));
      if (v_p0[3*i+1] != at.position0(1)) LM_FATAL("fail on y axis " << i << " "
       						<< v_p0[3*i+1] << " " << at.position0(1));
      if (v_p0[3*i+2] != at.position0(2)) LM_FATAL("fail on z axis " << i << " "
       						<< v_p0[3*i+2] << " " << at.position0(2));
      if (v2_p0[2*i  ] != at.position0(0)*2) LM_FATAL("fail on x axis " << i << " " 
       						<< v2_p0[3*i  ] << " " << at.position0(0)*2);
      if (v2_p0[2*i+1] != at.position0(1)*2) LM_FATAL("fail on y axis " << i << " "
       						<< v2_p0[3*i+1] << " " << at.position0(1)*2);
    }
    ContainerArray<RefLammps<3> >::iterator it_subset2 = subset2.getIterator();
    for (i =0, at = it_subset2.getFirst() ; !it_subset2.end() ; at = it_subset2.getNext(),++i){
      if (v3_p0[2*i  ] != at.position0(0)*2) LM_FATAL("fail on x axis " << i << " " 
       						<< v2_p0[3*i  ] << " " << at.position0(0)*2);
      if (v3_p0[2*i+1] != at.position0(1)*2) LM_FATAL("fail on y axis " << i << " "
       						<< v2_p0[3*i+1] << " " << at.position0(1)*2);
    }
  }
#endif  
  closeModules(); // closing the modules macro

  return 0;
}


