/**
 * @file   domain_md.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Thu Nov 14 00:49:01 2013
 *
 * @brief  Mother to all molecular domains
 *
 * @section LICENSE
 *
 * Copyright INRIA and CEA
 *
 * The LibMultiScale is a C++ parallel framework for the multiscale
 * coupling methods dedicated to material simulations. This framework
 * provides an API which makes it possible to program coupled simulations
 * and integration of already existing codes.
 *
 * This Project was initiated in a collaboration between INRIA Futurs Bordeaux
 * within ScAlApplix team and CEA/DPTA Ile de France. 
 * The project is now continued at the Ecole Polytechnique Fédérale de Lausanne
 * within the LSMS/ENAC laboratory.
 *
 * This software is governed by the CeCILL-C license under French law and
 * abiding by the rules of distribution of free software.  You can  use, 
 * modify and/ or redistribute the software under the terms of the CeCILL-C
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info". 
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability. 
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or 
 * data to be ensured and,  more generally, to use and operate it in the 
 * same conditions as regards security. 
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL-C license and that you accept its terms.
 *
 */

/* -------------------------------------------------------------------------- */

#include "lm_common.hh"
#include "lib_md.hh"
#include "trace_atom.hh"
#include "lib_dumper.hh"
#include "lib_filter.hh"
#include "lib_stimulation.hh"
#include "filter_manager.hh"
#include "action_manager.hh"
#include "factory_multiscale_inline_impl.hh"
#include "geometry_manager.hh"
#include "xml_parser_restart.hh"
#include "domain_md.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename ContAtoms,UInt Dim>
inline void DomainAtomic<ContAtoms,Dim>::connect(FilterManager & f){
  f.create<DomainAtomic<ContAtoms,Dim> >(*this);
}
/* -------------------------------------------------------------------------- */
template <typename ContAtoms,UInt Dim>
inline void DomainAtomic<ContAtoms,Dim>::connect(ActionManager & f){
  f.create<DomainAtomic<ContAtoms,Dim> >(*this);
}
/* -------------------------------------------------------------------------- */

template <typename ContAtoms,UInt Dim>
inline void DomainAtomic<ContAtoms,Dim>::readXMLFile(const std::string & filename){

  XMLRestartParser<Dim> parser;

  //  UInt flag_memorysave_onrestart = material.mem_save_on_off;      
  MPI_Comm group = Communicator::getCommunicator().getMpiGroup(getGroupID());
  int group_size = 0;
  int myrankingroup;
  MPI_Comm_size(group,&group_size);
  MPI_Comm_rank(group,&myrankingroup);
  for (int i = 0 ; i < group_size ; ++i){
    //    if (flag_memorysave_onrestart) MPI_Barrier(group);
    if (myrankingroup != i) continue;
        
    DUMP("Setting DOFs simulation from libMultiScale XML Data format " 
	 << filename,DBG_INFO);

    if (parser.parseFile(filename,this->restart_continue_if_notfound)){
      DUMP("restart was not performed because file was not found",DBG_WARNING);
      return;
    }

    this->setCurrentStep(current_step);

    DUMP("read done " << filename,DBG_INFO);
    
    ContainerAtoms & atoms = getContainer();
    typename ContAtoms::iterator it = atoms.getIterator();
    
    RefAtom at = it.getFirst();
    
    UnitsConverter unit;
    unit.setInUnits(atomic_unit_system);
    
    UInt cpt=0;
    UInt cpt2=0; 
#ifndef LM_OPTIMIZED
    UInt total = atoms.nbElem();
#endif // LM_OPTIMIZED

    for (at = it.getFirst(); !it.end() ; at = it.getNext()){
      Real X[3];

      at.getPositions0(X);
     
      if (cpt2%100000 == 0) DUMP("passing atom number " << cpt2 << "/" << total 
				 << " reloaded",DBG_INFO_STARTUP);
      ++cpt2;

      
      IF_TRACED(X,"i see it");


      if (!parser.isDofRegistered(X)) {
	DUMP("this atom " << X[0] << " " << X[1] << " " << X[2] 
	     << ", was not reloaded has not stored in the restart file",DBG_DETAIL);
	IF_TRACED(X,"traced atom was not reloaded as not in the restart file");
	continue;
      }

      
      Real U[3];
      parser.assignDispField(X,U);
      DUMP("reloading atom at position " << X[0] << " " << X[1] << " " << X[2] 
	   << " where disp = " << U[0] << " " << U[1] << " " << U[2],DBG_DETAIL);

    
      for (UInt i = 0; i < Dim; ++i) at.displacement(i) = U[i];

      Real V[Dim];
      parser.assignVelField(X,V);
      for (UInt i = 0; i < Dim; ++i) at.velocity(i) = V[i];

      IF_TRACED(X,"reloading atom force " 
		<< at.force(0) << " " << at.force(1) << " " << at.force(2));
      if (cpt%100 == 0) DUMP("atom number " << cpt << "/" << total 
			     << " reloaded",DBG_INFO);
      ++cpt;

    }

    parser.cleanMemory();

    DUMP("associated " << cpt << " over " << atoms.nbElem(),DBG_MESSAGE);
  }
  DUMP("perform migration to have coherent stress and force values",DBG_INFO_STARTUP);

  //performMigration(); // perform migration in upper step (domain_lammps.cc:initDOFs())
  //performStep2();
}

/* -------------------------------------------------------------------------- */

template <typename ContAtoms,UInt Dim>
inline Geometry & DomainAtomic<ContAtoms,Dim>::getGeom(){
  if (geom == invalidGeom) LM_FATAL("domain geometry has not been specified");
  return *GeometryManager::getManager().getGeometry(geom);
}
/* -------------------------------------------------------------------------- */

template <typename ContAtoms,UInt Dim>
inline Geometry & DomainAtomic<ContAtoms,Dim>::getGeomConstrained(){
  if (geom_constrained == invalidGeom)
    LM_FATAL("constrained geometry has not been specified use CONSTRAINED_GEOMETRY keyword");
  return *GeometryManager::getManager().getGeometry(geom_constrained);
}


/* -------------------------------------------------------------------------- */
template <typename ContAtoms,UInt Dim>
typename DomainAtomic<ContAtoms,Dim>::ContainerAtoms & 
DomainAtomic<ContAtoms,Dim>::getContainer(){

  Cube c;
  c.setDim(this->getDim());
  Communicator & myComm = Communicator::getCommunicator();
  if (myComm.amIinGroup(getGroupID())){
    getDomainDimensions(c);
    atoms.getBoundingBox() = c;
  }
  atoms.setCommGroup(getGroupID());
  return atoms;
}
/* -------------------------------------------------------------------------- */

/* LMDESC DomainAtomic
   This section describe the section that is associated
   with molecular dynamics models. It is the starting
   point of every MD plugin.
*/

/* LMHERITANCE domain_interface */

template <typename ContAtoms,UInt Dim>
void DomainAtomic<ContAtoms,Dim>::declareParams(){

  DomainInterface::declareParams();

  /* LMKEYWORD DOMAIN_GEOMETRY
     This describe the geometry where all 
     degrees of freedom are located. LAMMPS and MD1D 
     plugins enforce this constraint by refusing the 
     creation of atoms outside of this geometry. Thus 
     carving, selection, etc, are possible by means of this 
     keyword.
  */
  this->parseKeyword("DOMAIN_GEOMETRY",geom);

  /* LMKEYWORD CONSTRAINED_GEOMETRY
     Obsolete: In the case of minimization 
     simulation (disabled feature) this 
     provides the constrained geometry that should
     remain fixed and should be taken into account for 
     the objective function evaluation.
  */
  this->parseKeyword("CONSTRAINED_GEOMETRY",geom_constrained,invalidGeom);

}
/* -------------------------------------------------------------------------- */


#ifdef LIBMULTISCALE_STAMP
template class DomainAtomic<ContainerStamp,3>;
#endif
#ifdef LIBMULTISCALE_LAMMPS_PLUGIN
template class DomainAtomic<ContainerLammps<2>,2>;
template class DomainAtomic<ContainerLammps<3>,3>;
#endif
#ifdef LIBMULTISCALE_MD1D
template class DomainAtomic<ContainerMD1D,1>;
#endif
//template class DomainAtomic<ContainerDummy<1>,1>;
//template class DomainAtomic<ContainerDummy<2>,2>;
//template class DomainAtomic<ContainerDummy<3>,3>;

__END_LIBMULTISCALE__
