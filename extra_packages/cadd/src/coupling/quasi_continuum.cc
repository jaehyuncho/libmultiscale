/**
 * @file   quasi_continuum.cc
 *
 * @author Till Junge <till.junge@epfl.ch>
 *
 * @date   Mon Jul 07 17:09:15 2014
 *
 * @brief  Quasicontinuum point to point coupling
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
#include "lm_log.hh"
#include "quasi_continuum.hh"
#include "lib_bridging.hh"
#include "filter_manager.hh"
#include "communicator.hh"


/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
QuasiContinuum(const std::string & name,
               DomainInterface & atomic,
               DomainInterface & continuum)
  :CouplingAtomicContinuum<DomainAtomic, DomainContinuum, Dim>(name,atomic,
                                                               continuum),
   interface_association("InterfaceAssociation:" + name,
                         this->domA.getContainer(),
                         this->domC.getContainer()),
   interface_path(""),
   pad_association("PADAssociation:" + name,
                   this->domC.getContainer(),
                   this->domA.getContainer()),
  pad_path(""),weight_path(""),
  name(name)
{
  bool pbc_flags[Dim];
  for (UInt i = 0 ;  i < Dim ; ++i) {
    if (this->is_in_atomic) pbc_flags[i] = this->domA.isPeriodic(i);
    if (this->is_in_continuum) pbc_flags[i] = this->domC.isPeriodic(i);
  }
  this->interface_association.setParam("PBC", pbc_flags);
  this->pad_association.setParam("PBC", pbc_flags);

}


/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
init() {
  if (!this->arlequin_flag && this->reset_position_freq!= 1) {
    LM_FATAL("Without arlequin, reset_position_freq must be 1 (which is the default)");
  }

  STARTTIMER("Interface Association");
  this->interface_association.setParam("PATH", this->interface_path);
  this->interface_association.init();
  this->setBoundary();
  STOPTIMER("Interface Association");
  STARTTIMER("Pad Association");
  this->pad_association.setParam("WEIGHT_PATH", this->weight_path);
  this->pad_association.setParam("PATH", this->pad_path);
  this->pad_association.init();

  this->clearPadForces();
  this->clearInterfaceForces();
  STOPTIMER("Pad Association");


}

/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
  void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::setBoundary() {
  if (this->is_in_continuum) {
    typedef FilterCompatibility<ContMesh> PointsBFilter;
    PointsBFilter * ptr = static_cast<PointsBFilter *> (
          FilterManager::getManager().getObject(
                "pointsBlist:InterfaceAssociation:" + this->name));
    typename PointsBFilter::iterator point_it = ptr->getIterator();
    typedef typename ContMesh::Ref RefPoint;
    RefPoint point = point_it.getFirst();
    UInt index = 0;
    for ( ; !point_it.end(); point = point_it.getNext(), index++) {
      for (UInt dir = 0 ;  dir < Dim ; ++dir) {
        point.boundary(dir) = true;
      }
    }
    DUMP("SetBoundary fully blocked " << index << " nodes.", DBG_DETAIL);
  }
}
/* -------------------------------------------------------------------------- */


template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
updateForMigration(){

  Communicator & comm = Communicator::getCommunicator();
  comm.synchronize(group_all);
  STARTTIMER("updatesForMigrations");
  this->interface_association.updateForMigration();
  STOPTIMER("updatesForMigrations");
  comm.synchronize(group_all);
  STARTTIMER("updatesForMigrations");
  this->pad_association.updateForMigration();
  STOPTIMER("updatesForMigrations");
  comm.synchronize(group_all);

}


/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
coupling(CouplingStage stage){

  if (stage == COUPLING_STEP1) {

    updateForMigration();
    if (current_step % reset_position_freq == 0){
      this->enforceInterface<_displacement>();
      this->enforcePad<_position>();
    }
  } else if ( stage == COUPLING_STEP2 ) {
    this->clearPadForces();
  }
  // } else if (stage == COUPLING_STEP2) {
  //   STARTTIMER("clearPadForces");
  //   this->clearPadForces();
  //   //this->pad_association.template mixField<_force>();
  //   STOPTIMER("clearPadForces");
  //   STARTTIMER("clearInterfaceForces");
  //   this->clearInterfaceForces();
  //   //this->interface_association.template mixField<_force>();
  //   STOPTIMER("clearInterfaceForces");
  // }
  else if (arlequin_flag && stage == COUPLING_STEP3) {
    this->pad_association.template mixField<_velocity>();
    this->enforceInterface<_velocity>();
  }
}

/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
template <FieldType ftype>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
enforceInterface(){
  this->interface_association.template enforceField<ftype>();
}

/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
template <FieldType sync_type>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
enforcePad(){
  this->pad_association.template enforceField<sync_type>();
}

/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
clearPadForces(){
  this->pad_association.template zeroFields<_force, _velocity>();
}

/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
clearInterfaceForces(){
  this->interface_association.template zeroFields<_force, _velocity>();
}
/* -------------------------------------------------------------------------- */
template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
clearAll() {
  this->interface_association.clearAll();
  this->pad_association.clearAll();
}

/* -------------------------------------------------------------------------- */

/* LMDESC QUASICONTINUUM
   This coupler implements a CADD/QC style sharp interface coupling between
   atomic and continuum domains. The interface and pad atom-nodes are
   synchronised using PointAssociation couplers. Based on these, the coupler
   creates dumpable containers for:
     1) the interface nodes (pointsBlist:InterfaceAssociation:<name\_of\_coupler>)
     2) the interface atoms (pointsAlist:InterfaceAssociation:<name\_of\_coupler>)
     3) the pad nodes (pointsAlist:PadAssociation:<name\_of\_coupler>)
     4) the pad atoms (pointsBlist:PadAssociation:<name\_of\_coupler>)
*/

/* LMEXAMPLE
   COUPLING_CODE ID md fe QUASICONTINUUM PAD_PATH ./pad_atoms.txt INTERFACE_PATH ./interface_atoms.txt GEOMETRY pad GRID_DIVISION 8 8 4 */

/* LMHERITANCE point_association */

template<typename DomainAtomic, typename DomainContinuum, UInt Dim>
void QuasiContinuum<DomainAtomic, DomainContinuum, Dim>::
declareParams() {

  // so they can parse their respective tolerances
  this->addSubParsableObject(pad_association);
  this->addSubParsableObject(interface_association);

  /* LMKEYWORD PAD_PATH
     String
     file path of the file containing pad atoms
  */
  this->parseKeyword("PAD_PATH",pad_path);

  /* LMKEYWORD INTERFACE_PATH
     String
     file path of the file containing pad atoms
  */
  this->parseKeyword("INTERFACE_PATH",interface_path);

  /* LMKEYWORD WEIGHT_SCRIPT
     String
     file path of the script to use to generate the weights
  */
  this->parseKeyword("WEIGHT_SCRIPT",weight_path,"");

  /* LMKEYWORD POS_FREQ
     The frequency at which the positions should be reset
  */
  this->parseKeyword("POS_FREQ",reset_position_freq,1u);

  /* LMKEYWORD ARLEQUIN
     Set the arlequin style flavor
  */
  this->parseTag("ARLEQUIN",arlequin_flag,false);



}


/* -------------------------------------------------------------------------- */


DECLARE_ATOMIC_CONTINUUM_TEMPLATE(QuasiContinuum)
__END_LIBMULTISCALE__
