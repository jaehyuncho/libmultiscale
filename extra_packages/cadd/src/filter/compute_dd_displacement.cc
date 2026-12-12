/**
 * @file   compute_dd_displacement.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Moseley Philip Arthur <philip.moseley@epfl.ch>
 *
 * @date   Thu Nov 21 22:11:13 2013
 *
 * @brief  This compute allows to compute the displacement field on a set of points due to dislocation segments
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

/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "compute_dd_displacement.hh"
#include "filter.hh"
#include "domain_dd_interface.hh"
#include "domain_multiscale.hh"
#include "communicator.hh"
#include "filter_manager.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */


template <typename Cont>
void ComputeDDDisplacement<Cont>::build(Cont & cont){
  LM_ASSERT(cont.getDim()==3,"dddisplacements requires 3d.");
  // TODO - units?
  // Assume each LMS processor has a different set of fieldpoints,
  // so distribute all points to all processors.
  // TODO - allow for changing points.

  if(!allPositions) allPositions = &cont.allGatherAllData();
  // Calculate the displacements.
  std::vector<Real> allDisplacements(allPositions->size());

  DomainInterface *domDD = DomainMultiScale::getManager().getObject(dom);
  if(DomainDDInterface *_ptr = dynamic_cast<DomainDDInterface*>(domDD))
    _ptr->computeDisplacements(*allPositions,allDisplacements);
  else LM_FATAL("Domain passed is not of DD type");

  // FilterID id = compute_list[0];
  // ComputeInterface * my_compute
  //   = dynamic_cast<ComputeInterface*>(FilterManager::getManager().getObject(id));
  // Distribute results such that each processor has full
  // displacements only for all of its original points.

  UInt localSize = cont.nbElem();
  CommGroup group = this->getCommGroup();
  Communicator &comm = Communicator::getCommunicator();
  MPI_Comm mpiComm = comm.getMpiGroup(group);
  UInt np = comm.getNBprocsOnGroup(group);
  
  std::vector<Real> displs(np*localSize);
  std::vector<int> &scnts(cont.rcnts), sdispls(np);
  std::vector<int> rcnts(np,localSize), rdispls(np);
  for(unsigned i=0; i<np; ++i){
    sdispls[i] = (i==0) ? 0 : scnts[i-1];
    rdispls[i] = i*localSize;
  }
  MPI_Alltoallv(&allDisplacements[0], &scnts[0], &sdispls[0], MPI_DOUBLE,
		&displs[0], &rcnts[0], &rdispls[0], MPI_DOUBLE, mpiComm);
  
  // Output displacements corresponding to input points.
  this->empty();
  this->setDim(3);
  for(unsigned i=0; i<localSize; ++i){
    Real sum(0.0);
    for(unsigned p=0; p<np; ++p) sum += displs[i+rdispls[p]];
    this->add(sum);
  }
  this->name_computed.clear();
  this->name_computed.push_back("DD_displacements");
}

/* -------------------------------------------------------------------------- */
/* LMDESC DDDISP
   Calculate DD displacements at fieldpoints defined by INPUT.
*/

/* LMEXAMPLE
   COMPUTE ddDisp DDDISP INPUT points DOMAIN dd
*/

template <typename _Input>
inline void ComputeDDDisplacement<_Input>::declareParams(){
  
  /* LMKEYWORD DOMAIN
     Specify the domain ID to be used to generate the displacement data
  */
  this->parseKeyword("DOMAIN",dom);

  /* LMKEYWORD ADD_COMPUTE
     ADD computes to provide the DD nodal data information
  */
  this->parseKeyword("ADD_COMPUTE",compute_list);


};
/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REAL(ComputeDDDisplacement);

__END_LIBMULTISCALE__
