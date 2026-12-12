/**
 * @file   compute_thermal_energy.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This computes the thermal energy of a continuum model (handling thermal diffusion)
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
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "compute_thermal_energy.hh"
#include "ref_point_data.hh"
#include "communicator.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__


template <typename Cont>
void ComputeThermalEnergy<Cont>::build(Cont & cont){

  Real computed_ethermal = 0;

  typename Cont::ContainerElems::iterator it = cont.getContainerElems().getIterator();
  typedef typename Cont::RefElem RefPoint;

  for (RefPoint at = it.getFirst();!it.end();at = it.getNext()) {
    computed_ethermal += at.getEThermal();
  }

  Communicator & comm = Communicator::getCommunicator();
  CommGroup group = cont.getCommGroup();

  comm.allReduce(&computed_ethermal,1,group,"thermal energy reduce", OP_SUM);

  this->empty();

  this->add(computed_ethermal);

  this->name_computed.clear();
  this->name_computed.push_back("EThermal");
  this->setDim(1);
}

/* -------------------------------------------------------------------------- */
/* LMDESC ETHERMAL
   This computes the thermal energy of the region provided as input
*/

/* LMEXAMPLE FILTER ethermal ETHERMAL DOMAIN fe*/

template <typename _Input>
void ComputeThermalEnergy<_Input>::declareParams(){
}


/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REF(ComputeThermalEnergy,LIST_CONTINUUM_MODEL);
DECLARE_COMPUTE_REF_TOIMPLEMENT(ComputeThermalEnergy,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF_TOIMPLEMENT(ComputeThermalEnergy,LIST_DD_MODEL);
DECLARE_COMPUTE_REFPOINT_TOIMPLEMENT(ComputeThermalEnergy)
DECLARE_COMPUTE_GENERIC_MESH_TOIMPLEMENT(ComputeThermalEnergy)

__END_LIBMULTISCALE__
