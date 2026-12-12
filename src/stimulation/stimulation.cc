/**
 * @file   stimulation.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This is the mother of all stimulation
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
#include "stimulation.hh"
#include "communicator.hh"
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "compute_interface.hh"
#include "ref_point_data.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */


template <typename _Input>
void Stimulation<_Input>::visit(ComponentLMOut<_Input> & obj){
  Communicator & comm = Communicator::getCommunicator();
  CommGroup group = obj.getOutput().getCommGroup();
  if (comm.amIinGroup(group))
    stimulate(obj,this->current_stage);
}

/* -------------------------------------------------------------------------- */
template <typename _Input>
void Stimulation<_Input>::build(){
  if (!this->input) LM_FATAL("cannot stimulate with no input !");
  this->input->accept(*this);
}

/* -------------------------------------------------------------------------- */


template <typename _Input>
void Stimulation<_Input>::stimulate(){
  this->build();
}

/* -------------------------------------------------------------------------- */

DECLARE_STIMULATION(Stimulation,LIST_ATOM_MODEL)
DECLARE_STIMULATION(Stimulation,LIST_CONTINUUM_MODEL)
DECLARE_STIMULATION(Stimulation,LIST_DD_MODEL)
DECLARE_STIMULATION_REFPOINT(Stimulation)
DECLARE_STIMULATION_GENERIC_MESH(Stimulation)

template class Stimulation<ComputeInterface>;



__END_LIBMULTISCALE__
