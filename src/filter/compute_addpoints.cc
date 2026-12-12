/**
 * @file   compute_addpoints.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This is a compute which allows to add point to models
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
#include "compute_addpoints.hh"
#include "lib_md.hh"
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "filter.hh"
#include "ref_point_data.hh"
#include "communicator.hh"
#include "domain_multiscale.hh"
#include "action_manager.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */

template <typename Cont>
ComputeAddPoints<Cont>::ComputeAddPoints(const std::string & name, 
					 ComponentLMInterface & d):
  Compute<Cont>(name,d){
  ActionManager::getManager().addObject(this,false);
};

/* -------------------------------------------------------------------------- */


template <typename _Input>
void ComputeAddPoints<_Input>::action(){
  if (!this->input) {
    DUMP("this filter has no input",DBG_WARNING);
  }
  else this->input->accept(*this); 
}
/* -------------------------------------------------------------------------- */



template <typename Cont>
void ComputeAddPoints<Cont>::build(Cont & cont) {

  std::vector<Real> & allPositions = cont.allGatherAllData();
  DomainInterface *dom_ptr = DomainMultiScale::getManager().getObject(this->dom);

  dom_ptr->addPoints(allPositions);
}
/* -------------------------------------------------------------------------- */


/* LMDESC ADDPOINTS

   Add a points to a domain \\
   
*/


/* LMEXAMPLE
   COMPUTE points ADDPOINTS INPUT points \\
*/

template <typename Cont>
void ComputeAddPoints<Cont>::declareParams(){
  Compute<Cont>::declareParams();


  /* LMKEYWORD DOMAIN
     Specify the domain ID to be used to generate the displacement data
  */
  this->parseKeyword("DOMAIN",dom);

};

/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REAL(ComputeAddPoints);

__END_LIBMULTISCALE__
