/**
 * @file   compute_add_ddloop.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Fri Jul 11 15:53:17 2014
 *
 * @brief  This allows to add a loop to a DD model from a set of points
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

#ifndef __LIBMULTISCALE_COMPUTE_ADD_DDLOOP_HH__
#define __LIBMULTISCALE_COMPUTE_ADD_DDLOOP_HH__
/* -------------------------------------------------------------------------- */
#include "compute.hh"
#include "action_manager.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeAddDDLoop : public Compute<_Input>
{
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeAddDDLoop(const std::string & name, ComponentLMInterface & d):
    Compute<_Input>(name,d){
    ActionManager::getManager().addObject(this,false);
  }

/* -------------------------------------------------------------------------- */

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  //! most generic build function
  void build(_Input & cont);
  
  void action(){
    if (!this->input) {
    DUMP("this filter has no input",DBG_WARNING);
    }
    else this->input->accept(*this); 
  }
/* -------------------------------------------------------------------------- */

  virtual void declareParams();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

  private:

  //! the domain ID to be used to insert new points
  DomainID dom;

  //! the burgers vectors 
  Quantity<Length,3> burgers;

  //! the glide plane normals 
  Real glide_normal[3];

};

__END_LIBMULTISCALE__




#endif /* __LIBMULTISCALE_COMPUTE_ADD_DDLOOP_HH__ */
