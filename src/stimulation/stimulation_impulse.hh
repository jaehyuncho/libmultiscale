/**
 * @file   stimulation_impulse.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Tue Dec 10 16:00:49 2013
 *
 * @brief  This stimulator sets an initial impulse displacement field generating a wave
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

#ifndef STIMULATION_IMPULSE_H
#define STIMULATION_IMPULSE_H

/* -------------------------------------------------------------------------- */
#include "stimulation.hh"
#include "compute_impulse.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class StimulationImpulse : public Stimulation<_Input>
{
 
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  StimulationImpulse(const std::string & name, ComponentLMInterface & d):
    Stimulation<_Input>(name,d),compute("computeImpulse:" + name,d){
  };

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  //! initialization function
  inline void init();

  //! most generic stimulate function
  void stimulate(_Input & cont, UInt stage);
  //! return scale deformation impulse provided a scale position
  Real computeScaleImpulse(Real d);
  
  void declareParams();


  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  
 private:
  
  ComputeImpulse<_Input> compute;
};

/* -------------------------------------------------------------------------- */

template <typename _Input>
inline void StimulationImpulse<_Input>::init(){
  compute.init();
}

/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__
#endif
