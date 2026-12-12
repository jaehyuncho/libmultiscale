/**
 * @file   stimulation_thermostat_filtering.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Tue Oct 29 22:09:05 2013
 *
 * @brief  This is a spectrum controlled thermostat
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

#ifndef __LIBMULTISCALE_STIMULATION_THERMOSTAT_FILTERING_H__
#define __LIBMULTISCALE_STIMULATION_THERMOSTAT_FILTERING_H__

/* -------------------------------------------------------------------------- */
#include "stimulation.hh"
#include "compute_spatial_filter.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class StimulationThermostatFiltering : public Stimulation<_Input>
{

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
  static const UInt Dim = _Input::Dim;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  
public:

  StimulationThermostatFiltering(const std::string & name,
				 ComponentLMInterface & d);

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  //! most generic stimulate function
  void stimulate(_Input & cont, UInt stage);

  //! initialization function
  inline void init();

  void injectHighFrequencyVelocities(_Input & cont);
  void initVelocitiesBasedOnFrequency(_Input & cont_sub);
  void initForcesBasedOnFrequency(_Input & cont_sub);

  void declareParams();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  

 private:

  //! object for spatial filtering
  ComputeSpatialFilter<_Input> spatial_filter;
  //! local temperature needed for resituting energy
  Quantity<Temperature> temperature;
  //! maximum wavelength limit for energy restitution
  Quantity<Length,Dim> max_lambda;
  //! scaling strength for damping energy
  Quantity<Time> scaling_strength;
  //! elastic stiffness
  Quantity<Pressure,Dim> stiffness;
  //! md domain length
  Quantity<Length,Dim> domain_length;
  //! number of modes to restitute 
  UInt nb_frequency_modes[Dim];
  //! density of modes for each direction
  UInt modespacing[Dim];
  //! seed for random number generator
  long seed;
  //! velocity based flag
  bool velocity_based_flag;
  //! force based flag
  bool force_based_flag; 
  //! set zero temperature along this direction
  bool zerotemperature_dir[Dim];
};
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_STIMULATION_THERMOSTAT_FILTERING_H__ */
