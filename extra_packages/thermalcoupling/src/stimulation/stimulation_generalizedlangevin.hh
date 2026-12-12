/**
 * @file   stimulation_generalizedlangevin.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Thu Jan 09 13:29:52 2014
 *
 * @brief  This is the generalized langevin thermostat with spectrum controlled features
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

#ifndef __LIBMULTISCALE_STIMULATION_GENERALIZEDLANGEVIN_H
#define __LIBMULTISCALE_STIMULATION_GENERALIZEDLANGEVIN_H

/* -------------------------------------------------------------------------- */
#include "stimulation_langevin.hh"
#include "lm_common.hh"
#include "compute_spatial_filter.hh"
#include "compute_ekin.hh"
#include "compute_compatibility.hh"
#include "dispersion_relation.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class StimulationGeneralizedLangevin : public StimulationLangevin<_Input>{
  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
public:

  static const UInt Dim = _Input::Ref::Dim;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:
  StimulationGeneralizedLangevin(const std::string & name,ComponentLMInterface & d);

  ~StimulationGeneralizedLangevin();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  void stimulate(){Stimulation<_Input>::stimulate();};

  //! most generic stimulate function
  void stimulate(_Input & cont, UInt stage);

  //! initialization function
  void init();

  template <bool computeWork, bool computeWorkPerAtom>
  void stimulate(_Input & cont, UInt stage);

  void generate1DWavenumberSpace(UInt direction);
  void generate2DWavenumberSpace();

  //! function to initialize the random phase values for random force computation
  inline void initializeGLERestitution();
  //! applies the friction force correction
  template <bool computeWork, bool computeWorkPerAtom>
  void gleFrictionCorrection(std::vector<Real> & filtered_velocity, _Input & cont);
  //! applies the restitution force correction
  template <bool computeWork, bool computeWorkPerAtom>
  void gleRestitutionCorrection(_Input & cont);
  //! applies the restitution force correction radial
  //void gleRestitutionCorrectionRadial(_Input & cont);

  //! set variables with user provided values
  void declareParams();

  //! return per atom friction work
  // ContainerArray<Real> & getFrictionWork();
  // //! return per atom restitution work
  // ContainerArray<Real> & getRestitutionWork();
  // //! return global friction work
  // Real getGlobalFrictionWork();
  // //! return global restitution work
  // Real getGlobalRestitutionWork();
  // //! return total global friction work
  // Real getTotalGlobalFrictionWork();
  // //! return total global restitution work
  // Real getTotalGlobalRestitutionWork();
  // //! return temperature input
  // Real getTemperature(){
  //   return this->temperature;
  // }

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  

 private:

  FilterID spatial_filter_id;
  //! array of random phase
  std::vector<Real> random_phase;
  //! flag to activate filtering with GLE damping
  bool gle_damping_flag;
  //! flag to activate GLE restitution
  bool gle_restitution_flag;
  //! flag to activate filtering with LANGEVIN damping
  bool langevin_damping_flag;
  //! flag to activate LANGEVIN restitution
  bool langevin_restitution_flag;
  //! maximum wavelength limit for energy restitution
  Quantity<Length> max_lambda;
  //! minimum wavelength limit for energy restitution
  Quantity<Length> min_lambda;
  //! number of modes to restitute 
  UInt nb_modes;
  //! density of modes for each direction
  //  int modespacing[Dim];
  //! elastic stiffness
  Quantity<Pressure> stiffness;
  //! lookup table for dispersion relation
  std::vector<Real> dispersion_table;
  std::vector<Real> dispersion_polarization;
  //! lattice type
  LatticeType lattice_type;
  //! atom mass
  Quantity<Mass> atom_mass;
  //! interatomic distance
  Quantity<Length> r0;

  // caller name
  std::string caller_name;

  // wave numbers to restitute
  std::vector<Real> wave_numbers;
};
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_STIMULATION_GENERALIZED_LANGEVIN_H__ */
