/**
 * @file   stimulation_langevin.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Fri Nov 08 12:27:05 2013
 *
 * @brief  This stimulator applies a Langevin thermostat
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

#ifndef STIMULATION_LANGEVIN_H
#define STIMULATION_LANGEVIN_H

/* -------------------------------------------------------------------------- */
#include "stimulation.hh"
#include "compute_compatibility.hh"
#include "math_tools.hh"
#include "units.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class StimulationLangevin : public Stimulation<_Input>
{

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
 public:

  StimulationLangevin(const std::string & name, ComponentLMInterface & d);
  ~StimulationLangevin();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  //! most generic stimulate function
  void stimulate(_Input & cont, UInt stage);

  template <bool computeWork, bool computeWorkPerAtom> 
  void __attribute__ ((noinline)) addForce(_Input & cont);

  template <bool computeWork, bool computeWorkPerAtom> 
  void frictionCorrection(_Input & cont);

  template <bool computeWork, bool computeWorkPerAtom> 
  void restitutionCorrection(_Input & cont);

  template <bool computeWork, bool computeWorkPerAtom> 
  void accountFrictionWork(Real friction_term, 
			   Real velocity,
			   UInt index);
  template <bool computeWork, bool computeWorkPerAtom> 
  void accountRestitutionWork(Real friction_term, 
			      Real velocity,
			      UInt index);

  void resetOldWorkPerAtom(_Input & cont);
  void gatherWork(_Input & cont);  

  Real computeEnergy(std::vector<Real> &force);

  void init(){
    MathTools::setSeed(seed);
  }

  void declareParams();

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */

  //! return per atom friction work
  ComputeCompatibility<> & getFrictionWorkPerAtom(){return friction_work_per_atom;};
  //! return per atom restitution work
  ComputeCompatibility<> & getRestitutionWorkPerAtom(){return restitution_work_per_atom;};
  //! return friction work
  Real getFrictionWork(){return friction_work;};
  //! return global restitution work
  Real getRestitutionWork(){return restitution_work;};
  // //! return temperature input
  Real getTemperature(){ return this->temperature;};

  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */


 protected:

  Quantity<Time> damp;
  Quantity<Temperature> temperature;
  Quantity<Time> timestep;
  long seed;

  //! compute information
  ComputeCompatibility<> friction_restitution_work;
  //! compute for per-atom information
  ComputeCompatibility<> old_friction_per_atom;
  ComputeCompatibility<> old_restitution_per_atom;
  ComputeCompatibility<> friction_work_per_atom;
  ComputeCompatibility<> restitution_work_per_atom;

  //! current frictional work
  Real friction_work;
  Real restitution_work;

  //! cumulated frictional work
  Real cumulated_friction_work;
  Real cumulated_restitution_work;

  //! flag to decide if the work should be computed
  bool compute_work_flag;
  //! flag to decide if the work per atom should be computed
  bool compute_work_peratom_flag;

};

/* -------------------------------------------------------------------------- */

template <typename Cont>
template <bool computeWork, bool computeWorkPerAtom>
inline void StimulationLangevin<Cont>::accountFrictionWork(Real friction_term, 
							   Real velocity,
							   UInt index) {

  Real old_friction_term = old_friction_per_atom[index];
  friction_work  += (friction_term+old_friction_term)*velocity;
  old_friction_per_atom[index]    = friction_term;

  if (computeWorkPerAtom) friction_work_per_atom[index]    += friction_work;
}

/* -------------------------------------------------------------------------- */


template <typename Cont>
template <bool computeWork, bool computeWorkPerAtom>
inline void StimulationLangevin<Cont>::accountRestitutionWork(Real restitution_term, 
							      Real velocity,
							      UInt index) {

  Real old_restitution_term = old_restitution_per_atom[index];
  restitution_work  += (restitution_term+old_restitution_term)*velocity;
  old_restitution_per_atom[index]    = restitution_term;

  if (computeWorkPerAtom) restitution_work_per_atom[index]    += restitution_work;
}

/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__
#endif
