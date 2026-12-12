/**
 * @file   stimulation_thermostat_filtering.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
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

/* -------------------------------------------------------------------------- */
#define TIMER
#include "lm_common.hh"
#include "stimulation_thermostat_filtering.hh"
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "container_array.hh"
#include "compute_ekin.hh"
#include "filter.hh"
#include "filter_manager.hh"
#include "ref_point_data.hh"
#include "units_converter.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */

template <typename _Input>
StimulationThermostatFiltering<_Input>
::StimulationThermostatFiltering(const std::string & name,
				 ComponentLMInterface & d):
  Stimulation<_Input>(name,d),
  spatial_filter("SpatialFilter:"+name,d.getDim())
{
  velocity_based_flag=0;
  force_based_flag=0;   
  scaling_strength=1.0;
  temperature=1.0;
  seed=32;
  for(UInt i=0; i< spatial_dimension; ++i){      
    nb_frequency_modes[i] = 1;
    modespacing[i] = 1;
    domain_length[i] = 1.0;
    max_lambda[i] = 1.0;
    stiffness[i] = 1.0;
    zerotemperature_dir[i]=false;
  }
}

/* -------------------------------------------------------------------------- */


template <typename Cont>
void StimulationThermostatFiltering<Cont>::stimulate(Cont & cont, UInt stage)
{ 

  if (!cont.nbElem()) LM_FATAL("No atoms for filtering!\n");
  
  if(velocity_based_flag==1) initVelocitiesBasedOnFrequency(cont);
  else if(force_based_flag==1) initForcesBasedOnFrequency(cont);
  else {
    std::string subset_id = invalidFilter;
    spatial_filter.getParam("NEIGHBORS",subset_id);
    if (subset_id == invalidFilter) 
      LM_FATAL("a subset on which to extract neighbor information must be provided");
    injectHighFrequencyVelocities(cont);
  }
}

/* -------------------------------------------------------------------------- */



template <typename Cont>
void StimulationThermostatFiltering<Cont>::initVelocitiesBasedOnFrequency(Cont & cont){

  static const UInt Dim = Cont::Dim;

  typename Cont::iterator it_sub = cont.getIterator();  
  typedef typename Cont::Ref RefDof;

  UInt nbF=1;
  UInt nb_total_freq=0;
  UInt k_min[Dim],k_max[Dim];
  for(UInt i=0; i<Dim; ++i){
    k_min[i] = domain_length[i]/max_lambda[i];
    k_max[i] = k_min[i] + modespacing[i] * (nb_frequency_modes[i]-1);
    nb_total_freq+=nb_frequency_modes[i];
    nbF*=nb_frequency_modes[i];
    DUMP("Lx lambdamax kmin kmax kdiff " << i << " "
       << domain_length[i] << " " << max_lambda[i] << " "
         << k_min[i] << " " << k_max[i] << " " << modespacing[i] << " Initial temperature " << temperature,DBG_MESSAGE);
  }

  std::vector<double> random_phase;
  random_phase.resize(2*nb_total_freq);
  for(UInt j = 0; j < 2*nb_total_freq; ++j){
    random_phase[j] = MathTools::uniformRandom(0.0,360.0);
  }

  for(RefDof at = it_sub.getFirst(); !it_sub.end(); at = it_sub.getNext()){
    UInt phi_index=0;
    for(UInt i=0; i<Dim; ++i){
      double vel=0.0;
      for(UInt k=k_min[i]; k<=k_max[i]; k=k+modespacing[i])
      {
        Real phipos=random_phase[phi_index*2];
        Real phineg=random_phase[phi_index*2+1];
        Real lambda=domain_length[i]*(1.0/k);
        vel+=cos(phipos+2.0*M_PI/lambda*at.position0(i))+cos(phineg-2.0*M_PI/lambda*at.position0(i));
        ++phi_index;
      }
      //at.velocity(i)=vel*1.0/2.0;
      at.velocity(i)=vel*1.0/nb_frequency_modes[i]/2.0/nbF;
      at.force(i)=0.0;
      at.position(i)=at.position0(i);
    }
  }

  ComputeEKin<Cont> compute_ekin("ComputeEkin:"+this->getID(),Dim);
  compute_ekin.build(cont);
  // Real T_ = compute_ekin.get(1);

  UnitsConverter unit;
  unit.setInUnits(code_unit_system);
  unit.setOutUnits(real_unit_system);
  unit.computeConversions();

  Real T_[3]={0,0,0};  
  Real alpha[3]={1.0,1.0,1.0};
  for(UInt i=0; i<Dim; ++i){
    T_[i]=2.0/compute_ekin.get(0)/boltzmann*(compute_ekin.get(3+i)*unit.getConversion<Energy>());
    alpha[i]=sqrt(1.+1./scaling_strength*(temperature/T_[i]-1));
    DUMP(" t TEST " << T_[i] << " alpha " << alpha[i] << " zerotemp_dir " << zerotemperature_dir[i], DBG_MESSAGE);
  }
  
  //Real alpha = sqrt(1.+1./scaling_strength*(temperature/T_-1));
  //if (alpha > 1.5) alpha = 1.5;

  for(RefDof at = it_sub.getFirst(); !it_sub.end(); at = it_sub.getNext()){
    for (UInt i = 0; i < Dim; ++i){
      at.velocity(i) *= alpha[i];
      if(zerotemperature_dir[i]){
        at.velocity(i) = 0.0;
      }
    }
  }
}
/* -------------------------------------------------------------------------- */

template <typename Cont> 
void StimulationThermostatFiltering<Cont>::initForcesBasedOnFrequency(Cont & cont)
{
  static const UInt Dim = Cont::Dim;

  typename Cont::iterator it_sub = cont.getIterator();
  typedef typename Cont::Ref RefDof; 

  UInt nb_total_freq=0;
  UInt k_min[Dim],k_max[Dim];
  for(UInt i=0; i<Dim; ++i){
    k_min[i] = domain_length[i]/max_lambda[i];
    k_max[i] = k_min[i] + modespacing[i] * (nb_frequency_modes[i]-1);
    nb_total_freq+=nb_frequency_modes[i];
  }

  MathTools::setSeed(seed);
  std::vector<double> random_phase;
  random_phase.resize(2*nb_total_freq);
  for(UInt j = 0; j < 2*nb_total_freq; ++j){
    random_phase[j] = MathTools::uniformRandom(0.0,360.0);
  }
  
  Real conv2 = sqrt(2.*temperature*boltzmann*code_unit_system.kT2fd*code_unit_system.m_tt2f_d)
    /scaling_strength;

  std::vector<Real> random_force;
  random_force.assign(cont.nbElem() * Dim, 0);
  UInt index = 0;
  for(RefDof at = it_sub.getFirst(); !it_sub.end(); at = it_sub.getNext()){
    UInt phi_index=0;
    for(UInt i=0; i<Dim; ++i){
      for(UInt k = k_min[i]; k <= k_max[i]; k=k+modespacing[i])
      {
        Real phipos=random_phase[phi_index*2];
        Real phineg=random_phase[phi_index*2+1];
        Real lambda=domain_length[i]*(1.0/k);
        random_force[index*Dim+i] += cos(phipos+2.0*M_PI/lambda*at.position0(i))+cos(phineg-2.0*M_PI/lambda*at.position0(i));
        ++phi_index;
      }
      at.force(i) += conv2*sqrt(at.mass())*random_force[index*Dim+i];
    }
    index++;
  }
}
/* -------------------------------------------------------------------------- */


template <typename Cont>
void StimulationThermostatFiltering<Cont>::injectHighFrequencyVelocities(Cont & cont) {

  static const UInt Dim = Cont::Dim;

  typename Cont::iterator it = cont.getIterator();  
  typedef typename Cont::Ref RefDof;
  
  STARTTIMER("Filtering MD");
  spatial_filter.setParam("FIELD",_velocity);
  spatial_filter.build(cont);
  STOPTIMER("Filtering MD");

  UInt ind=0;
  for(RefDof at = it.getFirst(); !it.end(); at = it.getNext()){
    for (UInt i = 0; i < Dim; ++i,++ind) {
      at.velocity(i) = spatial_filter.get(ind);
      at.force(i) = 0;
      at.displacement(i) = 0.0;
    }
  }
}

/* -------------------------------------------------------------------------- */
/* LMDESC THERMOSTAT_FILTERING
   TODO
*/
/* LMEXAMPLE STIMULATION thermostat-filter THERMOSTAT_FILTERING TODO */
/* LMHERITANCE action_interface compute_spatial_filter */

template <typename _Input>
inline void StimulationThermostatFiltering<_Input>::declareParams(){

  Stimulation<_Input>::declareParams();
  this->addSubParsableObject(spatial_filter);  
  
  /* LMKEYWORD SCALING_STRENGTH
     This keyword is used to set the damping parameter.
  */
  this->parseKeyword("SCALING_STRENGTH",scaling_strength,1.0);
  
  /* LMKEYWORD STIFFNESS
     This keyword is used to set the stiffness parameter.
  */
  this->parseVectorKeyword("STIFFNESS",spatial_dimension,stiffness,VEC_DEFAULTS(1.,1.,1.));
  
  /* LMKEYWORD DOMAIN_LENGTH
     This keyword sets the domain size in x,y,z directions.
  */
  this->parseVectorKeyword("DOMAIN_LENGTH",spatial_dimension,domain_length,VEC_DEFAULTS(1.,1.,1.));
  /* LMKEYWORD MAX_LAMBDA
     This keyword sets the highest wavelength modes in x,y,z directions.
     These limits are used to build the velocities.
  */
  this->parseVectorKeyword("MAX_LAMBDA",spatial_dimension,max_lambda,VEC_DEFAULTS(1.,1.,1.));
  /* LMKEYWORD TEMPERATURE
     This keyword sets the temperature.
  */
  this->parseKeyword("TEMPERATURE",temperature);
  /* LMKEYWORD NB_FREQUENCY_MODES
     This keyword sets the number of frequency modes in x,y,z directions.
  */
  this->parseVectorKeyword("NB_FREQUENCY_MODES",spatial_dimension,nb_frequency_modes,VEC_DEFAULTS(1u,1u,1u));
  /* LMKEYWORD MODESPACING
     This keyword sets the spacing between modes (wave numbers).
  */  
  this->parseVectorKeyword("MODESPACING",spatial_dimension,modespacing,VEC_DEFAULTS(1u,1u,1u));
  
  /* LMKEYWORD VELOCITYBASED
     This keyword sets flag to use fourierseries based initial velocities.
  */
  this->parseTag("VELOCITYBASED",velocity_based_flag,false);
  /* LMKEYWORD FORCEBASED
     ToDo
  */
  this->parseTag("FORCEBASED",force_based_flag,false);
  /* LMKEYWORD SEED
     This keyword is used in random number generation.
  */
  this->parseKeyword("SEED",seed,32l);
  /* LMKEYWORD ZEROTEMPERATURE_DIR
     This keyword is used to produce zero temperature along a direction.
  */
  this->parseVectorKeyword("ZEROTEMPERATURE_DIR",spatial_dimension,zerotemperature_dir,VEC_DEFAULTS(false,false,false));
  
}

/* -------------------------------------------------------------------------- */

template <typename _Input>
inline void StimulationThermostatFiltering<_Input>::init(){
  if(velocity_based_flag || force_based_flag) this->setParam("STAGE",IntegrationSchemeMask(PRE_DUMP));
  else                                        this->setParam("STAGE",IntegrationSchemeMask(PRE_STEP3));
}

/* -------------------------------------------------------------------------- */
DECLARE_STIMULATION(StimulationThermostatFiltering,LIST_ATOM_MODEL)
DECLARE_STIMULATION(StimulationThermostatFiltering,LIST_CONTINUUM_MODEL)
DECLARE_STIMULATION(StimulationThermostatFiltering,LIST_DD_MODEL)
DECLARE_STIMULATION_REFPOINT(StimulationThermostatFiltering)
DECLARE_STIMULATION_GENERIC_MESH(StimulationThermostatFiltering)
/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__

