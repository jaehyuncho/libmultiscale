/**
 * @file   stimulation_generalizedlangevin.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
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
#define TIMER
#include "lm_common.hh"
#include "stimulation_generalizedlangevin.hh"
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "container_array.hh"
#include "filter.hh"
#include "filter_manager.hh"
#include "ref_point_data.hh"
#include "units_converter.hh"
#include <iostream>
using namespace std;
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */

template <typename _Input>
StimulationGeneralizedLangevin<_Input>::StimulationGeneralizedLangevin(const std::string & name,ComponentLMInterface & d):
  StimulationLangevin<_Input>(name,d),spatial_filter_id(invalidFilter) {
  
  langevin_damping_flag = false;
  gle_damping_flag = false;
  gle_restitution_flag = false;
  langevin_restitution_flag = false;
  
  lattice_type=_not_defined;
  nb_modes = 1;
  max_lambda = 1.0;
  min_lambda = 1.0;
  stiffness = 1.0;
}

/* -------------------------------------------------------------------------- */

template <typename _Input>
StimulationGeneralizedLangevin<_Input>::~StimulationGeneralizedLangevin(){

}

/* -------------------------------------------------------------------------- */


template <typename Cont>
void StimulationGeneralizedLangevin<Cont>::stimulate(Cont & cont, UInt stage)
{
  if (this->compute_work_flag && this->compute_work_peratom_flag) 
    this->stimulate<true,true>(cont,stage);
  else if ((!this->compute_work_flag) && this->compute_work_peratom_flag) 
    this->stimulate<false,true>(cont,stage);
  else if ((!this->compute_work_flag) && (!this->compute_work_peratom_flag)) 
    this->stimulate<false,false>(cont,stage);
  else if (this->compute_work_flag && (!this->compute_work_peratom_flag)) 
    this->stimulate<true,false>(cont,stage);

  else LM_FATAL("internal error: should not happend");  
}
/* -------------------------------------------------------------------------- */
  


template <typename Cont>
template <bool computeWork, bool computeWorkPerAtom>
void StimulationGeneralizedLangevin<Cont>::stimulate(Cont & cont, UInt stage)
{

  STARTTIMER("SpatialFilter");

  ComputeSpatialFilter<Cont> * spatial_filter = NULL;
  if(gle_damping_flag){  
    // initialize the spatial filter
    spatial_filter = 
      dynamic_cast<ComputeSpatialFilter<Cont> * >(FilterManager::getManager().
						  getObject(spatial_filter_id));
    if (!spatial_filter) LM_FATAL("the filter id was not a ComputeSpatialFilter");
  }

  std::vector<Real> * atomic_rhs = NULL;
  /// if needed do the spatial filtering to build the atomic RHS
  if (gle_damping_flag){
    spatial_filter->build();
    atomic_rhs = &spatial_filter->getArray();
    if (atomic_rhs->size() == 0) LM_FATAL("filtering/extraction was not done");
  }

  STOPTIMER("SpatialFilter");


  //****************************************************************
  // if gle friction correct the force for it
  //****************************************************************
  if (computeWork) this->resetOldWorkPerAtom(cont);

  if (gle_damping_flag) gleFrictionCorrection<computeWork,computeWorkPerAtom>(*atomic_rhs, cont);
  else if (langevin_damping_flag) this->template frictionCorrection<computeWork,computeWorkPerAtom>(cont);
  if (gle_restitution_flag) gleRestitutionCorrection<computeWork,computeWorkPerAtom>(cont);
  else if (langevin_restitution_flag) this->template restitutionCorrection<computeWork,computeWorkPerAtom>(cont);

  if (computeWork) this->gatherWork(cont);
}
/* -------------------------------------------------------------------------- */

template <typename Cont>
template <bool computeWork, bool computeWorkPerAtom>
void StimulationGeneralizedLangevin<Cont>::gleFrictionCorrection(std::vector<Real> & filtered_velocity, Cont & cont) {

  STARTTIMER("gleFrictionCorrection");

  static const UInt Dim = Cont::Dim;
  typedef typename Cont::Ref RefDof;
  typename Cont::iterator it = cont.getIterator();

  UnitsConverter unit;
  unit.setOutUnits(real_unit_system);
  unit.setInUnits(code_unit_system);
  unit.computeConversions();
  
  Real conv1 = code_unit_system.mv_t2f/this->damp;

  this->friction_work = 0;
  
  UInt index = 0;
  for(RefDof at = it.getFirst(); !it.end(); at = it.getNext(),++index) {
    Real gamma1 = -conv1*at.mass();
    
    for(UInt i=0; i < Dim; ++i){

      Real friction_term = 0;
      friction_term = gamma1*filtered_velocity[index*Dim+i];
      if (computeWork) 
	this->template accountFrictionWork<computeWork,computeWorkPerAtom>(friction_term,at.velocity(i),index*Dim+i);

      at.force(i) += friction_term;
    }
  }

  STOPTIMER("gleFrictionCorrection");
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
template <bool computeWork, bool computeWorkPerAtom>
void StimulationGeneralizedLangevin<Cont>::gleRestitutionCorrection(Cont & cont) {

  STARTTIMER("gleRestitutionCorrection-init");

  static const UInt Dim = Cont::Dim;
  typedef typename Cont::Ref RefDof;
  typename Cont::iterator it = cont.getIterator();
  UInt nb_total_modes = wave_numbers.size()/Dim;

  Real conv2 = sqrt(2.*Dim*boltzmann*this->temperature*code_unit_system.kT2fd*
                    code_unit_system.m_tt2f_d/nb_total_modes)/this->damp;

  //  DUMP("temperature = " << this->temperature,DBG_MESSAGE);
  // DUMP("code_unit_system.kT2fd = " << code_unit_system.kT2fd,DBG_MESSAGE);
  // DUMP("code_unit_system.m_tt2f_d = " << code_unit_system.m_tt2f_d,DBG_MESSAGE);
  // DUMP("nb_frequency_modes[0] = " << nb_frequency_modes[0],DBG_MESSAGE);
  // DUMP("this->damp = " << this->damp,DBG_MESSAGE);

  this->restitution_work = 0;
  UInt index = 0;
  STOPTIMER("gleRestitutionCorrection-init");
  STARTTIMER("gleRestitutionCorrection");
  for(RefDof at = it.getFirst(); !it.end(); at = it.getNext(),++index){
    // compute the restitution force
    Real * k_ptr = &wave_numbers[0];
    Real * pol_ptr = &dispersion_polarization[0];
    Real * phipos_ptr = &random_phase[0];
    Real * omega_ptr = &dispersion_table[0];
    Real restitution_term[Dim];
    for (UInt i = 0; i < Dim; ++i) restitution_term[i] = 0.; 

    for(UInt index_k = 0; index_k < nb_total_modes; ++index_k, 
	  k_ptr += Dim, 
	  pol_ptr += Dim,
	  phipos_ptr += 1,
	  omega_ptr += 1
	){
      
      Real omega_t = *omega_ptr * current_step * this->timestep;
      Real k_x = 0.0;
      for (UInt i = 0; i < Dim; ++i) k_x += k_ptr[i]*at.position0(i);
      Real _cos = cos(omega_t + *phipos_ptr + k_x);
      DUMP("k[" << index_k/2 << "] = " << k_ptr[0]  
	   << " = k*[" << index_k/2 << "] = " << k_ptr[0]*r0 << " _cos = " << _cos
	   << " omega = " << *omega_ptr,DBG_DETAIL) ;

      for (UInt i = 0; i < Dim; ++i) {
	DUMP("computed pol " << pol_ptr[i],DBG_ALL);
	DUMP("adding to random force " << _cos*pol_ptr[i],DBG_ALL);
	restitution_term[i] += _cos*pol_ptr[i];
      }
    }
    // update the force with GLE restitution force term
    Real gamma2 = conv2*sqrt(at.mass());
    for (UInt i = 0; i < Dim; ++i) {
      // DUMP("random_force[" << index << "] = " << restitution_term[i],DBG_MESSAGE);
      // DUMP("factor = " << gamma2,DBG_MESSAGE);
      restitution_term[i] *= gamma2;
      //      DUMP("restitution_term[" << i << "] = " << restitution_term[i],DBG_MESSAGE);
      if (computeWork) 
	this->template accountRestitutionWork<computeWork,computeWorkPerAtom>(restitution_term[i],
									      at.velocity(i),
									      index*Dim+i);
      DUMP("adding force " << restitution_term[i],DBG_DETAIL);
      at.force(i) += restitution_term[i];
    }
  }
  STOPTIMER("gleRestitutionCorrection");
}
/* -------------------------------------------------------------------------- */

template <typename _Input>
inline void StimulationGeneralizedLangevin<_Input>::init(){
  
  if(gle_damping_flag){  
    // initialize the spatial filter
    ComputeSpatialFilter<_Input> * spatial_filter = 
      dynamic_cast<ComputeSpatialFilter<_Input>*>(FilterManager::getManager().
						  getObject(spatial_filter_id));
    if (!spatial_filter) LM_FATAL("the filter id was not a ComputeSpatialFilter");
    
    if (spatial_filter->getInput() != this->getInput()) 
      LM_FATAL("This stimulator ( " << this->getID() << ") and its compute "
	       << spatial_filter->getID() << " have different inputs ");
    
    spatial_filter->setParam("FIELD",_velocity);  
    spatial_filter->setParam("FUNCTION",std::string("highpass"));
    std::string subset_id = invalidFilter;
    spatial_filter->getParam("NEIGHBORS",subset_id);
    if (subset_id == invalidFilter) 
      LM_FATAL("a subset on which to extract neighbor information must be provided");
  }
  if(gle_restitution_flag){
    if(lattice_type == _not_defined){
      DUMP("LATTICE_TYPE is not defined. It is required for gle restittuin",DBG_WARNING);
    }  
    initializeGLERestitution();
  }
}
/* -------------------------------------------------------------------------- */

template <typename _Input>
inline void StimulationGeneralizedLangevin<_Input>::initializeGLERestitution(){

  MathTools::setSeed(this->seed);

  static const UInt Dim = _Input::Dim;
  if (Dim == 1) generate1DWavenumberSpace(0);
  if (Dim == 2) generate2DWavenumberSpace();
  UInt nb_total_freq = wave_numbers.size()/Dim;

  random_phase.assign(nb_total_freq, 0);
  // iterate through frequencies
  for(UInt k = 0; k < nb_total_freq; ++k)
    random_phase[k] = MathTools::uniformRandom(0.0,2.0*M_PI);  

  // precompute the dispersion
  DispersionRelation dispersion_relation(stiffness,atom_mass,r0);
  dispersion_table = dispersion_relation.compute(wave_numbers,lattice_type,0);
  dispersion_polarization = dispersion_relation.computePolarization(wave_numbers,lattice_type,0);
}
/* -------------------------------------------------------------------------- */

template <typename _Input>
void StimulationGeneralizedLangevin<_Input>::generate1DWavenumberSpace(UInt direction){

  Real k_min;
  Real k_max;
  
  k_min = 2.*M_PI/max_lambda;
  k_max = 2.*M_PI/min_lambda;

  DUMP("kmin = " << k_min << " kmax = " << k_max,DBG_MESSAGE);

  UInt nb_total_modes = nb_modes;
  wave_numbers.clear();
  for(UInt m = 0; m < nb_total_modes/2; ++m){  
    Real k = k_min
      + (k_max - k_min)*m*1./(nb_total_modes/2);
    
    for (UInt l = 0; l < spatial_dimension; ++l) {
      if (direction == l) wave_numbers.push_back(k);
      else wave_numbers.push_back(0);
    }
    for (UInt l = 0; l < spatial_dimension; ++l) {
      if (direction == l) wave_numbers.push_back(-k);
      else wave_numbers.push_back(0);
    }
  }
}
/* -------------------------------------------------------------------------- */

template <typename _Input>
void StimulationGeneralizedLangevin<_Input>::generate2DWavenumberSpace(){

  Real k_min;
  Real k_max;
  
  k_min = 2.*M_PI/max_lambda;
  k_max = 2.*M_PI/min_lambda;

    DUMP("kmin = " << k_min
	 << " kmax = " << k_max,DBG_MESSAGE);


  wave_numbers.clear();
  Real stepk = k_max/nb_modes;

  for(Real kx = -k_min; kx < k_max+stepk/2; kx += stepk){  
    for(Real ky = -k_min; ky < k_max+stepk/2; ky += stepk){  
      
      Real k = sqrt(kx*kx+ky*ky);
      if (k >= k_min && k <= k_max) {
	wave_numbers.push_back(kx);
	wave_numbers.push_back(ky);
      }
    }
  }
}

/* -------------------------------------------------------------------------- */

/* LMDESC GLE
   TODO
*/    

/* LMEXAMPLE TODO */

/* LMHERITANCE stimulation_langevin */

template <typename _Input>
inline void StimulationGeneralizedLangevin<_Input>::declareParams(){

  StimulationLangevin<_Input>::declareParams();

  /* LMKEYWORD ATOM_MASS 
     This keyword is used set the mass of atom.
  */
  this->parseKeyword("ATOM_MASS",atom_mass);

  /* LMKEYWORD R0 
     This keyword is used set the interatomic distance
  */
  this->parseKeyword("R0",r0);
  
  /* LMKEYWORD FILTER
     This keyword is used to specify the compute id incharge of computing
     the spatial filter
  */
  
  this->parseKeyword("FILTER",spatial_filter_id,invalidFilter);
  
  /* LMKEYWORD GLE_DAMPING
     bool(1)
     The GLE\_DAMPING keyword should be used
     to switch SPATIAL GLE DYNAMICS with damping.
  */
  this->parseTag("GLE_DAMPING",gle_damping_flag,false);
  
  /* LMKEYWORD GLE_RESTITUTION
     bool(1)
     The GLE\_RESTITUTION keyword should be used
     to switch SPATIAL GLE DYNAMICS with restitution.
  */
  this->parseTag("GLE_RESTITUTION",gle_restitution_flag,false);
  
  /* LMKEYWORD LANGEVIN_DAMPING
     bool(1)
     The LANGEVIN\_DAMPING keyword should be used
     to switch LANGEVIN DYNAMICS with damping.
  */
  this->parseTag("LANGEVIN_DAMPING",langevin_damping_flag,false);
  
  /* LMKEYWORD LANGEVIN_RESTITUTION
     bool(1)
     The LANGEVIN\_RESTITUTION keyword should be used
     to switch LANGEVIN DYNAMICS with restitution.
  */
  this->parseTag("LANGEVIN_RESTITUTION",langevin_restitution_flag,false);
  
  /* LMKEYWORD MAX_LAMBDA
     This keyword sets the maximum wavelength 
     for restituting process. It should be expressed in terms of r0.
     This value should be less than the cutoff wavelength.
  */  
  this->parseKeyword("MAX_LAMBDA",max_lambda);
  
  /* LMKEYWORD MIN_LAMBDA
     This keyword sets the maximum wavelength 
     for restituting process. It should be expressed in terms of r0.
     This value should be less than the cutoff wavelength.
  */  
  this->parseKeyword("MIN_LAMBDA",min_lambda);
  
  /* LMKEYWORD NB_MODES
     This keyword sets the number of modes in x,y,z directions.
     useful for GLE restitution process.
     NOTE : Large values means computationally expensive
  */
  this->parseKeyword("NB_MODES",nb_modes);
  
  /* LMKEYWORD STIFFNESS
     This keyword sets the elastic stiffness
     to compute GLE restitution force.
  */
  this->parseKeyword("STIFFNESS",stiffness,0.);
  
  /* LMKEYWORD LATTICE_TYPE 
     This keyword is used set the lattice type.
  */
  this->parseKeyword("LATTICE_TYPE",lattice_type);
  
}
/* -------------------------------------------------------------------------- */


DECLARE_STIMULATION(StimulationGeneralizedLangevin,LIST_ATOM_MODEL)
DECLARE_STIMULATION(StimulationGeneralizedLangevin,LIST_CONTINUUM_MODEL)
DECLARE_STIMULATION(StimulationGeneralizedLangevin,LIST_DD_MODEL)
DECLARE_STIMULATION_REFPOINT(StimulationGeneralizedLangevin)
DECLARE_STIMULATION_GENERIC_MESH(StimulationGeneralizedLangevin)

__END_LIBMULTISCALE__
