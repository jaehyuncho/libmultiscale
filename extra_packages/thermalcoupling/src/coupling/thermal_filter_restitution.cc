/**
 * @file   thermal_filter_restitution.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Fri Jul 11 15:47:44 2014
 *
 * @brief  Spatial GLE coupling method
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

#define TIMER
/* -------------------------------------------------------------------------- */
#include <iostream>
#include <vector>
/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include "thermal_filter_restitution.hh"
#include "lib_bridging.hh"
#include "filter_manager.hh"
#include "filter_geometry.hh"
/* -------------------------------------------------------------------------- */
#define NOT_DEFINED 1e6
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename DomainA, typename DomainC,UInt Dim>
ThermalFilterRestitution<DomainA,DomainC,Dim>::
ThermalFilterRestitution(const std::string & name,
			 DomainA & A,
			 DomainC & C):
  CouplingAtomicContinuum<DomainA,DomainC,Dim>(name,A,C),
  interfaceMeshList("interfaceMeshList:" + name,Dim),
  blockMeshList("blockMeshList:" + name,Dim),
  bridging_zone("bridging_zone:" + name,A,C),
  MDboundary_zone("boundary_zone:" + name,A,C),
  compute_spatial_filter("compute_spatial_filter-" + this->getID(),bridging_zone.pointList),
  compute_extract("computeExtract:" + name,Dim), 
  compute_ekin("computeEkin:" + name,Dim),
  stimulatorGLE("stimulatorGLE:" + name,bridging_zone.pointList)
{
  start_step = 0;
  end_step = UINT_MAX;
  filtering_flag = false;
  gle_damping_flag = false;
  gle_restitution_flag = false;
  langevin_damping_flag = false;
  langevin_restitution_flag = false;
  user_temperature_flag = false;

  kobayashi_flag = false;
  kobayashi_quality = NOT_DEFINED;
  qavg = 0.0;
  nevery = 1;

  // register the various objects
  FilterManager::getManager().addObject(&compute_spatial_filter,false);
  FilterManager::getManager().addObject(&interfaceMeshList,false);
  FilterManager::getManager().addObject(&blockMeshList,false);
  FilterManager::getManager().addObject(&compute_extract,false);
  FilterManager::getManager().addObject(&compute_ekin,false);
}
/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC,UInt Dim>
ThermalFilterRestitution<DomainA,DomainC,Dim>::
~ThermalFilterRestitution() {    

}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::init(){
 
  if (kobayashi_quality != NOT_DEFINED){
    kobayashi_flag = true;
  }

  DUMP("group atom is " << this->comm_group_atomic,DBG_MESSAGE);
  DUMP("group continuum is " << this->comm_group_continuum,DBG_MESSAGE);

  // 1) Mechanical coupling begins here
  //
  // a) initializing FE to MD coupling (constraining FE displacements  
  //with MD displacements)
  // allocate the bridging zone parallel version
  bridging_zone.setParam("GEOMETRY",bridging_geom);
  // selects the fe elements based on the centriod of the geometry
  bridging_zone.setParam("CENTROID",true);
  // set the pbc information
  if(this->is_in_continuum)
    bridging_zone.setPBCPairs(Parent::domC.getPBCpairs());
  // initialize the bridging_zone object  
  bridging_zone.init();
  DUMP("Number of atoms found in " << bridging_zone.getID() << " : " << bridging_zone.pointList.nbElem(),DBG_MESSAGE);
  
  if(this->is_in_continuum){
    DUMP("Computing initial consistent least square constraint",DBG_INFO);
    buildCGMatrix(bridging_zone);
  }

  data_heat_rate.assign(bridging_zone.meshList.nbElem(), 0);

  // b) initializing FE to MD coupling (constraining MD displacements  
  //with FE displacements)
  MDboundary_zone.setParam("GEOMETRY",boundary_geom);
  // set the pbc information
  if(this->is_in_continuum)
    MDboundary_zone.setPBCPairs(Parent::domC.getPBCpairs());
  // initialize the boundary_zone object
  MDboundary_zone.init();
  MDboundary_zone.projectAtomicDOFsOnMesh(_displacement);
  MDboundary_zone.projectAtomicDOFsOnMesh(_velocity);

  // build interface mesh list
  interfaceMeshList.setParam("GEOMETRY",interface_geom);
  interfaceMeshList.setParam("BASED_ON_NODES",true);
  interfaceMeshList.build(this->domC.getContainer());

  DUMP("we have found " << interfaceMeshList.getContainerNodes().nbElem() 
       << " interface nodes",DBG_MESSAGE);

  // build block mesh list
  blockMeshList.setParam("GEOMETRY",block_geom);
  blockMeshList.setParam("BASED_ON_NODES",true);
  blockMeshList.build(this->domC.getContainer());

  DUMP("we have found " << blockMeshList.getContainerNodes().nbElem() 
       << " blocking nodes",DBG_MESSAGE);

  // set the neighbors for the  spatial filter
  compute_spatial_filter.setParam("NEIGHBORS",this->domA.getID());

  stimulatorGLE.setParam("FILTER",compute_spatial_filter.getID());
  stimulatorGLE.getParam("GLE_DAMPING",gle_damping_flag);
  stimulatorGLE.getParam("GLE_RESTITUTION",gle_restitution_flag);
  stimulatorGLE.getParam("LANGEVIN_DAMPING",langevin_damping_flag);
  stimulatorGLE.getParam("LANGEVIN_RESTITUTION",langevin_restitution_flag);
  stimulatorGLE.setParam("WORK_PERATOM",true);
  stimulatorGLE.setParam("WORK",true);
  
  stimulatorGLE.init();
  
  DUMP("Init ... done",DBG_INFO_STARTUP);
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::coupling(CouplingStage stage){

  if(!this->is_in_continuum && !this->is_in_atomic) return;
  
  if (current_step < start_step || current_step >= end_step) return;
  
  /// update the bridging zones for migration
  DUMP("Synch with migration",DBG_INFO);
  bridging_zone.updateForMigration();
  MDboundary_zone.updateForMigration();
  
  if (stage == COUPLING_STEP2){
    /// do the necessary treatment for displacement and then velocities
    this->mechanicalCoupling<_displacement>(bridging_zone);
    this->mechanicalCoupling<_velocity>(bridging_zone);
  }

  if (stage == COUPLING_STEP3){
    /// enforce atomic boundary conditions to match continuum fields
    MDboundary_zone.projectAtomicDOFsOnMesh(_displacement);
    MDboundary_zone.projectAtomicDOFsOnMesh(_velocity);    
  }
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
template <FieldType ftype>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::mechanicalCoupling(BZone & zone) {

  //****************************************************************
  // computing the leastsquare RHS
  //****************************************************************

  std::vector<Real> * atomic_rhs = NULL;
  std::vector<Real> * friction_work = NULL;
  std::vector<Real> * restitution_work = NULL;
  /// if needed do the spatial filtering to build the atomic RHS
  if (this->is_in_atomic){
    if (filtering_flag || gle_damping_flag){
      compute_spatial_filter.setParam("FIELD",ftype);
      compute_spatial_filter.setRelease(0);
      compute_spatial_filter.build(zone.pointList);
      atomic_rhs = &compute_spatial_filter.getArray();
    }
    /// else just extract the field
    else {
      compute_extract.setRelease(0);
      compute_extract.setParam("FIELD",ftype);
      compute_extract.build(zone.pointList);
      atomic_rhs = &compute_extract.getArray();
    }
    if (atomic_rhs->size() == 0) LM_FATAL("filtering/extraction was not done");
  }

  // if(this->is_in_continuum){
  //   if (gle_restitution_flag || langevin_restitution_flag){
  //     if(current_step%nevery==0){
  //       Quantity<Temperature> temperature = getTemperatureAtContinuumInterface();
  //       stimulatorGLE.setParam("TEMPERATURE",temperature);
  //     }
  //   }
  // }

  //****************************************************************
  // if gle friction correct the force for it
  //****************************************************************
  if (this->is_in_atomic){
    if (gle_damping_flag || gle_restitution_flag || langevin_damping_flag || langevin_restitution_flag){
      if (ftype == _velocity) {
	stimulatorGLE.stimulate();
        friction_work = &stimulatorGLE.getFrictionWorkPerAtom().getArray();
        restitution_work = &stimulatorGLE.getRestitutionWorkPerAtom().getArray();
      }
    }
    else{      
      friction_work = new std::vector<Real>(zone.getLocalPoints()*Dim);
      restitution_work = new std::vector<Real>(zone.getLocalPoints()*Dim);
    }
  }

  //****************************************************************
  // transporting the atomic RHS to mesh processors
  //****************************************************************

  if (this->is_in_atomic)
    if (filtering_flag || gle_damping_flag)
      convertToLowPassField<ftype>(*atomic_rhs,zone.pointList);

  if (this->is_in_continuum && !this->is_in_atomic)
    atomic_rhs = new std::vector<Real>(zone.getLocalPoints()*Dim);

  // distribute atomic information to continuum groups
  if (this->comm_group_atomic != this->comm_group_continuum){
    zone.distributeVectorA2B("communicate filtered ",*atomic_rhs,Dim);
    if (ftype == _velocity) {
      zone.distributeVectorA2B("friction work ",*friction_work,1);
      zone.distributeVectorA2B("restitution work ",*restitution_work,1);
    }
  }

  //****************************************************************
  // solve the least square problem
  // uses non lumped least square matrix version (works only in sequential)
  //****************************************************************

  std::vector<Real> data_mesh;
  if (this->is_in_continuum)
    solveLeastSquareRHS(data_mesh, *atomic_rhs,zone);

  //****************************************************************
  // apply the RHS computation 
  // (using a more or less smooth constraint, like kobayashi)
  //****************************************************************

  if (this->is_in_continuum){
    if (kobayashi_flag) this->template applyToContinuum<ftype,true>(data_mesh,zone);
    else this->template applyToContinuum<ftype,false>(data_mesh,zone);
  }

  if (this->is_in_atomic)
    if (kobayashi_flag){
      this->correctAtomsKobayashi<_displacement>(zone);
      this->correctAtomsKobayashi<_velocity>(zone);
    }

  //****************************************************************
  // compute the continuum heat rate based on atomistic heat rate
  // and then apply the continuum heat rate
  //****************************************************************
  
  std::vector<Real> data_mesh_heat_rate;
  if (this->is_in_continuum){
    if (gle_restitution_flag || langevin_restitution_flag){
      if (ftype == _velocity){
        computeContinuumHeatRatePerElement(data_mesh_heat_rate, *friction_work, *restitution_work, zone);
	//applyContinuumHeatRate(data_mesh_heat_rate,zone);

	// start of remove this if not working
	averageContinuumHeatRate(data_mesh_heat_rate, zone);
	if(current_step%nevery==0){
	  applyContinuumHeatRate(data_heat_rate,zone);
	  UInt nb_nodes = zone.meshList.nbElem();
	  data_heat_rate.assign(nb_nodes, 0);
	}
	// end of remove this if not working
      }
    }
  }

  // if(this->is_in_continuum){
  //   if (gle_restitution_flag || langevin_restitution_flag){
  //     blockTemperatureAtContinuumInterface();
  //   }
  // }
    
  //****************************************************************
  /// free memory
  //****************************************************************
  if (this->is_in_continuum && !this->is_in_atomic) delete atomic_rhs;

  DUMP(this->getID() << " : coupling stage all done",DBG_INFO);
}

/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
template <FieldType ftype, bool koba_flag>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
applyToContinuum(std::vector<Real> & data_mesh, BZone & zone) {  

  if(!this->is_in_continuum) return; 

  typename Parent::ContainerNodesSubset & nodeList = zone.meshList.getContainerNodes();
  typename Parent::IteratorNodesSubset it_nodes = nodeList.getIterator();
  typename Parent::RefNode nd;
   
  Real * data_ptr = &data_mesh[0];
  UInt j = 0;
  for (nd = it_nodes.getFirst(); !it_nodes.end() ; nd = it_nodes.getNext(), ++j) {

    LM_ASSERT(zone.node_shape[j] != 0, 
	      "old test of validity should never happen anymore");

    for (UInt i = 0; i < Dim; ++i, ++data_ptr){
      Real val;
      if (koba_flag) {
	val = nd.template field<ftype>(i);
	val += kobayashi_quality * ( *data_ptr - val);
      }
      else val = *data_ptr;
      nd.template field<ftype>(i) = val;
    }
  }
}

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::buildCGMatrix(BZone & zone){
  UInt nb_nodes = zone.meshList.nbElem();
  full_cg_matrix = new math::Matrix(nb_nodes, nb_nodes);
  zone.buildLeastSquareMatrix(*full_cg_matrix);
  full_cg_matrix->factoLU();
  full_cg_matrix->inverse();
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
template <FieldType ftype>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
convertToLowPassField(std::vector<Real> & filtered, ContainerAtomsSubset & atom_list) {

  if(!this->is_in_atomic) return;
  
  IteratorAtomsSubset it = atom_list.getIterator();
  UInt index = 0;
  for(RefAtom at = it.getFirst(); !it.end(); at = it.getNext()) {
    for(UInt i=0; i<Dim; ++i,++index){
      if(ftype == _velocity)
	filtered[index] = at.velocity(i)-filtered[index];
      else if(ftype == _displacement)
	filtered[index] = at.displacement(i)-filtered[index];
    }
  }   
}

/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
solveLeastSquareRHS(std::vector<Real> & data_mesh, 
		    std::vector<Real> & filtered_data_atom,
		    BZone & zone){

  if(this->is_in_continuum){
    
    UInt nb_atoms = zone.getLocalPoints();
    UInt nb_nodes = zone.meshList.nbElem();
    std::vector<Real> local_data_mesh;
    std::vector<Real> local_data_atom;
    std::vector<Real> rhs_nodes;

    data_mesh.assign(nb_nodes*Dim, 0);
    
    for (UInt i = 0; i < Dim; ++i) {
      local_data_atom.assign(nb_atoms, 0);
      for (UInt at = 0; at < nb_atoms; ++at) {
	local_data_atom[at] = filtered_data_atom[at*Dim+i];
      }
      local_data_mesh.assign(nb_nodes, 0);
      rhs_nodes.assign(nb_nodes, 0);
      zone.getShapeMatrix().buildLeastSquareRHS(rhs_nodes,local_data_atom,1);
      full_cg_matrix->rightMultiply(rhs_nodes, local_data_mesh);
      for (UInt nd = 0; nd < nb_nodes; ++nd) {
	data_mesh[nd*Dim+i] = local_data_mesh[nd];
      }
    }    
  }
  zone.copySlaveValues(data_mesh,Dim);
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
computeContinuumHeatRate(std::vector<Real> & data_mesh,
                         std::vector<Real> & friction_work,
                         std::vector<Real> & restitution_work,
                         BZone & zone){

  if(!this->is_in_continuum) return;

  UInt nb_atoms = zone.getLocalPoints();
  UInt nb_nodes = zone.meshList.nbElem();
  std::vector<Real> total_work_atom;
  
  data_mesh.assign(nb_nodes, 0);  
  total_work_atom.assign(nb_atoms, 0);
  Real total_work=0.0;
  for (UInt at = 0; at < nb_atoms; ++at) {
    total_work += friction_work[at]-restitution_work[at];
  }
  for (UInt at = 0; at < nb_atoms; ++at) {
    total_work_atom[at] = total_work/nb_atoms;
  }
  zone.getShapeMatrix().buildLeastSquareRHS(data_mesh,total_work_atom,1);
  zone.copySlaveValues(data_mesh,1);
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
computeContinuumHeatRatePerElement(std::vector<Real> & data_mesh,
                         std::vector<Real> & friction_work,
                         std::vector<Real> & restitution_work,
                         BZone & zone){

  if(!this->is_in_continuum) return;

  UInt nb_atoms = zone.getLocalPoints();
  UInt nb_nodes = zone.meshList.nbElem();
  std::vector<Real> total_work_atom;
  
  data_mesh.assign(nb_nodes, 0);
  total_work_atom.assign(nb_atoms, 0);
  for (UInt at = 0; at < nb_atoms; ++at) {
    total_work_atom[at] = friction_work[at]-restitution_work[at];
  }
  //zone.averageOnElements()
  zone.getShapeMatrix().buildLeastSquareRHS(data_mesh,total_work_atom,1);
  zone.copySlaveValues(data_mesh,1);
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
averageContinuumHeatRate(std::vector<Real> & data_mesh,       
                         BZone & zone){

  if(!this->is_in_continuum) return;

  typename Parent::ContainerNodesSubset & nodeList = zone.meshList.getContainerNodes();
  typename Parent::IteratorNodesSubset it_nodes = nodeList.getIterator();
  typename Parent::RefNode nd;
  
  UInt j = 0;
  for (nd = it_nodes.getFirst(); !it_nodes.end() ; nd = it_nodes.getNext(), ++j) {

    LM_ASSERT(zone.node_shape[j] != 0,
	      "old test of validity should never happen anymore");

    data_heat_rate[j] += data_mesh[j];
  }
  if(current_step%nevery==0){
    UInt j = 0;
    for (nd = it_nodes.getFirst(); !it_nodes.end() ; nd = it_nodes.getNext(), ++j) {
      
      LM_ASSERT(zone.node_shape[j] != 0, 
    		"old test of validity should never happen anymore");
      
      data_heat_rate[j] /= nevery;
    }

  }
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::applyContinuumHeatRate(std::vector<Real> & data_mesh, BZone & zone) {

  if(!this->is_in_continuum) return;

  typename Parent::ContainerNodesSubset & nodeList = zone.meshList.getContainerNodes();
  typename Parent::IteratorNodesSubset it_nodes = nodeList.getIterator();
  typename Parent::RefNode nd;

  // typename Parent::IteratorNodesSubset it_nodes = 
  //   interfaceMeshList.getContainerNodes().getIterator();
   
  UInt j = 0;
  for (nd = it_nodes.getFirst(); !it_nodes.end() ; nd = it_nodes.getNext(), ++j) {

    LM_ASSERT(zone.node_shape[j] != 0, 
	      "old test of validity should never happen anymore");

    nd.externalHeatRate() = data_mesh[j];
  }
}
/* -------------------------------------------------------------------------- */


/* -------------------------------------------------------------------------- */
/* Methods not used yet                                                       */
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
Real ThermalFilterRestitution<DomainA,DomainC,Dim>::getTemperatureAtContinuumInterface() {

  typename Parent::RefNode nd;
  typename Parent::IteratorNodesSubset it_nodes = 
    //MDboundary_zone.meshList.getContainerNodes().getIterator();
    interfaceMeshList.getContainerNodes().getIterator();
    
  
  Real T=0.0;
  for (nd = it_nodes.getFirst(); !it_nodes.end() ; nd = it_nodes.getNext()) {
    T += nd.temperature();
  }
  T /= interfaceMeshList.getContainerNodes().nbElem();
  //T /= MDboundary_zone.meshList.getContainerNodes().nbElem();

  return T;
}
/* -------------------------------------------------------------------------- */


template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::blockTemperatureAtContinuumInterface() {

  if(!this->is_in_continuum) return;
  typename Parent::RefNode nd;

  typename Parent::IteratorNodesSubset it_nodes = 
    blockMeshList.getContainerNodes().getIterator();

  Real T = getTemperatureAtContinuumInterface();  
  for (nd = it_nodes.getFirst(); !it_nodes.end() ; nd = it_nodes.getNext()) {
    nd.temperature() = T;
  }
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
template <FieldType ftype>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
correctAtomsKobayashi(BZone & zone) {
  
  UInt natom = zone.getLocalPoints();
  std::vector<Real> data_atomic;
  data_atomic.assign(natom*Dim, 0);
  
  IteratorAtomsSubset it = zone.pointList.getIterator();
  typename Parent::RefAtom at;
  zone.projectAtomicDOFsOnMesh(ftype, data_atomic);
  Real * data_ptr = &data_atomic[0];

  for (at = it.getFirst() ; !it.end(); at = it.getNext()) {
    for (UInt i = 0; i < Dim; ++i, ++data_ptr) {
      Real val = at.template field<ftype>(i);
      at.template field<ftype>(i) += kobayashi_quality * (*data_ptr - val);
    } 
  }
}
/* -------------------------------------------------------------------------- */

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::
clearAll(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */

  /* LMDESC THERMALFILTER 
     Spatial GLE coupling method\			\
     This keyword is used to set a coupling method
     based on spatial Generalized Langevin dynamics.
     The coupling between molecular dynamics and
     finite elements is done based on Spatial GLE.   
  */

  /* LMHERITANCE stimulation_generalizedlangevin compute_spatial_filter compute_extract  */

  /* LMEXAMPLE 
     One dimensional example for GLE damping and restitution: \		\
     COUPLING_CODE mdDomain feDomain THERMALFILTER MECHANICAL_BOUNDARY boundaryGeom MECHANICAL_GEOM bridgingGeom \
     GRID_DIVISIONX 2 GRID_DIVISIONY 2 GRID_DIVISIONZ 2 \
     GLE\_DAMPING\_RESTITUTION \
     FILTER\_SIZE 40*r0 FILTER\_NPOINT 1000 DENSITY r0 FUNCTION highpass \
     RCUT 40*r0 CUTOFF\_WAVELENGTH 20*r0 DAMPING STIFFNESS 11.26 \
     DOMAIN\_LENGTH 1000*r0 MAX\_LAMBDA 4*r0 MODESPACING 1 NB\_FREQUENCY_MODES 241 \
     R0 r0 LATTICE\_TYPE mono\_atom\_1d ATOM\_MASS 39.95 START 1003 \\

     One dimensional example for GLE damping: \				\
     COUPLING\_CODE mdDomain feDomain THERMALFILTER MECHANICAL\_BOUNDARY boundaryGeom MECHANICAL\_GEOM bridgingGeom \
     GRID\_DIVISIONX 2 GRID\_DIVISIONY 2 GRID\_DIVISIONZ 2 \
     GLE\_DAMPING FILTER\_SIZE 40*r0 FILTER\_NPOINT 1000 DENSITY r0 FUNCTION highpass \
     RCUT 40*r0 CUTOFF\_WAVELENGTH 20*r0 DAMPING 1000 START 1003 \\

     One dimensional example for filtering: \				\
     COUPLING\_CODE mdDomain feDomain THERMALFILTER MECHANICAL\_BOUNDARY boundaryGeom MECHANICAL\_GEOM bridgingGeom \
     GRID\_DIVISIONX 2 GRID\_DIVISIONY 2 GRID\_DIVISIONZ 2 \
     FILTERING FILTER\_SIZE 40*r0 FILTER\_NPOINT 1000 DENSITY r0 FUNCTION highpass \
     RCUT 40*r0 CUTOFF\_WAVELENGTH 20*r0 START 1003 \\

     Two dimensional example for GLE damping and restitution: \		\
     COUPLING\_CODE mdDomain feDomain THERMALFILTER MECHANICAL\_BOUNDARY boundaryGeom MECHANICAL\_GEOM bridgingGeom \
     GRID\_DIVISIONX 2 GRID\_DIVISIONY 2 GRID\_DIVISIONZ 2 \
     GLE\_DAMPING\_RESTITUTION \
     FILTER\_SIZE 40*r0 FILTER\_NPOINT 1000 DENSITY r0*r1/2 FUNCTION highpass \
     RCUT 40*r0 CUTOFF\_WAVELENGTH 20*r0 DAMPING 1000 STIFFNESS 11.26 11.26 \
     DOMAIN\_LENGTH 1000*r0 4*r1 MAX\_LAMBDA 4*r0 4*r1 MODESPACING 1 1 NB\_FREQUENCY\_MODES 241 1 \
     R0 r0 r1 LATTICE\_TYPE hex\_2d ATOM\_MASS 39.95 START 1003 \		\

*/

template <typename DomainA, typename DomainC,UInt Dim>
void ThermalFilterRestitution<DomainA,DomainC,Dim>::declareParams(){

  this->addSubParsableObject(compute_spatial_filter);
  this->addSubParsableObject(compute_extract);
  this->addSubParsableObject(bridging_zone);
  this->addSubParsableObject(MDboundary_zone);
  this->addSubParsableObject(stimulatorGLE);

 /* LMKEYWORD MECHANICAL_GEOM
     This keyword is used to set the zone for mechanical coupling.
     In this zone, a projection of the atomic description is imposed
     on to the finite elements.
  */
  this->parseKeyword("MECHANICAL_GEOM",bridging_geom);
  /* LMKEYWORD MECHANICAL_BOUNDARY
     This keyword is used to set the zone for mechanical coupling.
     In this zone, atomic degrees of freedom are dictated from
     the finite elements degrees of freedom.     
  */
  this->parseKeyword("MECHANICAL_BOUNDARY",boundary_geom);
  /* LMKEYWORD INTERFACE_GEOM
     This keyword is used to set the zone for temperature interface.
  */
  this->parseKeyword("INTERFACE_GEOM",interface_geom);
  /* LMKEYWORD BLOCK_GEOM
     This keyword is used to set the zone for blocking temperature.
  */
  this->parseKeyword("BLOCK_GEOM",block_geom);

  /* LMKEYWORD FILTERING
     bool(1)
     The FILTERING keyword should be used to switch filtering.
     Default value = false.
  */
  this->parseTag("FILTERING",filtering_flag,false);

  /* LMKEYWORD START
     Integer(1)
     The START keyword initiates the coupler at a given time.
     Default value = 0.
  */
  this->parseKeyword("START",start_step,0u);

  /* LMKEYWORD END
     Integer(1)
     The END keyword ends the coupler at a given time.
     Default value = UINT\_MAX.
  */
  this->parseKeyword("END",end_step,lm_uint_max);

  /* LMKEYWORD KOBAYASHI_QUALITY
     Real(1)
     TODO
  */

  this->parseKeyword("KOBAYASHI_QUALITY",kobayashi_quality,1e-3);

  /* LMKEYWORD EQUI_TEMP
     bool(1)
     The EQUI\_TEMP keyword should be used finite temperature equilibrium studies.
     Default value = false.
  */
  this->parseTag("EQUI_TEMP",user_temperature_flag,false);
}

/* -------------------------------------------------------------------------- */

DECLARE_ATOMIC_CONTINUUM_TEMPLATE(ThermalFilterRestitution)
__END_LIBMULTISCALE__
