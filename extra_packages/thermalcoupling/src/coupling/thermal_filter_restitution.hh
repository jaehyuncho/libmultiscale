/**
 * @file   thermal_filter_restitution.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Thu Sep 18 10:34:22 2014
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

#ifndef THERMAL_FILTER_RESTITUTION_H
#define THERMAL_FILTER_RESTITUTION_H

/* -------------------------------------------------------------------------- */
#include "lib_continuum.hh"
#include "lib_md.hh"
#include "coupling_atomic_continuum.hh"
#include "bridging_atomic_continuum.hh"
#include "compute_extract.hh"
#include "compute_spatial_filter.hh"
#include "compute_ekin.hh"
#include "dispersion_relation.hh"
#include "stimulation_generalizedlangevin.hh"
/* -------------------------------------------------------------------------- */
#include <sstream>
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

/** this class implements the thermal coupling method
    based on Generalized Langevin equation using
    spatial filtering
*/

template <typename DomainA, typename DomainC,UInt Dim>
class ThermalFilterRestitution : public CouplingAtomicContinuum<DomainA,DomainC,Dim>
{
  
public:
  
  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */
  typedef typename DomainA::ContainerAtoms::Ref RefAtom;
  typedef typename DomainA::ContainerAtoms::iterator IteratorAtoms;
  typedef typename DomainA::ContainerAtoms ContainerAtoms;
  typedef ContainerArray<RefAtom> ContainerAtomsSubset;
  typedef typename ContainerArray<RefAtom>::iterator IteratorAtomsSubset;
  typedef CouplingAtomicContinuum<DomainA,DomainC,Dim> Parent;
  typedef BridgingAtomicContinuum<DomainA,DomainC,Dim> BZone;
  typedef typename DomainC::ContainerPoints::ContainerSubset ContainerMeshSubset;
  typedef typename DomainC::ContainerPoints ContainerMesh;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  
  ThermalFilterRestitution(const std::string & name, 
			   DomainA & A,
			   DomainC & C);
  
  ~ThermalFilterRestitution();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

public:

  //! do the actual coupling
  void coupling(CouplingStage stage);
  //! initialization function
  void init();
  //! set the parameter keywords
  void declareParams();

protected:

  //! function that imposes Atomic DOFs onto Continuum
  template <FieldType ftype, bool koba_flag> void applyToContinuum(std::vector<Real> & data_mesh, BZone & zone);
  //! function to do the mechanical coupling
  template <FieldType ftype> void mechanicalCoupling(BZone & zone);
  //! convert a field from high pass to low pass
  template <FieldType ftype>
  void convertToLowPassField(std::vector<Real> & filtered, ContainerAtomsSubset & atom_list);
  //! function to build full least square(coarse grained) matrix
  void buildCGMatrix(BZone & zone);
  //! solve the leastsquare problem provided an atomic field
  void solveLeastSquareRHS(std::vector<Real> & data_mesh, 
			   std::vector<Real> & filtered_data_atom,
			   BZone & zone);
  //! compute the continuum heat rate based on atomistic heat rate
  void computeContinuumHeatRate(std::vector<Real> & data_mesh,
                                std::vector<Real> & friction_work,
                                std::vector<Real> & restitution_work,
                                BZone & zone);
  //! compute the continuum heat rate per element based on atomistic heat rate
  void computeContinuumHeatRatePerElement(std::vector<Real> & data_mesh,
                                std::vector<Real> & friction_work,
                                std::vector<Real> & restitution_work,
                                BZone & zone);
  //! apply heat rate on the mesh in the bridging zone
  void applyContinuumHeatRate(std::vector<Real> & data_mesh,BZone & zone);
  //! get temperature at the continuum interface as input for restitution
  Real getTemperatureAtContinuumInterface();
  //! assign temperature of the blocked geom based on interface temperature
  void blockTemperatureAtContinuumInterface();
  //! average the mesh heat rate
  void averageContinuumHeatRate(std::vector<Real> & data_mesh,       
			   BZone & zone);

  /* ------------------------------------------------------------------------ */
  /* Methods not used yet                                                     */
  /* ------------------------------------------------------------------------ */
  //! correct the atomic field based on kobayashi's method
  template <FieldType ftype> void correctAtomsKobayashi(BZone & zone);

public:

  //! cleaning function
  void clearAll();


  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

 protected:

  //! buffer geometry 
  GeomID buffer_geom;
  //! bridging geometry 
  GeomID bridging_geom;
  //! boundary geometry 
  GeomID boundary_geom;
  //! interface geometry
  GeomID interface_geom;
  //! temperature blocking geometry 
  GeomID block_geom;

  //! generic container that contains the nodes and element references that belong to the interface geometry
  FilterGeometry<ContainerMesh> interfaceMeshList;
  //! generic container that contains the nodes and element references that belong to the block geometry
  FilterGeometry<ContainerMesh> blockMeshList;

  //! The bridging zone
  BZone bridging_zone;
  //! The bridge zone used for surface effects
  BZone MDboundary_zone;
  //! Spatial filter 
  ComputeSpatialFilter<ContainerAtomsSubset> compute_spatial_filter;
  //! extractor filter 
  ComputeExtract<ContainerAtomsSubset> compute_extract;
  //! compute kinetic energy
  ComputeEKin<ContainerAtomsSubset> compute_ekin;
  //! compute potential energy
  //  ComputeEPot compute_epot;

  //! the stimulator to do the GLE stuff
  StimulationGeneralizedLangevin<ContainerAtomsSubset> stimulatorGLE;

  //! start step where coupling should start
  UInt start_step;
  //! end step where coupling should end
  UInt end_step;
  //! kobayashi quality parameter
  Real kobayashi_quality;
  //! flag to activate filtering without damping
  bool filtering_flag;
  //! flag to activate GLE damping
  bool gle_damping_flag;
  //! flag to activate GLE restitution
  bool gle_restitution_flag;
  //! flag to activate LANGEVIN damping
  bool langevin_damping_flag;
  //! flag to activate LANGEVIN restitution
  bool langevin_restitution_flag;
  //! flag to activate kobayashi coupling
  bool kobayashi_flag;
  // Vector * rhs;
  math::Matrix * full_cg_matrix;
  // average heat rate in the bridging zone
  Real qavg;
  // numbe of steps for averaging
  UInt nevery;
  // vector to store the external heat rate 
  std::vector<Real> data_heat_rate;
  //! flag to activate user defined temperature
  bool user_temperature_flag;
};
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif //THERMAL_FILTER_RESTITUTION_H
