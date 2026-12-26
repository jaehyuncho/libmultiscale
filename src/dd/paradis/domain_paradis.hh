/**
 * @file   domain_paradis.hh
 *
 * @author Till Junge <till.junge@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 * @author Max Hodapp <max.hodapp@epfl.ch>
 *
 * @date   Fri Jul 11 15:47:44 2014
 *
 * @brief  ParaDiS domain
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

#ifndef __LIBMULTISCALE_DOMAIN_PARADIS_HH__
#define __LIBMULTISCALE_DOMAIN_PARADIS_HH__
/* -------------------------------------------------------------------------- */

#include "domain_dd.hh"
#include "container_paradis.hh"
#include "container_array.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

/**
 * Class DummySource
 * DD dummy container (defect fictive container ?)
 */

typedef ContainerPARADISNode DummySource;
typedef ContainerPARADISNode DummyObstacle;

/* -------------------------------------------------------------------------- */

/**
 * Class DomainPARADIS
 * domain to implement the plugin interface to PARADIS dislocation dynamics
 */

class DomainPARADIS :
  public DomainDD<ContainerPARADISNode,DummySource,DummyObstacle,3>
{

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  DomainPARADIS(DomainID ID,CommGroup GID) :
    DomainDD<ContainerPARADISNode,DummySource,DummyObstacle,3>(ID,GID)
  {this->startCycle = 0;}


  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  void performStep1();
  void performStep2();
  void performStep3();
  void performStep4();
  void performStep5();

  void imageForce(const double* position, const double* normal, double* force);

  void getSubDomainDimensions(Real * xmin,Real * xmax){LM_TOIMPLEMENT;};

  void getDomainDimensions(Real * xmin,Real * xmax) {
    for (UInt dir = 0 ;  dir < this->getDim() ; ++dir) {
      xmin[dir] = this->paradis_ptr->param->minCoordinates[dir];
      xmax[dir] = this->paradis_ptr->param->maxCoordinates[dir];
    }
  };

  //! compute displacement field for a set of positions
  void computeDisplacements(std::vector<Real> & positions,
                            std::vector<Real> & displacements);

  //! compute displacement field for a position with a given segment
  void computeStresses(std::vector<Real> & positions,
                       std::vector<Real> & stresses);
  // ParaDiS appliedStress is [xx yy zz yz zx xy], as the LM order
  void getAppliedStress(Real * s){
    for (UInt i = 0; i < 6; ++i) s[i] = this->paradis_ptr ? this->paradis_ptr->param->appliedStress[i] : 0.;
  }
  Real getDDTime(){ return this->paradis_ptr ? this->paradis_ptr->param->timeNow : 0.; }
  void getNodalData(std::vector<int> & tags, std::vector<Real> & positions,
                    std::vector<Real> & forces);
  void setNodalExternalStress(const std::vector<int> & tags,
                              const std::vector<Real> & stresses);
  void setFreeSurfaces(const std::vector<Real> & planes, Real virtual_length);
  void getSegmentData(std::vector<Real> & segs);
  void computeBarnett(Real *A, Real *B, Real *C, Real *burg, 
		      Real *dispPointU, Real *dispPointX, Real pois);

  void computeClosurePoint(Real *A, Real *B, Real *burg, Real *C);
  void computeProjectedPoint(Real *A, Real *C, Real *burg, Real *P);

  void remesh();
  void padInjection(Real xrange[2], Real yrange[2], Real zrange[2]);
  void padIntersection(Real xrange[2], Real yrange[2], Real zrange[2], Real padth);
  void localPadRemesh(Real padth);

  //! intialisation stage
  void init();

  //! parse the keywords
  void declareParams();

  //! add segments to the dd model
  virtual void addSegments(std::vector<RefPointData> & pos,
			   std::vector<RefGenericElem> & conn,
			   std::vector<Real> & burgers,
			   std::vector<Real> & glide_normals);

  UInt getNBNodes();
  bool is_it_bound();
  Real getXmin(UInt dim);
  Real getXmax(UInt dim);
  Real getShearModulus();

  void freenodearm(UInt index);
  void freenode(UInt index);

  //! Add hybrid segments to the DD model
  virtual void addHybSegments( std::vector<RefPointData>    &positions,     // DD nodes in an atomistic domain
                               std::vector<RefGenericElem>  &conn,          // connectivity between DD nodes in the atomistic domain
                               Real                         threshold );    // max. distance between two adjacent DD nodes possibly generating a hybrid segment
  
  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */

  //! set current step to a given value
  void setCurrentStep(UInt ts){LM_FATAL("to be implemented");} //GUILLAUME?
  //! get current step
  UInt getCurrentStep(){LM_FATAL("to be implemented");return 0;}; //CHANGE THIS
  //! set timestep to a given value
  void setTimeStep(Real ts){LM_FATAL("to be implemented")}; //CHANGE THIS
  //! GetTimeStep
  Real getTimeStep(){return this->timestep;}; //CHANGE THIS
  //! return the stress component (what is i and j ?)
  double & get_stress_component(int i, int j ){
    int indices[3][3] = {{0, 5, 4}, {5, 1, 3}, {4, 3, 2}};
    return this->paradis_ptr->param->appliedStress[indices[i][j]];
  }

  UInt getDim(){return 3;};
  Real getPoisson(){
    return this->paradis_ptr->param->pois;
  };
  Real getMaxSeg(){
    return this->paradis_ptr->param->maxSeg;
  };
  Real getMinSeg(){
    return this->paradis_ptr->param->minSeg;
  };
  Real getBurgersMagnitude(){
    return this->paradis_ptr->param->burgMag;
  };
  UInt getTotalNBNodes(){
    return this->paradis_ptr->param->nodeCount;
  };
  UInt getNBpairsInfinite(){
    return this->paradis_ptr->param->numPairs;
  }
  
  bool getPairedIndex(int index0, int *index0_infinite){
    UInt num_pairs = this->paradis_ptr->param->numPairs;
    for (int i = 0; i < (int) num_pairs; ++i) {
      Pair_t pair_ind;
      pair_ind = *this->paradis_ptr->pairKeys[i];
      if(pair_ind.index1 == index0){
	*index0_infinite = pair_ind.index2;
	return true;
      }else if (pair_ind.index2 == index0){
	*index0_infinite = pair_ind.index1;
	return true;
      }
    }    
    return false;
  };    
  /* ------------------------------------------------------------------------ */
  /* Functions for AMELCG                                                     */
  /* ------------------------------------------------------------------------ */
  double getExternalWork(){return 0;}
  void setExternalWork(double){}

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

 private:
  int memSize;
  Home_t *paradis_ptr;
  Quantity<Time> timestep;
  UInt numDLBCycles;
  std::string controlfilename;
  std::string datafilename;
  // ParaDis - Containers/Lists
  std::vector< Node_t * > nh_l_conInt;      // list of ParaDis node handles of "continuum" DD nodes next to the artificial interface
                                            // --> together with an "atomistic" DD node they form a hybrid segment
  std::vector< Node_t * > created_nodes;    // list of ParaDis node handles confined to an atomistic domain
                                            // NOTE: vector changes every iteration depending on a dislocation detection algorithm
  std::string mobilityfilename;
  bool boundary;
  UInt startCycle;
  Real applied_stress[6];
  int  load_type;
};
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_DOMAIN_PARADIS_HH__ */
