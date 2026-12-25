/**
 * @file   template_cadd.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 *
 * @date   Wed Jan 15 17:00:43 2014
 *
 * @brief  Simple CADD-like coupler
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

#ifndef __LIBMULTISCALE_TEMPLATE_CADD_HH__
#define __LIBMULTISCALE_TEMPLATE_CADD_HH__
#include <vector>
#include <map>
#include <string>
#include "lib_md.hh"
#include "lib_dd.hh"
#include "coupling_dd_md.hh"
#include "bridging.hh"
#include "lm_parsable.hh"
#include "lm_parser.hh"

#include "compute_compatibility.hh"

#include "ref_point_data.hh"
#include "container_mesh.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

inline Real square(const Real& x){return x*x;}
/* -------------------------------------------------------------------------- */


/* the use_template switch turns on or off the use of the template for
   the dislocation detection, not for the coupling
 */
template <typename RefAtom, typename IteratorAtoms, bool use_template>// = true>
class TwoDTemplate: public Parsable {

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */

public:

  typedef ContainerArray<RefAtom> ContainerAtomsSubset;
  typedef typename ContainerArray<RefAtom>::iterator IteratorAtomsSubset;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

  TwoDTemplate(){
    this->inversion = TOP_RIGHT;
    this->search_dim = 1;
    this->tol = -1;
    this->r_cut = -1;
    //    this->maxiter = 100;
    this->factor[0] = this->factor[1] = 1;
  }

  virtual ~TwoDTemplate() {
    //delete this->atoms_around_core;
    // delete[] this->coords;
    // delete[] this->connectivity;
    // delete[] this->shape;
    // delete[] this->x_l_transition;
    //delete[] this->vertices;
    // delete[] this->coords_cont;
    // delete[] this->connectivity_cont;
    // delete[] this->shape_cont;
    // delete[] this->x_l_transition_cont;
    //delete[] this->vertices_cont;
  }
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  void init(const std::string & filename);
  //void applyDisplacement(const Real pos_core[], RefAtom &at, int detect_freq);
  // void applyDisplacement(RefAtom at, double angle, double* pos_bar, 
  // 			 int position, double factor, int detect_freq);

  bool coreDispAtom(double pos_core[], double disp[]);
  Real evaluateSquareError(const Real pos_core[], IteratorAtoms & it_atoms);
  // inline void simplex_reflect(Real ** vert, UInt *order, Real *f_S,
  //                             Real **_vert, UInt *r_order,
  //                             Real *f_Sr,
  //                             IteratorAtoms & it_atoms);
  // inline void simplex_expand(Real **vert, UInt *order, Real *f_S,
  //                            Real **e_vert, UInt *e_order, Real *f_Sr,
  //                            IteratorAtoms & it_atoms);
  // inline void simplex_contract(Real **vert, UInt *order, Real *f_S,
  //                              Real **c_vert, UInt *c_order,
  //                              Real *f_Sc,
  //                              IteratorAtoms & it_atoms);
  // inline void simplex_copy(Real **orig_vert, UInt *orig_order,
  //                          Real *orig_val,
  //                          Real **dest_vert, UInt *dest_order,
  //                          Real *dest_val);

  Real get_r_cut(){return this->r_cut;}
  Real get_burgers(){return this->burgers;}
  Real get_theta(){return this->theta;}
  //  int  get_nb_replica(){return this->nb_replica;}
  //  int  get_dir_replica(){return this->dir_replica;}

  //std::string get_filename(){return this->templatefilename;}
  inline UInt get_search_dim(){return this->search_dim;}
  // void set_vertex(const Real vert[2], UInt num_vert){
  //   this->vertices[num_vert][0] = vert[0];
  //   this->vertices[num_vert][1] = vert[1];
  // }
  // inline Real* get_vertex(UInt num_vert){return this->vertices[num_vert];}

  // inline Real ** get_vertices(){return this->vertices;}
  //  inline UInt get_maxiter(){return this->maxiter;}
  inline Real get_tol(){return this->tol;}
  void declareParams();

  Real domainSize[3];
private:

  inline UInt findElement(const Real pos_core[]);

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

  ContainerAtomsSubset* atoms_around_core;
  Real center_atoms_around_core[2];
  Real r_cut;
  UInt num_nodes, num_elems;
  Real **coords;
  Real *coords_cont;
  UInt **connectivity;
  UInt *connectivity_cont;
  Real **shape;
  Real *shape_cont;
  Real **x_l_transition; //conversion between xy coordinates and element coordinates l1, l2, l3
  Real *x_l_transition_cont;
  //! false for sliver elements (three nearly collinear atoms on the template edge):
  //! their x_l_transition is ~1e11 and would give ~1e13 A displacements
  std::vector<bool> elem_ok;
  Real poisson, burgers, theta;
  dislo_orientation inversion;
  Real factor[2];//depends entirely on inversion
  //some temp data
  // Real atom_coords[3];
  //! Optimization parameters and temps
  UInt search_dim;
  
  Real tol;
  //Real **vertices, *vertices_cont;



  // UInt maxiter;
  //int    dir_replica;
  //int    nb_replica;
  //Real rcut;
};

/* -------------------------------------------------------------------------- */

/* -------------------------------------------------------------------------- */
inline Real dot2(Real a[], Real b[]){return a[0]*b[0]+a[1]*b[1];}
/* -------------------------------------------------------------------------- */

inline bool is_in_triangle(Real a[], Real b[], Real c[], Real p[])
{
  Real v0[2], v1[2], v2[2], u, v;

  for (UInt i = 0; i < 2; ++i) { 
    // Compute vectors
    v0[i] = c[i] - a[i];
    v1[i] = b[i] - a[i];
    v2[i] = p[i] - a[i];
  }
    // Compute dot products
  Real dot00 = dot2(v0, v0);
  Real dot01 = dot2(v0, v1);
  Real dot02 = dot2(v0, v2);
  Real dot11 = dot2(v1, v1);
  Real dot12 = dot2(v1, v2);

  // Compute barycentric coordinates
  Real invDenom = 1.0 / (dot00 * dot11 - dot01 * dot01);
  u = (dot11*dot02 - dot01*dot12)*invDenom;
  v = (dot00*dot12 - dot01*dot02)*invDenom;

  // Check if point is in triangle
  
  return (u >= -1e-8) && (v >= -1e-8) && (u + v < 1.0+1e-8);
}
/* -------------------------------------------------------------------------- */

//returns the number of the element an atom is in or -1 if it's outside the template
template <typename RefAtom, typename IteratorAtoms,bool use_template>
inline UInt TwoDTemplate<RefAtom, IteratorAtoms, use_template>::findElement(const Real pos_core[])
{
  Real at_coords[2];
  at_coords[0] = pos_core[0];
  at_coords[1] = pos_core[1];
  for (UInt i = 0; i < this->num_elems; ++i) {
    if (!this->elem_ok.empty() && !this->elem_ok[i]) continue;
    if (is_in_triangle(this->coords[this->connectivity[i][0]],
                       this->coords[this->connectivity[i][1]],
                       this->coords[this->connectivity[i][2]],
                       at_coords)){
      return i;
    }
  }

  return UINT_MAX;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
class CADD_template : public CouplingDDMD<DomainDD,DomainMD,Dim>
{

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */

public:

  typedef CouplingDDMD<DomainDD,DomainMD,Dim> Parent;

  typedef typename DomainDD::RefNode RefDDNode;
  typedef typename DomainDD::ContainerNodes ContainerDDNodes;
  typedef typename DomainDD::IteratorNodes IteratorDDNodes;

  //typedef typename DomainDD::RefSource RefDDSource;
  //typedef typename DomainDD::ContainerSources ContainerDDSources;
  //typedef typename DomainDD::IteratorSources IteratorDDSources;

  typedef typename DomainMD::IteratorAtoms IteratorAtoms;
  typedef typename DomainMD::RefAtom RefAtom;

  //typedef ContainerArray<RefDDNode> ContainerDDNodesSubset;
  //typedef ContainerArray<RefDDSource> ContainerDDSourcesSubset;

  // typedef ContainerArray<RefDDNode> ContainerNodesSubset;
  typedef ContainerArray<RefAtom> ContainerAtomsSubset;

  //  typedef IteratorArray<RefDDNode> IteratorNodesSubset;
  //typedef typename ContainerArray<RefDDNode>::iterator IteratorDDNodesSubset;
  //typedef typename ContainerArray<RefDDSource>::iterator IteratorDDSourcesSubset;
  typedef typename ContainerArray<RefAtom>::iterator IteratorAtomsSubset;

  // typedef typename DomainDD::ContainerNodes ContainerNodes; 
  // typedef typename DomainDD::ContainerElems ContainerElems; 

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

  CADD_template<DomainDD,DomainMD,Dim>(const std::string & name,
				       DomainInterface & domA,
				       DomainInterface & domC):
  CouplingDDMD<DomainDD,DomainMD,Dim>(name,domA,domC) {
    this->detect_freq = 50;
    this->num_close_loop_in_infinity = 0;
    this->close_in_infinity = false;
    this->multiple_loops = false;
    this->detect_dxa = false;
    this->detect_partial = false;
    this->detect_simple_bool = false;
   };

  virtual ~CADD_template(){
    clearAll();
  }

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  void setGeometries(int pad_id, int atom_id, int geom_id, int boundary_id){
    this->pad_geom = pad_id;
    this->md_geom = atom_id;
    this->detect_geom = geom_id;
  }

  virtual void clearAll(){
    // this->md_cores.empty();
    this->pad_atoms.empty();
    this->core_templates.empty();
    this->out_computes.empty();
  }

  inline double compute_dd_theta(Real x3[], Real x4[]){
    double norm1,bx1,bz1,bx2,bz2,norm2,inner,angle_with_ONEZERO,angdist;
    bx1 = 0.0;
    bz1 = 0.0;
    bx2 = 1.0;
    bz2 = 0.0;            
    norm1 = 1.0;
    norm2 = sqrt(pow((x4[0]-x3[0]),2) + pow((x4[1]-x3[1]),2));
    inner = (bx2-bx1)*(x4[0]-x3[0])+(bz2-bz1)*(x4[1]-x3[1]);
    angle_with_ONEZERO = acos(inner/norm1/norm2)*180.0/M_PI;
    angdist = fabs(90.0 - abs(angle_with_ONEZERO));
    return (180.0 - angdist);
  }

  inline bool intersectTwoD(Real p1[], Real p2[], Real p3[], Real p4[],
			    Real *pts1, Real *pts2, UInt slip_case) {    
    if(intersect(p1,p2,p3,p4,slip_case)){
      UInt id0 = 0;
      UInt id1 = 1;
      if(slip_case == 0){
	id0 = 1;	
	id1 = 2;	
      } else if(slip_case == 1){
	id0 = 0;	
        id1 = 2;
      } else if(slip_case == 2){
        id0 = 0;	
	id1 = 1;
      }
      
      double det = (p1[id0]-p2[id0])*(p3[id1]-p4[id1]) - (p1[id1]-p2[id1])*(p3[id0]-p4[id0]);
      double nominator1 = (p1[id0]*p2[id1]-p1[id1]*p2[id0])*(p3[id0]-p4[id0]) - (p1[id0]-p2[id0])*(p3[id0]*p4[id1]-p3[id1]*p4[id0]);
      double nominator2 = (p1[id0]*p2[id1]-p1[id1]*p2[id0])*(p3[id1]-p4[id1]) - (p1[id1]-p2[id1])*(p3[id0]*p4[id1]-p3[id1]*p4[id0]);
      double px = nominator1/det;
      double py = nominator2/det;

      double ratioid0;
      if(fabs(p2[id0]-p1[id0])<1e-5)
	ratioid0 = 0.0;
      else
	ratioid0 = roundf((px-p1[id0])*10.0)/10.0 / (p2[id0]-p1[id0]);

      double ratioid1;
      if(fabs(p2[id1]-p1[id1])<1e-5)
	ratioid1 = 0.0;
      else
	ratioid1 = roundf((py-p1[id1])*10.0)/10.0 / (p2[id1]-p1[id1]);
      
      if( (ratioid0<=1.0) && (0.0<=ratioid0) && (ratioid1 <= 1.0) && (0.0<=ratioid1) ){
	*pts1 = px;
	*pts1 = py;
	return true;
      } else {
	*pts1 = -1.0;
	*pts2 = -1.0;
	return false;
      }
    }
    *pts1 = -1.0;
    *pts2 = -1.0;
    return false;
  }

  inline bool intersectThreeD(Real p1[], Real p2[], Real p3[], Real p4[], Real *ptsx, Real *ptsy, Real *ptsz, UInt slip_case)
  {
    // different slip plane
    if( (fabs(p1[1]-p3[1])>1.0) ||
	(fabs(p2[1]-p3[1])>1.0) ||
	(fabs(p1[1]-p4[1])>1.0) ||
	(fabs(p2[1]-p4[1])>1.0) ){
      return false;
    } else {
      if(intersectTwoD(p1,p2,p3,p4,ptsx,ptsz,slip_case)){
	*ptsy = p1[1];
	return true;
      } else{
	return false;
      }
    }
  }


  inline bool intersectTwoD_infinite(Real p1[], Real p2[], Real p3[], Real p4[], Real *ptsx, Real *ptsz)
  {
    Real x1 = p1[0];    Real y1 = p1[2];    Real x2 = p2[0];    Real y2 = p2[2];
    Real x3 = p3[0];    Real y3 = p3[2];    Real x4 = p4[0];    Real y4 = p4[2];
    Real denom = (x1-x2)*(y3-y4) - (y1-y2)*(x3-x4);
    if(fabs(denom)<=1e-3){
      *ptsx = -1.0;
      *ptsz = -1.0;
      return false;
    } else {
      *ptsx = ( (x1*y2-y1*x2)*(x3-x4) - (x1-x2)*(x3*y4-y3*x4) )/denom;
      *ptsz = ( (x1*y2-y1*x2)*(y3-y4) - (y1-y2)*(x3*y4-y3*x4) )/denom;
      return true;
    }
  }

  inline bool intersect(Real x1[], Real x2[],Real x3[], Real x4[], UInt slip_case){
    if(slip_case == 0)
      return ccw(x1[1],x1[2],x3[1],x3[2],x4[1],x4[2])!=ccw(x2[1],x2[2],x3[1],x3[2],x4[1],x4[2]) && 
	ccw(x1[1],x1[2],x2[1],x2[2],x3[1],x3[2])!=ccw(x1[1],x1[2],x2[1],x2[2],x4[1],x4[2]);
    else if(slip_case == 1)
      return ccw(x1[0],x1[2],x3[0],x3[2],x4[0],x4[2])!=ccw(x2[0],x2[2],x3[0],x3[2],x4[0],x4[2]) && 
	ccw(x1[0],x1[2],x2[0],x2[2],x3[0],x3[2])!=ccw(x1[0],x1[2],x2[0],x2[2],x4[0],x4[2]);
    else if(slip_case == 2)
      return ccw(x1[0],x1[1],x3[0],x3[1],x4[0],x4[1])!=ccw(x2[0],x2[1],x3[0],x3[1],x4[0],x4[1]) && 
	ccw(x1[0],x1[1],x2[0],x2[1],x3[0],x3[1])!=ccw(x1[0],x1[1],x2[0],x2[1],x4[0],x4[1]);
    return false;
  }

  
  inline double ccw(double Ax, double Ay, double Bx, double By, double Cx, double Cy){
    return (Cy-Ay)*(Bx-Ax) > (By-Ay)*(Cx-Ax);
  }

  inline Real determinant(Real a, Real b, Real c, Real d, Real e, Real f, Real g, Real h, Real i){
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g);
  }


  inline Real radian2degree(Real rad){
    // switch radian to degree having a range (0,360)
    Real ang = rad*180.0/M_PI;
    if(ang<=0.0)
      return 360.0+ang;
    else
      return ang;
  }

  inline Real angle_on_plane(Real pos[], UInt axis){
    if(axis == 0){
      return atan(pos[1]/pos[2]);
    }else if(axis == 1){
      return atan(pos[2]/pos[0]);
    }else if(axis == 2){
      return atan(pos[0]/pos[1]);
    }else{
      LM_FATAL("wrong axis");  
    }
  }

  inline void RotationMatrixTemplateToRealLattices(Real theta, Real theta0, std::vector<Real> & resultR){
    // |R[0] R[1] R[2]| 
    // |R[3] R[4] R[5]|
    // |R[6] R[7] R[8]|
    resultR[0] = cos((theta-theta0)*M_PI/180.0);
    resultR[2] =-sin((theta-theta0)*M_PI/180.0);
    resultR[6] = sin((theta-theta0)*M_PI/180.0);
    resultR[8] = cos((theta-theta0)*M_PI/180.0);
    resultR[1] = this->normal_quant[0]; 
    resultR[4] = this->normal_quant[1]; 
    resultR[7] = this->normal_quant[2]; 
    resultR[3] = 0.0; 
    resultR[5] = 0.0;
      
  }

  inline void MatrixMultiplication(std::vector<Real> & mt, Real vec[], Real result[]){
    result[0] = mt[0]*vec[0] + mt[1]*vec[1] + mt[2]*vec[2];
    result[1] = mt[3]*vec[0] + mt[4]*vec[1] + mt[5]*vec[2];
    result[2] = mt[6]*vec[0] + mt[7]*vec[1] + mt[8]*vec[2];
  }

  inline void CrossProduct(Real vec1[], Real vec2[], Real result[]){
    result[0] = vec1[1]*vec2[2] - vec1[2]*vec2[1];
    result[1] = vec1[2]*vec2[0] - vec1[0]*vec2[2];
    result[2] = vec1[0]*vec2[1] - vec1[1]*vec2[0];
  }

  inline double distance_between_line_and_point(double x0,double z0,double pts1[],double pts2[]){
    double x2 = pts2[0];
    double x1 = pts1[0];
    double z2 = pts2[2];
    double z1 = pts1[2];
    double dist = fabs((x1-x2)*(z1-z0)-(x1-x0)*(z2-z1))/sqrt((x2-x1)*(x2-x1) + (z2-z1)*(z2-z1));
    return dist;
  }

  inline void intersect_of_point_on_line_3d(Real p0[], Real p1[], Real p2[], Real result[]){
    Real nom  = (p1[0]-p0[0])*(p2[0]-p1[0]) + (p1[1]-p0[1])*(p2[1]-p1[1]) + (p1[2]-p0[2])*(p2[2]-p1[2]);
    Real denom= (p2[0]-p1[0])*(p2[0]-p1[0]) + (p2[1]-p1[1])*(p2[1]-p1[1]) + (p2[2]-p1[2])*(p2[2]-p1[2]);
    Real t = -1.0*nom/(denom+1e-8);
    result[0] = p1[0] + (p2[0]-p1[0])*t;
    result[1] = p1[1] + (p2[1]-p1[1])*t;
    result[2] = p1[2] + (p2[2]-p1[2])*t;
  }

  inline double distance_between_line_and_point3D(Real pos0[],
						  Real pts1[],
						  Real pts2[]){
    Real x0 = pos0[0];
    Real y0 = pos0[1];
    Real z0 = pos0[2];
    
    Real u1 = x0-pts1[0];
    Real u2 = y0-pts1[1];
    Real u3 = z0-pts1[2];
    Real v1 = x0-pts2[0];
    Real v2 = y0-pts2[1];
    Real v3 = z0-pts2[2];
    
    Real cross[3] = {u2*v3-u3*v2, u3*v1-u1*v3, u1*v2-u2*v1};
    Real norm_cross = sqrt(cross[0]*cross[0] +
			   cross[1]*cross[1] +
			   cross[2]*cross[2]);

    Real r1 = pts2[0]-pts1[0];
    Real r2 = pts2[1]-pts1[1];
    Real r3 = pts2[2]-pts1[2];
    
    Real denom = sqrt(r1*r1 + r2*r2 + r3*r3);
    Real dist = norm_cross / denom;
    return dist;
  }

  inline double AreaTriangle(double p1[], double p2[], double p3[], UInt slip_case){
    double nom = 0.0;
    
    if(slip_case == 0)
      nom = p1[1]*(p2[2]-p3[2]) + p2[1]*(p3[2]-p1[2]) + p3[1]*(p1[2]-p2[2]);
    else if(slip_case == 1)
      nom = p1[0]*(p2[2]-p3[2]) + p2[0]*(p3[2]-p1[2]) + p3[0]*(p1[2]-p2[2]);
    else if(slip_case == 2)
      nom = p1[0]*(p2[1]-p3[1]) + p2[0]*(p3[1]-p1[1]) + p3[0]*(p1[1]-p2[1]);
    
    double area = fabs(nom/2.0) + 1e-8;
    return area;
  }

  inline bool is_it_closed(Real cp[], Real cp0[], Real ci, Real ci0){
    Real dist = sqrt((cp[0]-cp0[0])*(cp[0]-cp0[0]) + 
		     (cp[1]-cp0[1])*(cp[1]-cp0[1]) + 
		     (cp[2]-cp0[2])*(cp[2]-cp0[2]));
    if((dist < 1e-8) && (fabs(ci0-ci)<1e-5)){
      return true;
    } else {
      return false;
    }
  }

  inline UInt next_index(UInt next_idx, UInt num_dd_pts0, std::vector<UInt> indices){
    for (UInt i=0; i<num_dd_pts0; ++i){
      if( !(std::find(indices.begin(), indices.end(), i)!=indices.end()) ){
	return i;
      }
    }
    return next_idx;
  }

  inline UInt find_one_direction(Real nb1[], Real nb2[], 
				 Real b1mag, Real b2mag, 
				 UInt idx1, UInt idx2,
				 UInt *next_i){
    if(b1mag > 0.0){
      *next_i = idx1;
      return 0;
    }else{
      *next_i = idx2;
      return 1;
    }
  }

  inline double DistanceBetweenTwoNodes(Real x1, Real y1, Real z1, Real x2, Real y2, Real z2){
    double dist = sqrt((x1-x2)*(x1-x2) + (y1-y2)*(y1-y2) + (z1-z2)*(z1-z2));
    return dist;
  }

  void coupling(CouplingStage stage);
  void declareParams();
  void init();

  // Home_t get_paradis(){return this->domA;}

protected:
  void applyGlideConstraint(RefDDNode nd, Real disp[3]);
  UInt slipCase(Real nx, Real ny, Real nz, const char * where);
  //! 2-fold crystal rotation mapping a glide plane other than x/y onto the y plane (false: none needed)
  bool planeToY(const Real n[3], Real R[9]);
  static void rotate3(const Real R[9], const Real v[3], Real out[3]);
  void snapAcrossLine(RefDDNode & nd, const Real x[3], const std::vector<double> & MX,
                      const std::vector<double> & MY, const std::vector<double> & MZ, Real disp[3]);
  void displacementPadNode(Real p[3], Real m1[3], Real m2[3], Real disp[3]);
  void remeshPadNodes(int injectPad);  
  //! main coupling methods
  void applyDetection();// first coupling step
  void applyTemplateToPad();// second coupling step
  //! lower level auxiliary coupling methods
  void detect_core();
  //  void detect_core_gui();
  void detect_cores_by_compute(UInt *num_dislo, 
			       std::vector<std::vector<double> > * dislocations);
  void applyTemplateToPoint(RefAtom & at, const Real  pos_core[3]);
  void close_dislocation_loop(UInt num_dd_pts, Real **dd_points, UInt data_length, UInt num_dd_pts_global, Real *dd_points_global, UInt global_data_length);
  bool coarse_dislocation_loop(UInt *num_dd_pts, Real **dd_points, UInt num_dd_pts0, Real **dd_points0);
  void find_indices_for_neighbors(UInt num_dd_pts, Real **dd_points);
  void number_of_dislocation_loops(UInt num_dd_pts, UInt *num_loops, Real **dd_points);
  //  void set_loop_number(Real node[], UInt num_dd_pts, Real **dd_points, UInt num_loops, UInt *i_index);
  UInt startNewDDPoint(UInt num_dd_pts, std::vector<UInt> indices);
  UInt findIndex_nbrnode(Real node[],UInt num_dd_pts,Real **dd_points);

  // void position_of_atom(Real pos0[], int *position, double *template_disp, double *barnett_disp, UInt num_dd_pts, Real **dd_points, Real maxSeg, double *f);

  void center_of_circumcircle(Real pts1[], Real pts2[], Real pts3[], Real *cx, Real *cy, Real *cz);

  void coordinate_for_2d_template(Real distance, Real distance_from_dd_core[], Real global_coord[], Real template_coords[]);
  void compute_angle_ratio(Real angle, UInt *two_indices, Real *two_angles);

  void computeNextPositionBasedOnCompute(std::vector<double> computed_x, std::vector<double> computed_z, Real x, Real z, double mindist, double maxdist, double *next_position);

  void newNodesRegistration(std::vector<double> NextDDXs, std::vector<double> NextDDYs, std::vector<double> NextDDZs);

  void moveDDconstNode2MDcore(std::vector<double> & computed_x, std::vector<double> & computed_y, std::vector<double> & computed_z, RefDDNode node);
  void letAsFreeCombinedNode(RefDDNode node, 
			     IteratorDDNodes nodes);
  void findPointInDDLine(std::vector<double> ddx,std::vector<double> ddy,std::vector<double> ddz,
			 double pts0[],double pts1[],double pts2[],double pts3[],
			 std::vector<double> & NextDDXs,std::vector<double> & NextDDYs,std::vector<double> & NextDDZs);

  int evaluate_edge(double x, double y, double z, 
		    double pts1[], double pts2[], double pts3[], double pts4[], double cent[]);

  bool in_side_ellipse(double pos[], double rmax, double rmin, double *factor);
  bool is_it_infinite_connection(UInt index0, UInt *index2);

  void applyDisplacement(RefAtom at, double total_disp[]);

  void SetPadAtoms();
  void SetP0Atoms();
  
  void barnett_disp_atom_all_segments(Real pos0[], Real barnett_disp[], Real **dd_points, UInt num_dd_pts, Real burgMag, Real pois, UInt loop_number);
  void compute_closure_point(Real **dd_points, UInt num_dd_pts, UInt loop_number, Real A[], Real B[], Real b[], Real C[]);
  void compute_pad_dd(UInt *Npad_dd, UInt *Npad_dd_column, IteratorDDNodes nodes, Real md_xrange[],Real md_yrange[],Real md_zrange[]);
  void constructElems(std::vector<Real> nextDDXs, 
		      std::vector<Real> nextDDYs, 
		      std::vector<Real> nextDDZs,
		      std::vector<RefGenericElem> & els,
		      std::vector<double> & normal_ptr, 
		      std::vector<double> & burgers_ptr);

  bool PointInSquare(Real pts1[], Real pts2[], Real pts3[], Real pts4[], Real pts[], UInt slip_case);
  bool is_it_pad_atom(Real pos0[], Real pos[], Geometry *pad);
  bool ComputeTemplateDisplacements(Real *template_disp, Real current_node[], Real next_node[], Real burgers[], Real normal[], Real pos0[]);
  void ComputeAnalyticDisplacements(Real *barnett_disp,Real B[], Real A[], Real burg[], Real pos0[]);
  
  void ComputeBoundaryPointsInCoreRegion(Real pts1[], Real pts2[],Real currnet_node[], Real center[]);
  UInt FindNeighborIndex(UInt next_i, Real **dd_points, UInt num_dd_pts);
  UInt CollectingLocalDDpoints(double *dd_points0_local, int num_dd_pts_local, int local_data_length);
  Real * CollectingDDpoints();


  inline void shear_strain(RefAtom at, Real disp[]);
  inline void tilt_strain(RefAtom at, Real disp[]);
  inline void ComputeOffsetParallelCurve(UInt num_dd_pts, Real **dd_points);
  inline void computeOffset(Real *current_node, Real slope, Real *pts1, Real *pts2, UInt slip_case);
  inline void FindOffsetPoints(Real node_idx, Real *parallel_curve, UInt num_dd_pts, Real *pts1, Real *pts2);
  inline bool near_md_boundary(Real *A, Real *B, Real multiple);
  inline void findCorrectOffsets(Real ang, Real *pts1, Real *pts2, UInt slip_case);
  inline void CorrectIntersetingPoints(UInt num_pts, Real **dd_points);//, Real *parallel_curve);  
  // inline void ComputeOffsetParallelCurve(UInt num_dd_pts, Real **dd_points, Real *parallel_curve);
  // inline void computeOffset(Real *current_node, Real slope, Real *pts1, Real *pts2);
  // inline void FindOffsetPoints(Real node_idx, Real *parallel_curve, UInt num_dd_pts, Real *normal);
  inline void RelativePositionToPlane(Real *node, Real *normal, Real *pos, Real *position);
  // inline void findCorrectOffsets(Real ang, Real *pts1, Real *pts2);
  // inline void CorrectIntersetingPoints(UInt num_pts, Real **dd_points, Real *parallel_curve);  
  inline void find_another_point_on_same_plane(Real *dd_node1,Real *burg,Real *normal1,Real *normal2,UInt num_dd_pts, Real **dd_points, Real *dX1, Real *dX2);

  // inline Real BeDisplacement(Real b_edge, Real nu, Real X[]);
  // inline Real NDisplacement(Real b_edge, Real nu, Real X[]);
  // inline Real LDisplacement(Real b_screw, Real nu, Real X[]);
  // inline void volterra_strain(double pos[], double disp[], double pos0[]);
  inline Real eval_q_coef(Real * X);
  inline Real eval_t_coef(Real * X);
  inline Real evalArctan(Real X, Real Y);
  inline Real computeBeDisplacementAniso(Real b_edge, Real * X);
  inline Real computeNDisplacementAniso(Real b_edge,  Real * X);
  inline Real computeLDisplacementAniso(Real b_screw, Real * X);

  inline Real computeBeDisplacement(Real b_edge, Real * X);
  inline Real computeNDisplacement(Real b_edge,  Real * X);
  inline Real computeLDisplacement(Real b_screw, Real * X);


  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

  //! detected core positions
  std::vector<std::vector<double> > md_cores;
  int num_cores;
  int detect_freq;
  double cluster_radius;

  //! The pad zone and DD nodes in atomistic domain
  ContainerAtomsSubset pad_atoms;


  //! geometry ids for the pad zone and atomistic domain
  GeomID pad_geom;

  // GeomID top_moving_geom;
  // GeomID bot_moving_geom;
  // GeomID slip_moving_geom;

  //FilterID pad_filter;
  int normal_quant[3];
  Real center[3];
  Real angle_between_b_and_x;
  int close_direction[3];

  int  num_close_loop_in_infinity;
  bool close_in_infinity;
  bool multiple_loops;
  bool current_position_pad;

  bool coarsen_dd;
  bool use_specific_template;
  Real specific_template_angle;

  Real min_area;

  // slaved-node snapping (applyDetection). snap_strip_halfwidth > 0: move a slaved node
  // across its line to the middle of the flagged atoms in a strip perpendicular to it,
  // instead of onto the nearest flagged atom (default 2; 0 = old rule). See SNAP_STRIP_WIDTH.
  Real snap_strip_halfwidth;
  Real snap_strip_reach;
  Real snap_strip_gap;
  Real detect_boundary_margin;
  Real detect_line_reach;   // DETECT_LINE_REACH (10-column detection rows)
  Real detect_line_extend;
  //! largest dislocation displacement applied to a pad atom (A); larger or non-finite: atom kept in place
  Real max_pad_disp;
  UInt bad_pad_disp_count = 0;
  //! line mode: release slaved nodes without a centreline in reach (DETECT_LINE_RELEASE)
  UInt detect_line_release;
  UInt detect_line_cross_slip;
  Real detect_cross_slip_tol;
  UInt detect_line_ordered;          // DETECT_LINE_ORDERED
  UInt detect_line_reslave_delay;    // DETECT_LINE_RESLAVE_DELAY (detection cycles)
  UInt detect_line_leftover_snap; // DETECT_LINE_LEFTOVER_SNAP
  UInt detect_line_any_b;            // DETECT_LINE_ANY_B
  std::map<int, UInt> ordered_leftover_step;  // DD node index -> step it was released as left over
  //! pad simple shear u_z = sigma_xz/mu x (SHEAR_STRESS_XZ)
  Real shear_stress_xz;

  int  detect_simple_direction[3];
  bool detect_simple_bool;
  UInt simple_direction;

  GeomID md_geom;
  GeomID dd_geom;
  double md_xrange0[2],md_yrange0[2],md_zrange0[2]; //xlo,xhi; ylo,yhi; zlo,zhi
  double md_xrange[2],md_yrange[2],md_zrange[2]; //xlo,xhi; ylo,yhi; zlo,zhi
  double dd_xrange[2],dd_yrange[2],dd_zrange[2]; //xlo,xhi; ylo,yhi; zlo,zhi

  // double top_moving_xrange[2], top_moving_yrange[2], top_moving_zrange[2];
  // double bot_moving_xrange[2], bot_moving_yrange[2], bot_moving_zrange[2];
  // double slip_moving_xrange[2],slip_moving_yrange[2],slip_moving_zrange[2];

  double md_box_lengths[3];
  double md_top_z, md_bot_z;

  GeomID detect_geom;
  bool detect_dxa;
  bool detect_partial;
  bool dd_points_out;
  bool dd_boundary;
  UInt num_templates;

  std::vector<std::string> templatefilename_list;

  std::string directory_dd_points;

  //! template related data
  std::vector<TwoDTemplate<RefAtom, IteratorAtomsSubset, false> *> core_templates;
  TwoDTemplate<RefAtom, IteratorAtomsSubset, false> core_template;

  //! list of computes as added input
  std::vector<FilterID> compute_list;
  // std::vector<FilterID> truedisp;
  // std::vector<FilterID> barnett_compute;
  //! computed values filtered out
  std::vector<ComputeCompatibility<> *> out_computes;
  Real epsilon[2];

  Real rmax; //major radius of the region where core template applied
  Real rmin; //minor radius of the region where core template applied
  Real factor;
  Real mu0;
  Real shear_stresses[4]; // # sigma_xy, sigma_yx, sigma_zy, sigma_yz
  Real tilt_stresses[3];  // # xy, xz, yz

  // UInt nb_slips;
  // Real len_inter_slips;

  // UInt node_index_list[8];
  // UInt num_pairs_in_infinity;

  DomainID domdd;
  // int volterra_replica;
  // Real volterra_angle;

  Real distance_ddline_from_pad;
  Real pad_thickness;
  // Real release_Xhi;
  // Real release_Xlo;
  // Real release_Zhi;
  // Real release_Zlo;

  Real pois0;
  Real maxSeg0;
  Real minSeg0;
  Real burgMag0;

  // Real maxDDY0;
  // Real minDDY0;
  bool aniso;
  bool volterra;
  Real elastic_coefs[13]; 
  Real lambda;
  Real phi;
  Real c11bar;

};

/* -------------------------------------------------------------------------- */


template <>
inline UInt Parser::parse(dislo_orientation & orientation, std::stringstream & line){
  int val;
  UInt nb = parseInteger(val,line);
  orientation = static_cast<dislo_orientation>(val);
  return nb;
}


__END_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */


#endif /* __LIBMULTISCALE_TEMPLATE_CADD_HH__ */
