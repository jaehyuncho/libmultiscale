/**
 * @file   template_cadd.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 *
 * @date   Thu Sep 18 14:51:07 2014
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

#define TIMER
#include "lm_common.hh"
#include "template_cadd.hh"
#include "lib_bridging.hh"
#include <fstream>
#include <cmath>
#include <assert.h>
#include <unistd.h>
#include <algorithm>
#include <vector>
#include <utility> 
#include <iomanip>
#include <sstream>

#include "mpi.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "geometry_manager.hh"
#include "reference_manager_interface.hh"
#include "filter_manager.hh"
#include "compute_extract.hh"
#include "container_mesh.hh"

#include "domain_dd_interface.hh"
#include "ref_point_data.hh"
#include "communicator.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

typedef std::pair<double, double> point;
const unsigned int dim = 2;

template<typename base>
void alloc(base**& table, base*& container, unsigned int nrows, unsigned int stride)
{
  table = new base*[nrows];
  container = new base[stride*nrows];
  for (unsigned int i = 0; i < nrows; ++i) {
    table[i] = container+i*stride;
  }
 
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::init(){
  IteratorDDNodes nodes = this->domA.getContainerNodes().getIterator();
  Geometry* md  = GeometryManager::getManager().getGeometry(this->md_geom);

  if (!dynamic_cast<Cube*>(md)) LM_FATAL("md geometry must be a cube");
  Cube & md_cube = dynamic_cast<Cube&>(*md);
  this->md_xrange0[0] = md_cube.getXmin()[0]; 
  this->md_xrange0[1] = md_cube.getXmax()[0];
  this->md_yrange0[0] = md_cube.getXmin()[1]; 
  this->md_yrange0[1] = md_cube.getXmax()[1];
  this->md_zrange0[0] = md_cube.getXmin()[2]; 
  this->md_zrange0[1] = md_cube.getXmax()[2];
  // Check with md box length defined in LAMMPS?

  Geometry* dd  = GeometryManager::getManager().getGeometry(dd_geom);
  if (!dynamic_cast<Cube*>(dd)) LM_FATAL("dd geometry must be a cube");
  Cube & dd_cube = dynamic_cast<Cube&>(*dd);
  this->dd_xrange[0] = dd_cube.getXmin()[0]; 
  this->dd_xrange[1] = dd_cube.getXmax()[0];
  this->dd_yrange[0] = dd_cube.getXmin()[1]; 
  this->dd_yrange[1] = dd_cube.getXmax()[1];
  this->dd_zrange[0] = dd_cube.getXmin()[2]; 
  this->dd_zrange[1] = dd_cube.getXmax()[2];

  this->md_xrange[0] = this->md_xrange0[0]+(this->pad_thickness+this->distance_ddline_from_pad);
  this->md_xrange[1] = this->md_xrange0[1]-(this->pad_thickness+this->distance_ddline_from_pad);
  this->md_yrange[0] = this->md_yrange0[0]+(this->pad_thickness+this->distance_ddline_from_pad);
  this->md_yrange[1] = this->md_yrange0[1]-(this->pad_thickness+this->distance_ddline_from_pad); 
  this->md_zrange[0] = this->md_zrange0[0]+(this->pad_thickness+this->distance_ddline_from_pad);
  this->md_zrange[1] = this->md_zrange0[1]-(this->pad_thickness+this->distance_ddline_from_pad); 

  if((this->close_direction[0]!=0)||
     (this->close_direction[1]!=0)||
     (this->close_direction[2]!=0)){
    this->close_in_infinity = true;
  }

  if((this->detect_simple_direction[0]!=0)||
     (this->detect_simple_direction[1]!=0)||
     (this->detect_simple_direction[2]!=0)){
    this->detect_simple_bool = true;

    if(this->detect_simple_direction[0]!=0)
      simple_direction = 0;
    else if(this->detect_simple_direction[1]!=0)
      simple_direction = 1;
    else if(this->detect_simple_direction[2]!=0)
      simple_direction = 2;

  }else {
    this->detect_simple_bool = false;
    simple_direction = 3;
  }

  if (this->is_in_atomic){
    for (unsigned int i = 0; i < this->num_templates; ++i) {
      TwoDTemplate<RefAtom, IteratorAtomsSubset, false> * single_template 
	= new TwoDTemplate<RefAtom, IteratorAtomsSubset, false>();
      this->core_templates.push_back(single_template);
      this->core_templates[i]->init(this->templatefilename_list[i]);
    }
  }

  Real maxSeg, burgMag; //, minSeg;
  if(this->is_in_dd){
    if( (fabs(this->dd_xrange[0] - this->domA.getXmin(0)) > 1e-4) ||
	(fabs(this->dd_xrange[1] - this->domA.getXmax(0)) > 1e-4) ||
	(fabs(this->dd_yrange[0] - this->domA.getXmin(1)) > 1e-4) ||
	(fabs(this->dd_yrange[1] - this->domA.getXmax(1)) > 1e-4) ||
	(fabs(this->dd_zrange[0] - this->domA.getXmin(2)) > 1e-4) ||
	(fabs(this->dd_zrange[1] - this->domA.getXmax(2)) > 1e-4) ) 
      DUMP("[WARNING] Check DD box lengths defined Libmultiscale configuration and ParaDis control files",DBG_MESSAGE);

    this->maxSeg0 = this->domA.getMaxSeg();
    this->minSeg0 = this->domA.getMaxSeg();
    // ParaDiS stores burgMag in metres; the coupling works in Angstrom
    // (DD node coordinates, MD positions), so convert here. Without this,
    // pad displacements are 1e-10 too small and the pad loses the loop's slip.
    this->burgMag0 = this->domA.getBurgersMagnitude()*1e+10;
    burgMag = this->burgMag0;
    maxSeg = this->maxSeg0;
    
    if(this->is_in_atomic != this->is_in_dd){
      int my_rank_in_DDprocs = 
	Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_dd);
      if(my_rank_in_DDprocs == 0){
	IteratorDDNodes nodes = this->domA.getContainerNodes().getIterator();
	UInt mdNBprocs = Communicator::getCommunicator().getNBprocsOnGroup(this->comm_group_atomic);
	for (UInt i=0; i < mdNBprocs; ++i){
	  int real_rank = Communicator::getCommunicator().realRank(i,this->comm_group_atomic);
	  int my_rank_in_MDgroup = 
	    Communicator::getCommunicator().groupRank(real_rank,this->comm_group_atomic);
	  Communicator::getCommunicator().send(&maxSeg,1,my_rank_in_MDgroup,
					       this->comm_group_atomic,"maximum length of dd");
	  Communicator::getCommunicator().send(&burgMag,1,my_rank_in_MDgroup,
					       this->comm_group_atomic,"burgers vector magnitude");
	}
      }
    }

    int slave_cnt = 0;
    IteratorDDNodes nodes = this->domA.getContainerNodes().getIterator();
    for (RefDDNode nd = nodes.getFirst(); !nodes.end(); nd = nodes.getNext()){
      if( (nd.position(0) < this->md_xrange[1]) && (this->md_xrange[0] < nd.position(0)) &&
    	  (nd.position(1) < this->md_yrange[1]) && (this->md_yrange[0] < nd.position(1)) && 	     
    	  (nd.position(2) < this->md_zrange[1]) && (this->md_zrange[0] < nd.position(2)) && (nd.getConstraint() != 7) ){
    	nd.setSlave();
    	slave_cnt++;
      }
    }
    DUMP("Total "<< slave_cnt <<" node(s) registered as pad nodes",DBG_MESSAGE);
  }


  
  // receive information from DD
  if(this->is_in_atomic != this->is_in_dd){  
    if (this->is_in_atomic){
      Communicator::getCommunicator().receive(&maxSeg,1,0,this->comm_group_dd,"maximum length of dd segments");
      Communicator::getCommunicator().receive(&burgMag,1,0,this->comm_group_dd,"burgers vector magnitude");
      this->maxSeg0 = maxSeg;
      this->burgMag0 = burgMag;    
    }
  }
  if(this->aniso) {
    LM_FATAL("Not support anisotropy!");
    // Real c11 = this->elastic_coefs[0];
    // Real c12 = this->elastic_coefs[1];
    // Real c22 = this->elastic_coefs[4];
    // Real c66 = this->elastic_coefs[12];
    // Real lambda2= sqrt(c11/c22);
    
    // this->c11bar = sqrt(c11*c12);
    // this->lambda = sqrt(lambda2);
    // this->phi = 0.5*acos( (c12*c12 + 2.0*c12*c66 - c11bar*c11bar) / (2.0*c11bar*c66) );
    // if(this->volterra)
    //   LM_FATAL("cannot be used same time volterra and aniso");
  }

}
/* -------------------------------------------------------------------------- */

template <typename RefAtom, typename IteratorAtoms,bool use_template>
void TwoDTemplate<RefAtom, IteratorAtoms, use_template>::init(const std::string & filename)
{

  std::ifstream infile;
  infile.open(filename.c_str());
  char tmp;

  enum read_state {NOT_READING, READ_MATERIAL, READ_ATOMS, READ_CONNECTIVITIES};
  unsigned int buflen = 1024;
  read_state state=NOT_READING;

  if (!infile.good()){
    char buf[256];
    char * path = buf;
    UInt size = 0;
    path = getcwd(buf,size);
    LM_FATAL("The template file \""<< filename.c_str()
             << "\" could NOT be opened, rdstate = " << std::hex
             << infile.rdstate() << std::endl
             << " badbit  = " << infile.bad()<<std::endl
             << " failbit = " << infile.fail()<<std::endl
             << " eofbit  = " << infile.eof()<<std::endl
             << " goodbit = " << infile.good()<<std::endl
             << "The current working directory is \""
             << path << "\"" << std::endl)
  }
  while (infile.good()){
    tmp = infile.peek();
    switch (tmp){
    case '#':
      break;
    default:
      if (state==NOT_READING){
        state = READ_MATERIAL;
        infile >> this->poisson >> this->burgers >> this->theta;
      }
      else if (state == READ_MATERIAL){
        state = READ_ATOMS;
        infile >> this->num_nodes;

        alloc(this->coords, this->coords_cont, this->num_nodes, 2);
        for (unsigned int i = 0; i < this->num_nodes; ++i) {
          infile.ignore(buflen, '\n');
          infile>>this->coords[i][0]>>this->coords[i][1];
        }
      }
      else if (state == READ_ATOMS){
        state = READ_CONNECTIVITIES;
        infile>>this->num_elems;
        alloc(this->connectivity, this->connectivity_cont, this->num_elems, 3);
        alloc(this->shape, this->shape_cont, this->num_elems, 9);
        alloc(this->x_l_transition, this->x_l_transition_cont, this->num_elems, 9);
        for (unsigned int i = 0; i < this->num_elems; ++i) {
          infile.ignore(buflen, '\n');
          infile>>this->connectivity[i][0]
               >>this->connectivity[i][1]
                >>this->connectivity[i][2];
          infile.ignore(buflen, '\n');
          infile>>this->shape[i][0]
                >>this->shape[i][1]
                >>this->shape[i][2]
                >>this->shape[i][3]
                >>this->shape[i][4]
                >>this->shape[i][5]
                >>this->shape[i][6]
                >>this->shape[i][7]
                >>this->shape[i][8];
          infile.ignore(buflen, '\n');
          infile>>this->x_l_transition[i][0]
                >>this->x_l_transition[i][1]
                >>this->x_l_transition[i][2]
                >>this->x_l_transition[i][3]
                >>this->x_l_transition[i][4]
                >>this->x_l_transition[i][5]
                >>this->x_l_transition[i][6]
                >>this->x_l_transition[i][7]
                >>this->x_l_transition[i][8];
        }
      }
      break;
    }
    infile.ignore(buflen, '\n');
  }
  infile.close();

  // Flag sliver elements. Shape quality q = 4 sqrt(3) area / (sum of squared edges)
  // is 1 for an equilateral triangle; the Barnett/Ercolessi/Mendelev templates have
  // 7-19 elements with q < 1e-5 (collinear atoms on the hull) and none between 1e-3 and 1e-2.
  this->elem_ok.assign(this->num_elems, true);
  UInt nbad = 0;
  for (UInt i = 0; i < this->num_elems; ++i) {
    Real *a = this->coords[this->connectivity[i][0]];
    Real *b = this->coords[this->connectivity[i][1]];
    Real *c = this->coords[this->connectivity[i][2]];
    Real area = 0.5*fabs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]));
    Real e2 = (b[0]-a[0])*(b[0]-a[0]) + (b[1]-a[1])*(b[1]-a[1])
            + (c[0]-b[0])*(c[0]-b[0]) + (c[1]-b[1])*(c[1]-b[1])
            + (a[0]-c[0])*(a[0]-c[0]) + (a[1]-c[1])*(a[1]-c[1]);
    if (!(e2 > 0.) || 4.0*sqrt(3.0)*area/e2 < 1e-3) { this->elem_ok[i] = false; ++nbad; }
  }
  DUMP("template " << filename << ": " << this->num_elems << " elements, "
       << nbad << " sliver elements ignored", DBG_INFO_STARTUP);
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::coupling(CouplingStage stage)
{

  
  //! Main coupling calls
  if (stage == COUPLING_STEP3) {
    STARTTIMER("applyDetection");
    this->applyDetection(); 
    STOPTIMER("applyDetection");

    STARTTIMER("applyTemplateToPad");
    this->applyTemplateToPad();
    STOPTIMER("applyTemplateToPad");
    return;
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::remeshPadNodes(int injectPad)
{
  // This function remesh pad nodes with two steps:
  // 1. create new nodes where intersection between a pad node and (shrink) md region
  // 2. local remesh for segments between two pad nodes with pad thickness size
  if(injectPad){
    this->domA.padInjection(this->md_xrange,this->md_yrange,this->md_zrange);
  }
  this->domA.padIntersection(this->md_xrange,this->md_yrange,this->md_zrange,this->pad_thickness);
  this->domA.localPadRemesh(this->pad_thickness);
  return;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::displacementPadNode(Real p[3], Real m1[3], Real m2[3], Real disp[3])
{
  Real m1P[3] = {p[0]-m1[0],p[1]-m1[1],p[2]-m1[2]};      // AP
  Real m1m2[3]= {m2[0]-m1[0], m2[1]-m1[1], m2[2]-m1[2]}; // AB
  Real MG = sqrt(m1m2[0]*m1m2[0] +
		 m1m2[1]*m1m2[1] +
		 m1m2[2]*m1m2[2] ); // sqrt(dot(AB,AB))
  Real m1m2unit[3] = {m1m2[0] / MG,
		      m1m2[1] / MG, 
		      m1m2[2] / MG};// AB / sqrt(dot(AB,AB))  
  Real DP = m1P[0]*m1m2unit[0] + m1P[1]*m1m2unit[1] + m1P[2]*m1m2unit[2]; // dot(AP,AB)
  Real nP[3];
  nP[0] = m1[0] + DP*m1m2unit[0];
  nP[1] = m1[1] + DP*m1m2unit[1];
  nP[2] = m1[2] + DP*m1m2unit[2];
  
  disp[0] = nP[0] - p[0];
  disp[1] = nP[1] - p[2];
  disp[2] = nP[2] - p[2];  
  return;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::snapAcrossLine(RefDDNode & nd, const Real x[3],
							   const std::vector<double> & MX,
							   const std::vector<double> & MY,
							   const std::vector<double> & MZ,
							   Real disp[3])
{
  // line direction t from the two neighbours, glide-plane normal g from arm 0,
  // in-plane direction across the line n = t x g. On any degenerate geometry keep disp
  // (the nearest-atom move computed by the caller).
  Real t[3], g[3], n[3];
  for (UInt k = 0; k < 3; ++k) {
    t[k] = nd.getNeighborNodeCoord(1,k) - nd.getNeighborNodeCoord(0,k);
    g[k] = nd.getNormal(0,k);
  }
  Real lt = sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]), lg = sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);
  if (lt < 1e-8 || lg < 1e-8) return;
  for (UInt k = 0; k < 3; ++k) { t[k] /= lt; g[k] /= lg; }
  n[0] = t[1]*g[2]-t[2]*g[1]; n[1] = t[2]*g[0]-t[0]*g[2]; n[2] = t[0]*g[1]-t[1]*g[0];
  Real ln = sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
  if (ln < 1e-8) return;
  for (UInt k = 0; k < 3; ++k) n[k] /= ln;

  const Real plane_tol = 2.0; // Angstrom: atoms of another slip plane are ignored
  std::vector<Real> b;
  for (UInt j = 0; j < MX.size(); ++j) {
    Real r[3] = {MX[j]-x[0], MY[j]-x[1], MZ[j]-x[2]};
    if (fabs(r[0]*g[0]+r[1]*g[1]+r[2]*g[2]) > plane_tol) continue;
    if (fabs(r[0]*t[0]+r[1]*t[1]+r[2]*t[2]) > this->snap_strip_halfwidth) continue;
    Real bj = r[0]*n[0]+r[1]*n[1]+r[2]*n[2];
    if (fabs(bj) > this->snap_strip_reach) continue;
    b.push_back(bj);
  }
  if (b.empty()) return;
  std::sort(b.begin(), b.end());
  // the run of atoms (no gap > snap_strip_gap) that contains the atom closest to the line
  UInt jc = 0;
  for (UInt j = 1; j < b.size(); ++j) if (fabs(b[j]) < fabs(b[jc])) jc = j;
  UInt lo = jc, hi = jc;
  while (lo > 0 && b[lo]-b[lo-1] <= this->snap_strip_gap) --lo;
  while (hi+1 < b.size() && b[hi+1]-b[hi] <= this->snap_strip_gap) ++hi;
  Real mean = 0.;
  for (UInt j = lo; j <= hi; ++j) mean += b[j];
  mean /= Real(hi-lo+1);
  for (UInt k = 0; k < 3; ++k) disp[k] = mean*n[k];
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::applyGlideConstraint(RefDDNode node, Real disp[3])
{
  int numConstraints = 0;
  Real glideConstraints[3][3];
  Real eps = 1.0e-06;
  for (UInt i=0; i < node.getNbrOfNeighs(); i++){
    Real   glidePlane[3], gpNormal;
    Real   temp, testVal, dpnnm;

    glidePlane[0] = node.getNormal(i,0);
    glidePlane[1] = node.getNormal(i,1);
    glidePlane[2] = node.getNormal(i,2);

    gpNormal = sqrt(glidePlane[0]*glidePlane[0] + glidePlane[1]*glidePlane[1] + glidePlane[2]*glidePlane[2]);
    if (gpNormal < 1.0e-12) {
      // an arm without a glide plane cannot constrain the move (would give 0/0)
      DUMP("arm " << i << " of DD node " << node.getIndex() << " has no glide-plane normal; ignored", DBG_WARNING);
      continue;
    }

    switch(numConstraints) {
        case 0:
	  glideConstraints[0][0] = glidePlane[0] / gpNormal;
	  glideConstraints[0][1] = glidePlane[1] / gpNormal;
	  glideConstraints[0][2] = glidePlane[2] / gpNormal;
	  numConstraints = 1;
	  break;
        case 1:
	  temp = glideConstraints[0][0] * glidePlane[0] +
                 glideConstraints[0][1] * glidePlane[1] +
                 glideConstraints[0][2] * glidePlane[2];
	  testVal = 1.0 - fabs(temp) / gpNormal;
	  if(testVal > eps){
	    dpnnm = (glidePlane[0]*glideConstraints[0][0]+glidePlane[1]*glideConstraints[0][1]+glidePlane[2]*glideConstraints[0][2]);

	    glideConstraints[1][0] = glidePlane[0] - dpnnm * glideConstraints[0][0];
	    glideConstraints[1][1] = glidePlane[1] - dpnnm * glideConstraints[0][1];
	    glideConstraints[1][2] = glidePlane[2] - dpnnm * glideConstraints[0][2];

	    temp = sqrt( glideConstraints[1][0]*glideConstraints[1][0] +
			 glideConstraints[1][1]*glideConstraints[1][1] +
			 glideConstraints[1][2]*glideConstraints[1][2]);
	    
	    glideConstraints[1][0] /= temp;
	    glideConstraints[1][1] /= temp;
	    glideConstraints[1][2] /= temp;

	    // cross product
	    glideConstraints[2][0]=glideConstraints[0][1]*glideConstraints[1][2]-glideConstraints[0][2]*glideConstraints[1][1];
	    glideConstraints[2][1]=glideConstraints[0][2]*glideConstraints[1][0]-glideConstraints[0][0]*glideConstraints[1][2];
	    glideConstraints[2][2]=glideConstraints[0][0]*glideConstraints[1][1]-glideConstraints[0][1]*glideConstraints[1][0];
	    numConstraints = 2;
	  }
	  break;
	case 2:  
	  temp = glideConstraints[2][0] * glidePlane[0] +
	         glideConstraints[2][1] * glidePlane[1] +
	         glideConstraints[2][2] * glidePlane[2];
	  testVal = fabs(temp) / gpNormal;
	  
	  if (testVal > eps) {
	    numConstraints = 3;
	  }
	  break;
    }
  }

  switch(numConstraints){
      Real S1;
      case 1:
	S1 = disp[0]*glideConstraints[0][0]+disp[1]*glideConstraints[0][1]+disp[2]*glideConstraints[0][2];
	disp[0] -= S1 * glideConstraints[0][0];
	disp[1] -= S1 * glideConstraints[0][1];
	disp[2] -= S1 * glideConstraints[0][2];
	break;

      case 2:
	S1 = disp[0]*glideConstraints[2][0]+disp[1]*glideConstraints[2][1]+disp[2]*glideConstraints[2][2];
	disp[0] = S1 * glideConstraints[2][0];
	disp[1] = S1 * glideConstraints[2][1];
	disp[2] = S1 * glideConstraints[2][2];
	break;
      case 3:
	disp[0] = 0.0;
	disp[0] = 0.0;
	disp[0] = 0.0;
	break;
  }
}

// /* -------------------------------------------------------------------------- */
// template <typename DomainDD, typename DomainMD, UInt Dim>
// void CADD_template<DomainDD,DomainMD,Dim>::computeNextPositionBasedOnCompute(std::vector<double> computed_x,
// 									     std::vector<double> computed_z,
// 									     Real x, Real z,
// 									     double mindist, 
// 									     double maxdist, 
// 									     double * next_position){
//   std::vector<double> pointX;
//   std::vector<double> pointZ;
//   std::vector<double> distances;
//   for(UInt i = 0; i < computed_x.size(); ++i){
//     double dist = sqrt((computed_x[i]-x)*(computed_x[i]-x) + (computed_z[i]-z)*(computed_z[i]-z));
//     pointX.push_back(computed_x[i]);
//     pointZ.push_back(computed_z[i]);
//     distances.push_back(dist);
//   }

//   double temp_min1 = 1E+5;
//   double temp_min2 = 1E+5;
//   UInt index1 = -1;
//   UInt index2 = -1;
  
//   for(UInt i = 0; i < distances.size(); ++i){
//     if(distances[i] < temp_min1){
//       temp_min1 = distances[i];
//       index1 = i;
//     }
//   }
//   if(index1 == UInt(-1))
//     LM_FATAL("problem: not correct index1");
//   for(UInt i = 0; i < distances.size(); ++i){
//     if( (distances[i] < temp_min2) && (i!=index1) ){
//       temp_min2 = distances[i];
//       index2 = i;
//     }
//   }
//   if(index2 == UInt(-1))
//     LM_FATAL("problem: not correct index2");
  
//   double pointX0 = pointX[index1];
//   double pointX1 = pointX[index2];
//   double pointZ0 = pointZ[index1];
//   double pointZ1 = pointZ[index2];
//   pointX[0] = pointX0;
//   pointX[1] = pointX1;
//   pointZ[0] = pointZ0;
//   pointZ[1] = pointZ1;

//   double xx = pointX[0] - pointX[1];
//   double zz = pointZ[0] - pointZ[1];
//   double dist = ((xx * (x - pointX[0])) + (zz * (z - pointZ[0]))) / ((xx * xx) + (zz * zz));
//   if(dist > 10.0)
//     LM_FATAL("problem in dist: "<< dist<< ", and (x,z)=("<<x<<","<<z<<
// 	     ") with pointX0:"<<pointX0<<", pointX1:"<<pointX1<<", pointZ0:"<<pointZ0<<", pointZ1:"<<pointZ1<<".");
  
//   next_position[0] = pointX[0] + xx*dist;
//   next_position[1] = 0.0;
//   next_position[2] = pointZ[0] + zz*dist;
//   return; 
// }
// /* -------------------------------------------------------------------------- */
// template <typename DomainDD, typename DomainMD, UInt Dim>
// void CADD_template<DomainDD,DomainMD,Dim>::moveDDconstNode2MDcore(std::vector<double> & computed_x,
// 								  std::vector<double> & computed_y,
// 								  std::vector<double> & computed_z,
// 								  RefDDNode node){
//   UInt delete_idx = 0;
//   bool found (false);
//   UInt total_num = computed_x.size();
//   double minimum_distance = 1000.0;

//   Real prev_x = node.position(0);
//   Real prev_y = node.position(1);
//   Real prev_z = node.position(2);

//   for(UInt i = 0; i < total_num; ++i){
//     double dist = sqrt((computed_x[i]-prev_x)*(computed_x[i]-prev_x) + 
// 		       (computed_z[i]-prev_z)*(computed_z[i]-prev_z));
//     if(dist < minimum_distance){
//       minimum_distance = dist;
//       node.position(0) = computed_x[i];
//       node.position(1) = computed_y[i];
//       node.position(2) = computed_z[i];
//       delete_idx = i;
//       found = true;
//     }
//   }
//   if(found) {
//     computed_x.erase(computed_x.begin()+delete_idx);
//     computed_y.erase(computed_y.begin()+delete_idx);
//     computed_z.erase(computed_z.begin()+delete_idx);
//     DUMP(std::setw(7)<<" Node ("<< 
// 	 std::setw(8) << prev_x << std::setw(8) << prev_y << std::setw(8) << prev_z << ") --> (" << 
// 	 std::setw(8) << node.position(0) << 
// 	 std::setw(8) << node.position(1) << 
// 	 std::setw(8) << node.position(2) << ")",DBG_MESSAGE);
//   }
//   return;
// }
// /* -------------------------------------------------------------------------- */
// template <typename DomainDD, typename DomainMD, UInt Dim>
// void CADD_template<DomainDD,DomainMD,Dim>::findPointInDDLine(std::vector<double> ddx,
// 							     std::vector<double> ddy,
// 							     std::vector<double> ddz,
// 							     double pts0[],
// 							     double pts1[],
// 							     double pts2[],
// 							     double pts3[],
// 							     std::vector<double> & NextDDXs,
// 							     std::vector<double> & NextDDYs,
// 							     std::vector<double> & NextDDZs){
//   for (UInt i=0; i<ddx.size()-1; ++i){
//     double curr_dd[3] = {ddx[i],  0.0,ddz[i]};
//     double next_dd[3] = {ddx[i+1],0.0,ddz[i+1]};
//     double int_x,int_z;
//     if(intersectTwoD(curr_dd,next_dd,pts0,pts1,&int_x,&int_z,1)){
//       NextDDXs.push_back(int_x);
//       NextDDYs.push_back(0.0);
//       NextDDZs.push_back(int_z);
//     } 
//     if(intersectTwoD(curr_dd,next_dd,pts1,pts2,&int_x,&int_z,1)){
//       NextDDXs.push_back(int_x);
//       NextDDYs.push_back(0.0);
//       NextDDZs.push_back(int_z);
//     } 
//     if(intersectTwoD(curr_dd,next_dd,pts2,pts3,&int_x,&int_z,1)){
//       NextDDXs.push_back(int_x);
//       NextDDYs.push_back(0.0);
//       NextDDZs.push_back(int_z);
//     } 
//     if(intersectTwoD(curr_dd,next_dd,pts3,pts0,&int_x,&int_z,1)){
//       NextDDXs.push_back(int_x);
//       NextDDYs.push_back(0.0);
//       NextDDZs.push_back(int_z);
//     } 
//   }
// }

/* --------------------------------------------------------------------------

   applyDetection does following jobs in two kinds of processors (MD and DD)

   MD: 1. compute MD dislocation coordinates (DXA or user-defined compute)
       2. send to DD processor

   DD: 1. (at every step) constrain DD nodes located in MD domain
       3. receive the MD dislocation coordinates from MD processor
       4. move DD nodes to the closest MD segements
       5. register the remained MD cores as new DD nodes
       6. check topology - remesh

-------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::applyDetection()
{

  // Detection rows go from MD rank 0 to every DD rank. A row is x y z (stride 3: core
  // points, e.g. centro atoms) or x y z bx by bz nx ny nz piece_id (stride 10: full-
  // dislocation centrelines from DXA, see DETECT_LINE_REACH): consecutive rows with the
  // same piece_id are joined into segments.
  UInt num_dislo = 0;
  UInt stride = 3;
  std::vector<Real> rows;   // num_dislo*stride

  if(this->is_in_atomic){
    if (current_step % this->detect_freq == 0){
      UInt my_rank_in_MD = Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_atomic);
      std::vector<std::vector<double> > dislocations;

      STARTTIMER("detect_cores_by_compute");
      this->detect_cores_by_compute(&num_dislo, &dislocations);
      STOPTIMER("detect_cores_by_compute");

      if(my_rank_in_MD == 0){
	stride = num_dislo ? dislocations[0].size() : 3;
	rows.resize(num_dislo*stride);
	for(UInt i = 0; i < num_dislo; ++i)
	  for(UInt k = 0; k < stride; ++k) rows[i*stride+k] = dislocations[i][k];

	if(this->is_in_atomic != this->is_in_dd){
	  UInt nbDDprocs = Communicator::getCommunicator().getNBprocsOnGroup(this->comm_group_dd);
	  for (UInt i = 0; i < nbDDprocs; ++i) {
	    int real_rank = Communicator::getCommunicator().realRank(i,this->comm_group_dd);
	    int rank_in_group = Communicator::getCommunicator().groupRank(real_rank,this->comm_group_dd);
	    UInt hdr[2] = {num_dislo, stride};
	    Communicator::getCommunicator().send(hdr,2,rank_in_group,this->comm_group_dd,
						 "number of dislocation cores and row length");
	    if (num_dislo)
	      Communicator::getCommunicator().send(&rows[0],num_dislo*stride,rank_in_group,
						   this->comm_group_dd,"coordinates of dislocation cores");
	  }
	}
      }
    }
  }

  if (this->is_in_dd){

    if (current_step % this->detect_freq == 0){
      STARTTIMER("receiveMDcores");
      std::vector<double> MDXs;      
      std::vector<double> MDYs;      
      std::vector<double> MDZs;

      UInt total_md_atoms = 0;
      if(this->is_in_atomic != this->is_in_dd){
	UInt hdr[2] = {0, 3};
	Communicator::getCommunicator().receive(hdr,2,0,this->comm_group_atomic,"number of dislocation cores and row length");
	num_dislo = hdr[0]; stride = hdr[1];
	rows.resize(num_dislo*stride);
	if (num_dislo)
	  Communicator::getCommunicator().receive(&rows[0],num_dislo*stride,0,this->comm_group_atomic,
						  "coordinates of dislocation cores");
      }
      const bool line_mode = (stride == 10);

      std::vector<bool> row_kept(num_dislo, true);
      for (UInt j = 0; j < num_dislo; ++j) {
	MDXs.push_back(rows[j*stride]);
	MDYs.push_back(rows[j*stride+1]);
	MDZs.push_back(rows[j*stride+2]);
	total_md_atoms += 1;
      }
      
      // the margin is for point clouds (the centro filter flags the box faces); DXA
      // centrelines are already cut to the MD region by the compute
      if (!line_mode && this->detect_boundary_margin > 0. && total_md_atoms > 0) {
	const Real mg = this->detect_boundary_margin;
	UInt kept = 0;
	std::vector<bool> keep(total_md_atoms, false);
	for (UInt j = 0; j < total_md_atoms; ++j) {
	  if (MDXs[j] < this->md_xrange0[0]+mg || MDXs[j] > this->md_xrange0[1]-mg ||
	      MDYs[j] < this->md_yrange0[0]+mg || MDYs[j] > this->md_yrange0[1]-mg ||
	      MDZs[j] < this->md_zrange0[0]+mg || MDZs[j] > this->md_zrange0[1]-mg) continue;
	  keep[j] = true; ++kept;
	}
	if (kept == 0) {
	  DUMP("all " << total_md_atoms << " MD core points are within DETECT_BOUNDARY_MARGIN of the MD box; none dropped", DBG_MESSAGE);
	} else if (line_mode) {
	  row_kept = keep;   // segments are built from kept rows only
	} else {
	  UInt k2 = 0;
	  for (UInt j = 0; j < total_md_atoms; ++j) if (keep[j]) {
	    MDXs[k2] = MDXs[j]; MDYs[k2] = MDYs[j]; MDZs[k2] = MDZs[j]; ++k2;
	  }
	  MDXs.resize(kept); MDYs.resize(kept); MDZs.resize(kept);
	  total_md_atoms = kept;
	}
      }

      // stride 10: segments between consecutive kept rows of the same piece
      std::vector<UInt> segs;   // index of the first row of each segment
      if (line_mode) {
	for (UInt j = 0; j+1 < num_dislo; ++j)
	  if (row_kept[j] && row_kept[j+1] && rows[j*stride+9] == rows[(j+1)*stride+9]) segs.push_back(j);
	if (segs.empty() && num_dislo)
	  DUMP("DXA_LINES: " << num_dislo << " rows but no segment", DBG_MESSAGE);
      }
      if( total_md_atoms == 0)
	DUMP("No atoms received!",DBG_MESSAGE);
      STOPTIMER("receiveMDcores");

      // diagnostics: LM_CADD_TRACE=1 prints the received cores and every slaved-node move
      const bool trace = (getenv("LM_CADD_TRACE") != NULL);
      if (trace && total_md_atoms > 0){
	Real lo[3] = {MDXs[0],MDYs[0],MDZs[0]}, hi[3] = {MDXs[0],MDYs[0],MDZs[0]};
	UInt nonfinite = 0;
	for (UInt j = 0; j < total_md_atoms; ++j){
	  Real c[3] = {MDXs[j],MDYs[j],MDZs[j]};
	  for (UInt k = 0; k < 3; ++k){
	    if (!std::isfinite(c[k])) { ++nonfinite; continue; }
	    lo[k] = std::min(lo[k],c[k]); hi[k] = std::max(hi[k],c[k]);
	  }
	}
	DUMP("CADD_TRACE received " << total_md_atoms << " MD core points, non-finite coords " << nonfinite
	     << ", bbox x[" << lo[0] << "," << hi[0] << "] y[" << lo[1] << "," << hi[1]
	     << "] z[" << lo[2] << "," << hi[2] << "]", DBG_MESSAGE);
      }
      // stop with a full node listing as soon as a DD node or one of its neighbours is not finite
      auto checkDDNodes = [&](const char * where){
	IteratorDDNodes it = this->domA.getContainerNodes().getIterator();
	bool bad = false;
	for (RefDDNode n = it.getFirst(); !it.end(); n = it.getNext()){
	  for (UInt k = 0; k < 3; ++k) if (!std::isfinite(n.position(k))) bad = true;
	  for (UInt a = 0; a < n.getNbrOfNeighs(); ++a) {
	    Real l2 = 0.;
	    for (UInt k = 0; k < 3; ++k) {
	      if (!std::isfinite(n.getNeighborNodeCoord(a,k))) bad = true;
	      Real d = n.getNeighborNodeCoord(a,k) - n.position(k); l2 += d*d;
	    }
	    if (l2 < 1.0e-12) bad = true;   // zero-length segment: ParaDiS aborts in GetUnitVector
	  }
	}
	if (!bad) return;
	DUMP("CADD_CHECK non-finite DD node or zero-length segment " << where << "; node list:", DBG_MESSAGE);
	for (RefDDNode n = it.getFirst(); !it.end(); n = it.getNext()){
	  std::stringstream line;
	  line << "  node " << n.getIndex() << (n.isSlave() ? " slave" : " free ")
	       << " x=(" << n.position(0) << "," << n.position(1) << "," << n.position(2) << ") arms:";
	  for (UInt a = 0; a < n.getNbrOfNeighs(); ++a)
	    line << " (" << n.getNeighborNodeCoord(a,0) << "," << n.getNeighborNodeCoord(a,1)
		 << "," << n.getNeighborNodeCoord(a,2) << ")";
	  DUMP(line.str(), DBG_MESSAGE);
	}
	LM_FATAL("non-finite DD node coordinates or zero-length segment " << where);
      };

      checkDDNodes("before the coupling moved anything (i.e. after the ParaDiS step)");
      //Real avgSeg0 = (this->minSeg0+this->maxSeg0)/2.;
      int injectPad = 1;
      STARTTIMER("moveSlavedDDNodes");
      // A slaved node is snapped onto its nearest MD core point independently of the
      // other nodes. Where two parts of the line come close (Frank-Read pinch-off, loop
      // reaching a pinning point) two nodes can then land on the same point, giving a
      // zero-length segment. Skip a move that would bring the node closer than
      // min_node_dist to one of its neighbours or to a node already moved in this pass.
      const Real min_node_dist = 1.0; // Angstrom
      std::vector<Real> moved_to;      // x,y,z of the nodes moved in this pass
      UInt skipped_moves = 0;
      UInt line_snapped = 0, line_none = 0, line_offplane = 0, line_b_mismatch = 0;
      UInt line_released = 0, line_kept_free = 0, line_released_blocked = 0;
      UInt line_cross_slipped = 0, line_arms_switched = 0, line_cross_slip_refused = 0;
      // closest point on a DXA centreline segment whose Burgers vector is parallel (either
      // sign) to the node's arm 0; pass 1 ignores b if nothing matched. Returns 0: no
      // segment, 1: b matched, 2: matched only without b. Disp = closest point - x.
      Real hit_t[3] = {0.,0.,0.};      // unit direction of the centreline segment last hit
      auto lineSearch = [&](RefDDNode & n, const Real x[3], Real Disp[3], Real best_n[3], Real & dist) -> int {
	Real bd[3] = {n.burgersVectorX(0), n.burgersVectorY(0), n.burgersVectorZ(0)};
	Real lbd = sqrt(bd[0]*bd[0]+bd[1]*bd[1]+bd[2]*bd[2]);
	dist = 1e+8;
	bool f0 = false; Real d0 = 1e+8, D0[3], n0[3], t0[3];
	for (UInt pass = 0; pass < 2; ++pass) {
	  bool found = false;
	  for (UInt q = 0; q < segs.size(); ++q) {
	    const Real *A = &rows[segs[q]*stride], *B = &rows[(segs[q]+1)*stride];
	    if (pass == 0 && lbd > 0.) {
	      Real lb = sqrt(A[3]*A[3]+A[4]*A[4]+A[5]*A[5]);
	      if (lb > 0. && fabs(A[3]*bd[0]+A[4]*bd[1]+A[5]*bd[2]) < 0.9*lb*lbd) continue;
	    }
	    Real ab[3] = {B[0]-A[0], B[1]-A[1], B[2]-A[2]};
	    Real l2 = ab[0]*ab[0]+ab[1]*ab[1]+ab[2]*ab[2];
	    Real t = l2 > 1e-12 ? ((x[0]-A[0])*ab[0]+(x[1]-A[1])*ab[1]+(x[2]-A[2])*ab[2])/l2 : 0.;
	    // at the open end of a piece (where the compute cut the line) the line may be
	    // extended straight by detect_line_extend, so that a node near the MD boundary
	    // keeps following the core until it is released
	    const UInt j = segs[q];
	    const bool open_lo = (j == 0 || rows[(j-1)*stride+9] != A[9]);
	    const bool open_hi = (j+2 >= num_dislo || rows[(j+2)*stride+9] != A[9]);
	    const Real ext = l2 > 1e-12 ? this->detect_line_extend/sqrt(l2) : 0.;
	    t = std::min(open_hi ? 1.0+ext : 1.0, std::max(open_lo ? -ext : 0.0, t));
	    Real c[3] = {A[0]+t*ab[0]-x[0], A[1]+t*ab[1]-x[1], A[2]+t*ab[2]-x[2]};
	    Real d = sqrt(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]);
	    if (d < dist) {
	      dist = d; found = true;
	      for (UInt k = 0; k < 3; ++k) { Disp[k] = c[k]; best_n[k] = A[6+k]; hit_t[k] = l2 > 1e-12 ? ab[k]/sqrt(l2) : 0.; }
	    }
	  }
	  if (found && pass == 0 && this->detect_line_any_b && dist > this->detect_line_reach) {
	    // DETECT_LINE_ANY_B: the closest line of this b is out of reach; take the closest
	    // line of any b (e.g. a residual centreline of a sessile/faulted core) if it is in reach
	    f0 = true; d0 = dist;
	    for (UInt k = 0; k < 3; ++k) { D0[k] = Disp[k]; n0[k] = best_n[k]; t0[k] = hit_t[k]; }
	    dist = 1e+8;
	    continue;
	  }
	  if (found && pass == 1 && f0 && dist > this->detect_line_reach) found = false;
	  if (found) return pass == 0 ? 1 : 2;
	}
	if (f0) {
	  dist = d0;
	  for (UInt k = 0; k < 3; ++k) { Disp[k] = D0[k]; best_n[k] = n0[k]; hit_t[k] = t0[k]; }
	  return 1;
	}
	return 0;
      };

      // DETECT_LINE_ORDERED: the slaved nodes of one DD line that match the same centreline
      // polyline get distinct targets along it, in DD order and spaced by DD arc length.
      struct LineTarget { bool assigned = false, leftover = false; int hit = 0;
			  Real disp[3] = {0.,0.,0.}, n[3] = {0.,0.,0.}, t[3] = {0.,0.,0.}; };
      std::map<int, LineTarget> ordered;     // DD node index -> target
      UInt line_released_leftover = 0, line_ordered_runs = 0, line_ordered_nodes = 0, line_reslave_held = 0, line_leftover_snapped = 0;
      if (line_mode && this->detect_line_ordered && !segs.empty()) {
	// polylines = maximal runs of consecutive segments sharing a row
	std::vector<std::vector<UInt> > polys;            // row indices
	std::vector<UInt> seg_poly(segs.size()), seg_pos(segs.size());
	for (UInt q = 0; q < segs.size(); ++q) {
	  if (q == 0 || segs[q] != segs[q-1]+1) polys.push_back(std::vector<UInt>(1, segs[q]));
	  seg_poly[q] = polys.size()-1; seg_pos[q] = polys.back().size()-1;
	  polys.back().push_back(segs[q]+1);
	}
	std::vector<std::vector<Real> > cum(polys.size());
	for (UInt p = 0; p < polys.size(); ++p) {
	  cum[p].assign(polys[p].size(), 0.);
	  for (UInt i = 1; i < polys[p].size(); ++i) {
	    const Real *A = &rows[polys[p][i-1]*stride], *B = &rows[polys[p][i]*stride];
	    cum[p][i] = cum[p][i-1] + sqrt((B[0]-A[0])*(B[0]-A[0])+(B[1]-A[1])*(B[1]-A[1])+(B[2]-A[2])*(B[2]-A[2]));
	  }
	}
	// closest point (same b rules and end extension as lineSearch) as (polyline, arc length)
	auto project = [&](RefDDNode & n, const Real x[3], int & poly, Real & s, Real & dist) -> int {
	  Real bd[3] = {n.burgersVectorX(0), n.burgersVectorY(0), n.burgersVectorZ(0)};
	  Real lbd = sqrt(bd[0]*bd[0]+bd[1]*bd[1]+bd[2]*bd[2]);
	  dist = 1e+8; poly = -1; s = 0.;
	  bool f0 = false; Real d0 = 1e+8, s0 = 0.; int p0 = -1;
	  for (UInt pass = 0; pass < 2; ++pass) {
	    bool found = false;
	    for (UInt q = 0; q < segs.size(); ++q) {
	      const Real *A = &rows[segs[q]*stride], *B = &rows[(segs[q]+1)*stride];
	      if (pass == 0 && lbd > 0.) {
		Real lb = sqrt(A[3]*A[3]+A[4]*A[4]+A[5]*A[5]);
		if (lb > 0. && fabs(A[3]*bd[0]+A[4]*bd[1]+A[5]*bd[2]) < 0.9*lb*lbd) continue;
	      }
	      Real ab[3] = {B[0]-A[0], B[1]-A[1], B[2]-A[2]};
	      Real l2 = ab[0]*ab[0]+ab[1]*ab[1]+ab[2]*ab[2];
	      if (l2 < 1e-12) continue;
	      Real t = ((x[0]-A[0])*ab[0]+(x[1]-A[1])*ab[1]+(x[2]-A[2])*ab[2])/l2;
	      const UInt p = seg_poly[q], i = seg_pos[q];
	      const Real ext = this->detect_line_extend/sqrt(l2);
	      t = std::min(i+2 == polys[p].size() ? 1.0+ext : 1.0, std::max(i == 0 ? -ext : 0.0, t));
	      Real c[3] = {A[0]+t*ab[0]-x[0], A[1]+t*ab[1]-x[1], A[2]+t*ab[2]-x[2]};
	      Real d = sqrt(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]);
	      if (d < dist) { dist = d; found = true; poly = p; s = cum[p][i] + t*sqrt(l2); }
	    }
	    if (found && pass == 0 && this->detect_line_any_b && dist > this->detect_line_reach) {
	      f0 = true; d0 = dist; s0 = s; p0 = poly;     // DETECT_LINE_ANY_B, as in lineSearch
	      dist = 1e+8;
	      continue;
	    }
	    if (found && pass == 1 && f0 && dist > this->detect_line_reach) found = false;
	    if (found) return pass == 0 ? 1 : 2;
	  }
	  if (f0) { dist = d0; s = s0; poly = p0; return 1; }
	  return 0;
	};
	// point, tangent and normal at arc length s of polyline p (straight beyond its ends)
	auto pointAt = [&](UInt p, Real s, Real P[3], Real T[3], Real N[3]) {
	  const std::vector<Real> & c = cum[p];
	  UInt i = std::upper_bound(c.begin(), c.end(), s) - c.begin();
	  i = (i == 0) ? 0 : i-1;
	  if (i+1 >= c.size()) i = c.size()-2;
	  const Real *A = &rows[polys[p][i]*stride], *B = &rows[polys[p][i+1]*stride];
	  const Real L = c[i+1]-c[i];
	  for (UInt k = 0; k < 3; ++k) {
	    T[k] = L > 1e-12 ? (B[k]-A[k])/L : 0.;
	    P[k] = A[k] + (s-c[i])*T[k];
	    N[k] = A[6+k];
	  }
	};
	// slaved nodes inside the MD region, with their projection
	struct SNode { Real x[3]; int hit, poly; Real s, dist; std::vector<int> nb; };
	std::map<int, SNode> sn;
	IteratorDDNodes it0 = this->domA.getContainerNodes().getIterator();
	for (RefDDNode n = it0.getFirst(); !it0.end(); n = it0.getNext()) {
	  if (!n.isSlave()) continue;
	  Real x[3] = {n.position(0), n.position(1), n.position(2)};
	  if (!(x[0] < this->md_xrange[1] && this->md_xrange[0] < x[0] && x[1] < this->md_yrange[1] &&
		this->md_yrange[0] < x[1] && x[2] < this->md_zrange[1] && this->md_zrange[0] < x[2])) continue;
	  SNode e;
	  for (UInt k = 0; k < 3; ++k) e.x[k] = x[k];
	  e.hit = project(n, x, e.poly, e.s, e.dist);
	  for (UInt a = 0; a < n.getNbrOfNeighs(); ++a) e.nb.push_back(n.getNeighborNodeIndex(a));
	  sn[n.getIndex()] = e;
	}
	// links between slaved nodes; the neighbour must be the node at that position (one DD
	// domain: tag index = node index); junctions (more than two slaved links) stand alone
	std::map<int, std::vector<int> > link;
	for (auto & kv : sn) {
	  std::vector<int> & L = link[kv.first];
	  for (int j : kv.second.nb) if (sn.count(j)) L.push_back(j);
	}
	for (auto & kv : link) if (kv.second.size() > 2) {
	  for (int j : kv.second) { auto & Lj = link[j]; Lj.erase(std::remove(Lj.begin(), Lj.end(), kv.first), Lj.end()); }
	  kv.second.clear();
	}
	// ordered chains: open chains from their ends first, then closed loops
	std::map<int, bool> seen;
	std::vector<std::vector<int> > chains;
	auto walk = [&](int start) {
	  std::vector<int> ch; int prev = -1, cur = start;
	  while (cur >= 0 && !seen[cur]) {
	    seen[cur] = true; ch.push_back(cur);
	    int nxt = -1;
	    for (int j : link[cur]) if (j != prev && !seen[j]) { nxt = j; break; }
	    prev = cur; cur = nxt;
	  }
	  chains.push_back(ch);
	};
	for (auto & kv : link) if (!seen[kv.first] && kv.second.size() <= 1) walk(kv.first);
	for (auto & kv : link) if (!seen[kv.first]) walk(kv.first);
	// runs of consecutive chain nodes on the same polyline, within reach
	const Real ext = this->detect_line_extend;
	for (auto & ch : chains) {
	  UInt r0 = 0;
	  while (r0 < ch.size()) {
	    const SNode & f = sn[ch[r0]];
	    UInt r1 = r0+1;
	    if (f.hit > 0 && f.dist <= this->detect_line_reach)
	      while (r1 < ch.size() && sn[ch[r1]].hit > 0 && sn[ch[r1]].poly == f.poly &&
		     sn[ch[r1]].dist <= this->detect_line_reach) ++r1;
	    if (f.hit > 0 && f.dist <= this->detect_line_reach) {
	      const UInt m = r1 - r0, p = f.poly;
	      std::vector<Real> arc(m, 0.);
	      UInt a = 0;
	      for (UInt i = 1; i < m; ++i) {
		const Real *u = sn[ch[r0+i-1]].x, *v = sn[ch[r0+i]].x;
		arc[i] = arc[i-1] + sqrt((v[0]-u[0])*(v[0]-u[0])+(v[1]-u[1])*(v[1]-u[1])+(v[2]-u[2])*(v[2]-u[2]));
	      }
	      for (UInt i = 1; i < m; ++i) if (sn[ch[r0+i]].dist < sn[ch[r0+a]].dist) a = i;
	      const Real ds = sn[ch[r1-1]].s - f.s, Ldd = arc[m-1];
	      Real dir = 1., scale = 1.;
	      if (m > 1) {
		if (fabs(ds) > 1.) dir = ds > 0. ? 1. : -1.;
		else {   // collapsed onto one point: orient by the DD chord against the centreline
		  Real P[3], T[3], N[3];
		  pointAt(p, sn[ch[r0+a]].s, P, T, N);
		  const Real *u = sn[ch[r0]].x, *v = sn[ch[r1-1]].x;
		  dir = ((v[0]-u[0])*T[0]+(v[1]-u[1])*T[1]+(v[2]-u[2])*T[2]) < 0. ? -1. : 1.;
		}
		if (Ldd > 1. && fabs(ds) > 1.) scale = std::min(2.0, std::max(0.5, fabs(ds)/Ldd));
		++line_ordered_runs; line_ordered_nodes += m;
	      }
	      for (UInt i = 0; i < m; ++i) {
		const SNode & e = sn[ch[r0+i]];
		LineTarget & tg = ordered[ch[r0+i]];
		const Real s = sn[ch[r0+a]].s + dir*scale*(arc[i]-arc[a]);
		if (s < -ext || s > cum[p].back()+ext) { tg.leftover = true; continue; }
		Real P[3];
		pointAt(p, s, P, tg.t, tg.n);
		for (UInt k = 0; k < 3; ++k) tg.disp[k] = P[k] - e.x[k];
		tg.hit = e.hit; tg.assigned = true;
	      }
	    }
	    r0 = r1;
	  }
	}
      }
      IteratorDDNodes nodes = this->domA.getContainerNodes().getIterator();
      for (RefDDNode nd = nodes.getFirst(); !nodes.end(); nd = nodes.getNext()){
	
	Real dd_node[3] = {nd.position(0), nd.position(1), nd.position(2)};	  
	
	if(nd.isSlave()) {
	  injectPad = 0;
	  if((nd.position(0) < this->md_xrange[1]) && (this->md_xrange[0] < nd.position(0)) &&
	     (nd.position(1) < this->md_yrange[1]) && (this->md_yrange[0] < nd.position(1)) && 	     
	     (nd.position(2) < this->md_zrange[1]) && (this->md_zrange[0] < nd.position(2))){
	    
	    Real  Disp[3] = {0.0, 0.0, 0.0};
	    
	    Real saved_dist = 1e+8;
	    if (line_mode) {
	      Real best_n[3] = {0.,0.,0.};
	      int hit = 0;
	      auto og = ordered.find(nd.getIndex());
	      if (og != ordered.end() && og->second.leftover && this->detect_line_release &&
		  !this->detect_line_leftover_snap) {
		// beyond the end of the centreline its DD line is matched to: another node of the
		// line already has the end, so let DD move this one
		nd.releaseSlave();
		this->ordered_leftover_step[nd.getIndex()] = current_step;
		++line_released_leftover;
		continue;
	      }
	      if (og != ordered.end() && og->second.assigned) {
		hit = og->second.hit;
		for (UInt k = 0; k < 3; ++k) { Disp[k] = og->second.disp[k]; best_n[k] = og->second.n[k]; hit_t[k] = og->second.t[k]; }
		saved_dist = sqrt(Disp[0]*Disp[0]+Disp[1]*Disp[1]+Disp[2]*Disp[2]);
	      } else {
		// not ordered, or left over with DETECT_LINE_LEFTOVER_SNAP: own closest point
		if (og != ordered.end() && og->second.leftover) ++line_leftover_snapped;
		hit = lineSearch(nd, dd_node, Disp, best_n, saved_dist);
	      }
	      const bool found = (hit > 0);
	      if (hit == 2) ++line_b_mismatch;
	      if ((!found || saved_dist > this->detect_line_reach) && this->detect_line_release && !segs.empty()) {
		// no MD dislocation near this slaved node (e.g. the MD line annihilated at a
		// Frank-Read pinch-off): let DD move it until a line comes within reach again
		nd.releaseSlave();
		++line_released;
		continue;
	      }
	      if (!found || saved_dist > this->detect_line_reach) {
		for (UInt k = 0; k < 3; ++k) Disp[k] = 0.;
		++line_none;
	      } else {
		// does the line lie in this node's glide plane? Without DETECT_LINE_CROSS_SLIP
		// applyGlideConstraint keeps the node in its plane (counted only)
		Real g[3] = {nd.getNormal(0,0), nd.getNormal(0,1), nd.getNormal(0,2)};
		Real lg = sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);
		Real ln = sqrt(best_n[0]*best_n[0]+best_n[1]*best_n[1]+best_n[2]*best_n[2]);
		if (lg > 0. && ln > 0. && fabs(g[0]*best_n[0]+g[1]*best_n[1]+g[2]*best_n[2]) < 0.95*lg*ln) {
		  ++line_offplane;
		  // cross-slip: the MD line is on another plane that contains b (the DXA normal of a
		  // dissociated line is bA x bB of its partials, a {111} plane). Put the arms that
		  // lie in that plane (near-screw segments: |l.n| < DETECT_CROSS_SLIP_TOL) on it;
		  // other arms keep their plane, so a node between a cross-slipped and a primary
		  // segment stays on the intersection of both planes, as in ParaDiS cross-slip.
		  if (this->detect_line_cross_slip) {
		    Real nn[3] = {best_n[0]/ln, best_n[1]/ln, best_n[2]/ln};
		    Real bd[3] = {nd.burgersVectorX(0), nd.burgersVectorY(0), nd.burgersVectorZ(0)};
		    Real lb = sqrt(bd[0]*bd[0]+bd[1]*bd[1]+bd[2]*bd[2]);
		    // and the hit centreline segment must itself lie in that plane: a line that only
		    // carries the normal of its partials (e.g. the MD-only arms joining the two
		    // test2 sources, 19 degrees off (11-1)) is not followed
		    const Real tn = fabs(hit_t[0]*nn[0]+hit_t[1]*nn[1]+hit_t[2]*nn[2]);
		    if (lb > 0. && fabs(nn[0]*bd[0]+nn[1]*bd[1]+nn[2]*bd[2]) < 0.05*lb && tn < 0.15) {
		      UInt switched = 0;
		      for (UInt a = 0; a < nd.getNbrOfNeighs(); ++a) {
			Real l[3], l2 = 0.;
			for (UInt k = 0; k < 3; ++k) { l[k] = nd.getNeighborNodeCoord(a,k) - dd_node[k]; l2 += l[k]*l[k]; }
			if (l2 < 1e-12) continue;
			if (fabs(l[0]*nn[0]+l[1]*nn[1]+l[2]*nn[2]) < this->detect_cross_slip_tol*sqrt(l2) &&
			    nd.setArmNormal(a, nn))
			  ++switched;
		      }
		      if (switched) { ++line_cross_slipped; line_arms_switched += switched; }
		      else ++line_cross_slip_refused;
		    } else
		      ++line_cross_slip_refused;
		  }
		}
		++line_snapped;
	      }
	    }
	    else
	    for (UInt j = 0; j < total_md_atoms; ++j) {
	      Real tmp_dist  = sqrt( (MDXs[j] - dd_node[0])*(MDXs[j] - dd_node[0]) + 
				     (MDYs[j] - dd_node[1])*(MDYs[j] - dd_node[1]) + 
				     (MDZs[j] - dd_node[2])*(MDZs[j] - dd_node[2]) );
	      if(tmp_dist < saved_dist){
		saved_dist = tmp_dist;
		Disp[0] = MDXs[j] - dd_node[0];
		Disp[1] = MDYs[j] - dd_node[1];
		Disp[2] = MDZs[j] - dd_node[2];
	      }
	    }
	    
	    // displacementPadNode(dd_node, MD1, MD2, Disp);

	    if (!line_mode && this->snap_strip_halfwidth > 0. && nd.getNbrOfNeighs() == 2 && total_md_atoms > 0)
	      snapAcrossLine(nd, dd_node, MDXs, MDYs, MDZs, Disp);
	    	    
	    if (trace)
	      DUMP("CADD_TRACE slave node " << nd.getIndex() << " at (" << dd_node[0] << "," << dd_node[1] << ","
		   << dd_node[2] << ") nearest core dist " << saved_dist << " disp before glide ("
		   << Disp[0] << "," << Disp[1] << "," << Disp[2] << ")", DBG_MESSAGE);
	    applyGlideConstraint(nd,Disp);
	    if (trace)
	      DUMP("CADD_TRACE   disp after glide (" << Disp[0] << "," << Disp[1] << "," << Disp[2] << ")", DBG_MESSAGE);
	    Real newP[3] = {dd_node[0]+Disp[0], dd_node[1]+Disp[1], dd_node[2]+Disp[2]};
	    Real closest = 1e+30;
	    for (UInt a = 0; a < nd.getNbrOfNeighs(); ++a) {
	      Real d2 = 0.;
	      for (UInt k = 0; k < 3; ++k) { Real d = nd.getNeighborNodeCoord(a,k) - newP[k]; d2 += d*d; }
	      closest = std::min(closest, sqrt(d2));
	    }
	    for (UInt m = 0; m < moved_to.size(); m += 3) {
	      Real d2 = 0.;
	      for (UInt k = 0; k < 3; ++k) { Real d = moved_to[m+k] - newP[k]; d2 += d*d; }
	      closest = std::min(closest, sqrt(d2));
	    }
	    if (closest < min_node_dist && line_mode && this->detect_line_release) {
	      // two DD lines snapping onto one MD line (e.g. both arms of a Frank-Read loop after
	      // the MD arms merged): let DD move the node, so the arms can annihilate in DD too
	      nd.releaseSlave();
	      ++line_released_blocked;
	    } else if (closest < min_node_dist) {
	      ++skipped_moves;
	      DUMP("slaved DD node " << nd.getIndex() << " not moved: target (" << newP[0] << "," << newP[1]
		   << "," << newP[2] << ") is " << closest << " A from another node", DBG_MESSAGE);
	    } else {
	      nd.position(0) += Disp[0];
	      nd.position(1) += Disp[1];
	      nd.position(2) += Disp[2];
	      for (UInt k = 0; k < 3; ++k) moved_to.push_back(newP[k]);
	    }
	    
	  } else{
	    nd.releaseSlave();
	    DUMP("Node "<< nd.getIndex() <<" ("<<nd.position(0)<<","<<nd.position(1)<<","<<nd.position(2)<<") is released from pad node", DBG_MESSAGE);
	  }
	} else {
	  
	  if((nd.position(0) < this->md_xrange[1]) && (this->md_xrange[0] < nd.position(0)) &&
	     (nd.position(1) < this->md_yrange[1]) && (this->md_yrange[0] < nd.position(1)) && 	     
	     (nd.position(2) < this->md_zrange[1]) && (this->md_zrange[0] < nd.position(2)) &&
	     (nd.getConstraint() != 7) ){
	    // pinned nodes (constraint 7, e.g. Frank-Read source ends) keep their pin, as in init();
	    // setSlave() would overwrite the constraint and let them drift with the MD core
	    if (line_mode && this->detect_line_ordered) {
	      auto lo = this->ordered_leftover_step.find(nd.getIndex());
	      if (lo != this->ordered_leftover_step.end()) {
		if (current_step < lo->second + this->detect_line_reslave_delay*this->detect_freq) {
		  ++line_reslave_held;
		  continue;
		}
		this->ordered_leftover_step.erase(lo);
	      }
	    }
	    if (line_mode && this->detect_line_release && !segs.empty()) {
	      Real D[3], bn[3], dist;
	      if (lineSearch(nd, dd_node, D, bn, dist) == 0 || dist > this->detect_line_reach) {
		++line_kept_free;
		continue;
	      }
	    }
	    nd.setSlave();
	    DUMP("Node "<< nd.getIndex() <<" is newly registred as pad node", DBG_MESSAGE);
	  }
	  
	}
      }
      STOPTIMER("moveSlavedDDNodes");
      if (skipped_moves)
	DUMP(skipped_moves << " slaved DD node move(s) skipped to avoid coincident nodes", DBG_MESSAGE);
      if (line_mode)
	DUMP("DXA_LINES: " << num_dislo << " rows, " << segs.size() << " segments; slaved nodes snapped "
	     << line_snapped << ", no line within " << this->detect_line_reach << " A: " << line_none
	     << ", snapped to a line of another Burgers vector: " << line_b_mismatch
	     << ", line not in the node's glide plane: " << line_offplane
	     << "; released (no line in reach) " << line_released << ", kept free " << line_kept_free
	     << ", released (move onto another node) " << line_released_blocked
	     << "; cross-slip: nodes " << line_cross_slipped << " (arms " << line_arms_switched
	     << "), not switched " << line_cross_slip_refused
	     << "; ordered: runs " << line_ordered_runs << " (nodes " << line_ordered_nodes
	     << "), released (left over) " << line_released_leftover
	     << ", held free " << line_reslave_held << ", left over snapped " << line_leftover_snapped, DBG_MESSAGE);
      
      checkDDNodes("after moving slaved nodes onto MD cores");
      STARTTIMER("DDremesh_in_CADD3d");
      remeshPadNodes(injectPad);
      STOPTIMER("DDremesh_in_CADD3d");
      checkDDNodes("after pad remesh (padInjection/padIntersection/localPadRemesh)");
      
    } // if(current_step % ....)
  } // if(is_in_dd) {
}

/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::detect_cores_by_compute(UInt *num_dislo, 
								   std::vector<std::vector<double> > * dislocations){

  FilterID id = compute_list[0];
  ComputeInterface * my_compute = dynamic_cast<ComputeInterface*>(FilterManager::getManager().getObject(id));
  if (!my_compute)
    LM_FATAL("invalid compute for detect cores " << compute_list[0]);
  my_compute->build();
  UInt n_nodes_xyz = my_compute->size();
  UInt count = 0;
  UInt num_dislo0 = 0;
  std::vector<double> dislo_X;
  std::vector<double> dislo_Y;
  std::vector<double> dislo_Z;
  if (n_nodes_xyz > 0 && my_compute->getDim() == 10) {
    // DXA centrelines: x y z bx by bz nx ny nz piece_id
    for (count = 0; count+10 <= n_nodes_xyz; count += 10) {
      std::vector<double> row(10);
      for (UInt k = 0; k < 10; ++k) row[k] = my_compute->get(count+k);
      dislocations->push_back(row);
      num_dislo0 += 1;
    }
    *num_dislo = num_dislo0;
    my_compute->empty();
    return;
  }
  for (count=0; count<n_nodes_xyz; ){
    Real ddx = my_compute->get(count);
    Real ddy = my_compute->get(count+1);
    Real ddz = my_compute->get(count+2);
    //Real pt = this->distance_ddline_from_pad;
    // if( ((ddx < this->md_xrange[1]+pt) && (this->md_xrange[0]-pt < ddx) &&  //x-range
    // 	 (ddy < this->md_yrange[1]+pt) && (this->md_yrange[0]-pt < ddy) &&  //y-range
    // 	 (ddz < this->md_zrange[1]+pt) && (this->md_zrange[0]-pt < ddz)) || //z-range
    // 	(this->detect_simple_bool)) { 
    std::vector<double> coord_vector;
    coord_vector.push_back(ddx);
    coord_vector.push_back(ddy);
    coord_vector.push_back(ddz);
    dislo_X.push_back(ddx);
    dislo_Y.push_back(ddy);
    dislo_Z.push_back(ddz);
    dislocations->push_back(coord_vector);
    num_dislo0 += 1;
    // }
    count += 3;
  }  
  *num_dislo = num_dislo0;
  my_compute->empty();
  return ;

}
// /* -------------------------------------------------------------------------- */

// template <typename DomainDD, typename DomainMD, UInt Dim>
// void CADD_template<DomainDD,DomainMD,Dim>::constructElems(std::vector<Real> nextDDXs, 
// 							  std::vector<Real> nextDDYs, 
// 							  std::vector<Real> nextDDZs,
// 							  std::vector<RefGenericElem> & els,
// 							  std::vector<double> & normal_ptr,
// 							  std::vector<double> & burgers_ptr)
// {
//   // connect md cores each other by distances
//   Real conn[2] = {0.0, 0.0};
//   std::vector<UInt> indices;

//   // This simple for-loop is valid as long as 
//   // imported MD cores are sorted next to each other
//   for (UInt i=0; i<nextDDXs.size(); ++i){
//     RefGenericElem el;
//     conn[0] = (Real) i;
//     conn[1] = (i+1)%nextDDXs.size();

//     indices.push_back((i+1)%nextDDXs.size());
//     indices.push_back(i);
    
//     el.setConnectivity(conn,2);
//     els.push_back(el);

//     normal_ptr.push_back(0.0);
//     normal_ptr.push_back(1.0);
//     normal_ptr.push_back(0.0);

//     burgers_ptr.push_back(0.0);
//     burgers_ptr.push_back(0.0);
//     burgers_ptr.push_back(1.0);
//   }
// }

/* -------------------------------------------------------------------------- 

   applyTemplateToPad does following jobs in two kinds of processors (MD and DD)

   DD: 1. close DD dislocation structures
       2. compute number of closed DD dislocation loops
       2. send to MD processor (with array form)

   MD: 1. receive the informations about DD structures from DD processor
       2. compute offset parallel curves in order to decide template regions
       for each atom...
          for each loop...
	     3. compute Barnett displacement fields
	     4. compute template displacments when the atom is in the parallel curves.
	     5. update total displacements
	  6. apply total displacements
       7. (at every step) set velocity of PAD atoms to zero

-------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::applyTemplateToPad()
{  
  IteratorAtomsSubset it = this->pad_atoms.getIterator();

  if (current_step%detect_freq == 0) {
    UInt local_data_length = 26;
    UInt data_length = 33; // data length of a dd point in global processor (closing...)

    Real **dd_points; 
    UInt num_dd_pts;
    UInt num_dd_pts0;
    Real **dd_points0;

    if(this->is_in_dd){
      
      UInt my_rank_in_DD = Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_dd);    
      UInt nbDDprocs = Communicator::getCommunicator().getNBprocsOnGroup(this->comm_group_dd);

      // UInt num_dd_pts0_global = 0;
      // UInt collecting = 0;
      // Real *dd_points0_global = CollectingDDpoints();o

      
      // declare data array for (unclosed) dd points in a local processor
      Real *dd_points0_local;
      UInt num_dd_pts0_local = this->domA.getNBNodes();
      dd_points0_local = (Real *) calloc(num_dd_pts0_local*local_data_length, sizeof(Real));

      // collecting dd points
      UInt collecting = 0;
      collecting = CollectingLocalDDpoints(dd_points0_local,num_dd_pts0_local,local_data_length); 
      Communicator::getCommunicator().reduce(&collecting,1,this->comm_group_dd,
      					     "boolean to detect any errors occurring in collecting local nodes",OP_SUM);

      // evaluate total number of points
      UInt num_dd_pts0_global = 0;
      MPI_Reduce(&num_dd_pts0_local, &num_dd_pts0_global, 1, MPI_INT, MPI_SUM,
      		 Communicator::getCommunicator().realRank(0,this->comm_group_dd), 
      		 Communicator::getCommunicator().getMpiGroup(this->comm_group_dd)); 

      // declare data array for (unclosed) total dd points only at 0 processor
      Real *dd_points0_global;
      if(my_rank_in_DD == 0){ 	
      	UInt global_data_length = local_data_length;
      	dd_points0_global   =(Real *)calloc(num_dd_pts0_global*global_data_length, sizeof(Real)); // (unclosed) total dd points
      	for(UInt i = 0; i < num_dd_pts0_global*global_data_length; ++i)
      	  dd_points0_global[i] = 0.0;
      } 
      
      // declare data list for number of dd nodal points for all the DDD processors
      int *num_dd_pts0_local_list;
      if(my_rank_in_DD == 0)
      	num_dd_pts0_local_list = (int *) calloc( nbDDprocs, sizeof(int) );
	

      // gather the total local data length into the declared data list
      int local_length = num_dd_pts0_local*local_data_length;
      MPI_Gather(&local_length,          1, MPI_INT,
      		 num_dd_pts0_local_list, 1, MPI_INT,
      		 Communicator::getCommunicator().realRank(0,this->comm_group_dd), 
      		 Communicator::getCommunicator().getMpiGroup(this->comm_group_dd));
      

      // declear data array for starting number 
      int *lengths_dd_points_local;
      UInt totlen = 0;
      if(my_rank_in_DD == 0){
      	lengths_dd_points_local = (int *) calloc( nbDDprocs, sizeof(int) );
      	lengths_dd_points_local[0] = 0;
      	totlen += num_dd_pts0_local_list[0];
      	for (UInt i=1; i<nbDDprocs; i++) {
      	  lengths_dd_points_local[i] = lengths_dd_points_local[i-1] + totlen;
      	  totlen = num_dd_pts0_local_list[i];
      	}
      } 

      // gather local dd points to global points
      // inputs: dd_points0_local
      //         local_length 
      //         num_dd_pts0_local_list
      //         lengths_dd_points_local

      MPI_Gatherv(&(dd_points0_local[0]), // local dd points
      		  local_length,           // local length
      		  MPI_DOUBLE,
      		  &(dd_points0_global[0]),// global dd points
      		  num_dd_pts0_local_list, // number of length list
      		  lengths_dd_points_local,// starting number list
      		  MPI_DOUBLE,
      		  Communicator::getCommunicator().realRank(0,this->comm_group_dd),
      		  Communicator::getCommunicator().getMpiGroup(this->comm_group_dd));

      if(my_rank_in_DD == 0){   

      	free(lengths_dd_points_local);
      	lengths_dd_points_local=NULL;

      	free(num_dd_pts0_local_list);
      	num_dd_pts0_local_list=NULL;
        
      	UInt num_pairs_in_infinity = this->domA.getNBpairsInfinite();
      	num_dd_pts0 = num_dd_pts0_global;
      	if(this->close_in_infinity)
      	  num_dd_pts0 += (num_pairs_in_infinity+num_close_loop_in_infinity)*2;

      	dd_points0 = (Real **) calloc(num_dd_pts0, sizeof(Real *)); // (closed) total dd nodal points
      	dd_points0[0] = (Real *) calloc(num_dd_pts0*data_length, sizeof(Real));
      	for(UInt i = 0; i < num_dd_pts0; ++i) {
      	  dd_points0[i] = dd_points0[0] + i*data_length;
      	  for (UInt k = 0; k < data_length; ++k)
      	    dd_points0[i][k] = 0.0;
      	} 

      	close_dislocation_loop(num_dd_pts0,       dd_points0,       data_length,
      			       num_dd_pts0_global,dd_points0_global,local_data_length);
      	find_indices_for_neighbors(num_dd_pts0,dd_points0);
	
      	num_dd_pts = num_dd_pts0; 
      	dd_points = (Real **) calloc(num_dd_pts, sizeof(Real *)); // (closed) coarsened dd nodal points
      	dd_points[0] = (Real *) calloc(num_dd_pts*data_length, sizeof(Real));
      	for(UInt i = 0; i < num_dd_pts; ++i) {
      	  dd_points[i] = dd_points[0] + i*data_length;
      	  for (UInt k = 0; k < data_length; ++k)
      	    dd_points[i][k] = 0.0;
      	}

      	STARTTIMER("coarsening");	
      	if( (coarsen_dd) and (collecting == 0) ){ 
      	  bool coarsen = coarse_dislocation_loop(&num_dd_pts,dd_points,num_dd_pts0,dd_points0);	
      	  if(!coarsen) {
      	    // in case of fail, copy all dd_points0 into dd_points
      	    DUMP("[WARNING] Fail to coarse dislocation loop. Total " <<
      		 num_dd_pts0<< " points",DBG_MESSAGE);
      	    for(UInt i = 0; i < num_dd_pts; ++i) {
      	      for (UInt j=0; j < data_length; ++j){
      		dd_points[i][j] = dd_points0[i][j];
      	      }
      	    }
      	  } else {
	    // in case of success,
      	    DUMP("Coarse_dislocation_loop end. Reduced from "<<
      		 num_dd_pts0<<" points to "<< num_dd_pts <<" points",DBG_MESSAGE);
      	    find_indices_for_neighbors(num_dd_pts,dd_points);
      	  }
      	} else {
      	  // DUMP("[WARNING] Coarse_dislocation_loop is skipped. coarsen_dd: "<< 
      	  //      coarsen_dd <<" collecting: "<< collecting <<" Total " << num_dd_pts0<<" points",DBG_MESSAGE);
      	  for(UInt i = 0; i < num_dd_pts; ++i) {
      	    for (UInt j=0; j < data_length; ++j){
      	      dd_points[i][j] = dd_points0[i][j];
      	    }
      	  }	  
      	}
      	STOPTIMER("coarsening");	
      	ComputeOffsetParallelCurve(num_dd_pts,dd_points);
      	//CorrectIntersetingPoints(num_dd_pts,dd_points);

	if(this->dd_points_out){
	  // closed dd point list as sent to MD (one row per point, data_length columns)
	  std::stringstream fname;
	  fname << this->directory_dd_points << "/dd_points_step" << current_step << ".txt";
	  std::ofstream f(fname.str().c_str());
	  for (UInt i = 0; i < num_dd_pts; ++i){
	    for (UInt k = 0; k < data_length; ++k) f << dd_points[i][k] << "\t";
	    f << std::endl;
	  }
	}

	if(this->is_in_atomic != this->is_in_dd){	
	  UInt mdNBprocs = Communicator::getCommunicator().getNBprocsOnGroup(this->comm_group_atomic);
	  for (UInt i=0; i < mdNBprocs; ++i){
	    int real_rank = Communicator::getCommunicator().realRank(i,this->comm_group_atomic);
	    int my_rank_in_group = Communicator::getCommunicator().groupRank(real_rank,this->comm_group_atomic);
	    Communicator::getCommunicator().send(&num_dd_pts, 1,my_rank_in_group,this->comm_group_atomic,"number of dd points");
	    Communicator::getCommunicator().send(&num_dd_pts0,1,my_rank_in_group,this->comm_group_atomic,"number of dd points0");
	    Communicator::getCommunicator().send(&(dd_points[0][0]), 
						 num_dd_pts0*data_length, 
						 my_rank_in_group, 
						 this->comm_group_atomic,"dd_points (vector)");
	  }
	}
      } 
     
      // BARRIER
      Communicator::getCommunicator().synchronize(this->comm_group_dd);

      if(my_rank_in_DD == 0){   
      	free(dd_points0_global);
      	dd_points0_global = NULL;

	free(dd_points0[0]);
      	free(dd_points0);
      	dd_points0 = NULL;
	
	if(this->is_in_atomic != this->is_in_dd){
	  free(dd_points[0]);
	  free(dd_points);
	  dd_points = NULL;
	}
	
      } else {
	dd_points0_global = NULL;
	num_dd_pts0_local_list = NULL;
	lengths_dd_points_local = NULL;
	dd_points0 = NULL;
	dd_points  = NULL;
      }

      free(dd_points0_local);
      dd_points0_local = NULL;

    }
    if (this->is_in_atomic){

      STARTTIMER("SetPadAtoms");
      SetPadAtoms();
      STOPTIMER("SetPadAtoms");

      Real mdxlen = this->md_xrange0[1] - this->md_xrange0[0];
      Real mdzlen = this->md_zrange0[1] - this->md_zrange0[0];
      
      if(this->is_in_atomic != this->is_in_dd){
	STARTTIMER("ReceiveDDdata");
	Communicator::getCommunicator().receive(&num_dd_pts, 1,0,this->comm_group_dd,"number of dd points");
	Communicator::getCommunicator().receive(&num_dd_pts0,1,0,this->comm_group_dd,"number of dd points0");

	dd_points = (Real **) calloc(num_dd_pts0, sizeof(Real *));
	dd_points[0] = (Real *) calloc(num_dd_pts0*data_length, sizeof(Real));
	for(UInt i = 0; i < num_dd_pts0; ++i) {
	  dd_points[i] = dd_points[0] + i*data_length;
	}

	Communicator::getCommunicator().receive(&(dd_points[0][0]), 
						num_dd_pts0*data_length, 0, 
						this->comm_group_dd,"dd_points (vector)");
	STOPTIMER("ReceiveDDdata");
      }

      std::vector<UInt> indices;
      UInt count_pad_core   = 0; 
      UInt count_pad_around = 0; 
      UInt count_far_field  = 0;
      UInt count_true_disp  = 0;
      UInt skipped_pad_segments = 0;   // (atom, DD segment) pairs without an offset-curve index
      UInt diag_left = 3;              // segment contributions > max_pad_disp printed per call and rank
      auto diagHuge = [&](const char * what, const Real d[3], const Real P[3], const Real A[3], const Real B[3],
			  const Real b[3], const Real n[3]) {
	if (!diag_left) return;
	if (std::isfinite(d[0]) && std::isfinite(d[1]) && std::isfinite(d[2]) &&
	    fabs(d[0]) <= this->max_pad_disp && fabs(d[1]) <= this->max_pad_disp && fabs(d[2]) <= this->max_pad_disp) return;
	--diag_left;
	DUMP("PAD_HUGE " << what << " disp (" << d[0] << "," << d[1] << "," << d[2] << ") atom (" << P[0] << "," << P[1] << "," << P[2]
	     << ") segment A (" << A[0] << "," << A[1] << "," << A[2] << ") B (" << B[0] << "," << B[1] << "," << B[2]
	     << ") b (" << b[0] << "," << b[1] << "," << b[2] << ") n (" << n[0] << "," << n[1] << "," << n[2] << ")", DBG_MESSAGE);
      };

      STARTTIMER("applyDisplacement");
      
      UInt num_dislo = 0;
      std::vector<std::vector<double> > dislocations;
      // Here, we analyze dd_points data to find out 
      // where are the cores and How many cores exist
      if( (this->aniso) || (this->volterra) ){
	for (UInt i=0; i < num_dd_pts; ++i){
	    for (UInt j=0; j < 2; ++j){
	      Real burg[3];
	      burg[0] = dd_points[i][9+11*j]*this->burgMag0;
	      burg[1] = dd_points[i][10+11*j]*this->burgMag0;
	      burg[2] = dd_points[i][11+11*j]*this->burgMag0;	      
	      Real bmag = burg[0]*cos(this->angle_between_b_and_x/180.0*M_PI)+
		          burg[2]*sin(this->angle_between_b_and_x/180.0*M_PI);
	      bmag = roundf(bmag*10.0)/10.0;
	      if(bmag/fabs(bmag)>0) {
		Real idx = dd_points[i][0];
		Real ddx = dd_points[i][2];
		Real ddy = dd_points[i][3];
		Real ddz = dd_points[i][4];

		Real nbi = dd_points[i][5+11*j];
		if( (idx >= 0.0) && (nbi < 0.0) ){
		  num_dislo += 1;
		  std::vector<double> coord_vector;
		  coord_vector.push_back(ddx);
		  coord_vector.push_back(ddy);
		  coord_vector.push_back(ddz);	
		  dislocations.push_back(coord_vector);
		}
	      }
	    }
	}
	DUMP(num_dislo <<" straight dislocations will be imposed",DBG_MESSAGE);
	for (UInt i=0; i < num_dislo; ++i){
	  DUMP("("<<dislocations[i][0]<<", "<< dislocations[i][1]<<", "<<dislocations[i][2]<<")",DBG_MESSAGE);	    
	}
      }
      
      for (RefAtom  at = it.getFirst(); !it.end(); at =  it.getNext()){
	Real disp[] = {at.displacement(0), at.displacement(1), at.displacement(2)};

	Real pos0[] = {at.position0(0), at.position0(1), at.position0(2)};
	Real pos0_pbc[] = {at.position0(0), at.position0(1), at.position0(2)};
	Real pos0_pbc0[]= {at.position0(0), at.position0(1), at.position0(2)};
	
	if (fabs(disp[2]) > mdzlen/2.){
	  Real signZ = disp[2]/fabs(disp[2]);
	  pos0_pbc[2] = pos0[2] + mdzlen*signZ;
	  count_true_disp += 1;
	}

	if (fabs(disp[0]) > mdxlen/2.){
	  Real signX = disp[0]/fabs(disp[0]);
	  pos0_pbc[0] = pos0[0] + mdxlen*signX;
	}

	for (UInt i = 0; i < 3; ++i) {
	  pos0_pbc0[i] = pos0_pbc[i];
	}

	double dislo_disp[]   = {0.0, 0.0, 0.0};
	double barnett_disp[] = {0.0, 0.0, 0.0};
	double temp_disp[] = {0.0, 0.0, 0.0};
	double temp_ratio = 0.0;

	if(this->aniso){

	  double analytic_Disp[] = {0.0, 0.0, 0.0};
	  for(UInt nd = 0; nd < num_dislo; ++nd) {
	    for(UInt pd = 0; pd < 2; ++pd) {
	      if(pd == 0){
		//pos0_pbc[0] = pos0_pbc0[0] - dislocations[nd][0];
		pos0_pbc[1] = pos0_pbc0[1] - dislocations[nd][1];
		pos0_pbc[2] = pos0_pbc0[2] - (dislocations[nd][2]-1.0);
	      } else if(pd == 1){
		//pos0_pbc[0] = pos0_pbc0[0] - dislocations[nd][0];
		pos0_pbc[1] = pos0_pbc0[1] - dislocations[nd][1];
		pos0_pbc[2] = pos0_pbc0[2] - (dislocations[nd][2]+1.0);
	      }

	  
	      double rotation_matrix[] = {0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0};
	      double pos0_pbc_rotate[] = {0.0, 0.0, 0.0};
	      for (UInt i = 0; i < 3; ++i) {
		pos0_pbc_rotate[i] = 0.0;
		for (UInt j = 0; j < 3; ++j) {
		  pos0_pbc_rotate[i] += rotation_matrix[3*i+j]*pos0_pbc[j];
		}
	      }
	      
	      Real b_screw = this->burgMag0*cos(this->angle_between_b_and_x/180.0*M_PI)/2.;
	      Real b_edge  = this->burgMag0*sin(this->angle_between_b_and_x/180.0*M_PI)/2.;
	      
	      double analytic_disp[] = {0.0, 0.0, 0.0};
	      double dispV[] = {0.0, 0.0, 0.0};
	      analytic_disp[0] = computeBeDisplacementAniso(b_edge, pos0_pbc_rotate);
	      analytic_disp[1] = computeNDisplacementAniso(b_edge, pos0_pbc_rotate);
	      analytic_disp[2] = computeLDisplacementAniso(b_screw, pos0_pbc_rotate);
	      
	      for (UInt i = 0; i < 3; ++i) {
		for (UInt j = 0; j < 3; ++j) {
		  analytic_Disp[i] += rotation_matrix[3*j+i] * analytic_disp[j];
		}
	      }
	      for (UInt i = 0; i < 3; ++i)
		analytic_Disp[i] += dispV[i];
	      
	    }
	  }
	  applyDisplacement(at, analytic_Disp);

	} else if (this->volterra) {

	  double analytic_Disp[] = {0.0, 0.0, 0.0};	  

	  for(UInt nd = 0; nd < num_dislo; ++nd) {

	    for(UInt pd = 0; pd < 2; ++pd) {
	      if(pd == 0){
		//pos0_pbc[0] = pos0_pbc0[0] - dislocations[nd][0];
		pos0_pbc[1] = pos0_pbc0[1] - dislocations[nd][1];
		pos0_pbc[2] = pos0_pbc0[2] - (dislocations[nd][2]-1.0);
	      } else if(pd == 1){
		//pos0_pbc[0] = pos0_pbc0[0] - dislocations[nd][0];
		pos0_pbc[1] = pos0_pbc0[1] - dislocations[nd][1];
		pos0_pbc[2] = pos0_pbc0[2] - (dislocations[nd][2]+1.0);
	      }

	      double rotation_matrix[] = {0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0};
	      double pos0_pbc_rotate[] = {0.0, 0.0, 0.0};
	      for (UInt i = 0; i < 3; ++i) {
		pos0_pbc_rotate[i] = 0.0;
		for (UInt j = 0; j < 3; ++j) {
		  pos0_pbc_rotate[i] += rotation_matrix[3*i+j]*pos0_pbc[j];
		}
	      }

	      Real b_screw = this->burgMag0*cos(this->angle_between_b_and_x/180.0*M_PI)/2.;
	      Real b_edge  = this->burgMag0*sin(this->angle_between_b_and_x/180.0*M_PI)/2.;
	      double analytic_disp[] = {0.0, 0.0, 0.0};
	      double dispV[] = {0.0, 0.0, 0.0};
	      analytic_disp[0] = computeBeDisplacement(b_edge, pos0_pbc_rotate);
	      analytic_disp[1] = computeNDisplacement(b_edge,  pos0_pbc_rotate);
	      analytic_disp[2] = computeLDisplacement(b_screw, pos0_pbc_rotate);

	      for (UInt i = 0; i < 3; ++i) {
		for (UInt j = 0; j < 3; ++j) {
		  dispV[i] += rotation_matrix[3*j+i] * analytic_disp[j];
		}
	      }
	      for (UInt i = 0; i < 3; ++i)
		analytic_Disp[i] += dispV[i];
	    }
	  }
	  applyDisplacement(at, analytic_Disp);

	} else {
	  for (UInt i=0; i < num_dd_pts; ++i){
	    UInt index = i;
	    //bool selected = false;
	    double disp_for_segment[] = {0.0, 0.0, 0.0};
	    Real A[] = {dd_points[index][2], dd_points[index][3], dd_points[index][4]};
	    Real pts1[] = {dd_points[index][27], dd_points[index][28], dd_points[index][29]};
	    Real pts2[] = {dd_points[index][30], dd_points[index][31], dd_points[index][32]};	    
	    for (UInt j=0; j < 2; ++j){
	      Real burg[3];
	      burg[0] = dd_points[index][9+11*j]*this->burgMag0;
	      burg[1] = dd_points[index][10+11*j]*this->burgMag0;
	      burg[2] = dd_points[index][11+11*j]*this->burgMag0;	      
	      //Real bmag = sqrt(burg[0]*burg[0] + burg[1]*burg[1] + burg[2]*burg[2]);
	      Real bmag = burg[0]*cos(this->angle_between_b_and_x/180.0*M_PI)+
		          burg[2]*sin(this->angle_between_b_and_x/180.0*M_PI);	      
	      //bmag = roundf(bmag*10.0)/10.0;
	      
	      //if( (bmag/fabs(bmag)>0) && (j == 0) ){
	      if(bmag/fabs(bmag)>0){
		    // if(selected)
		    //   LM_FATAL("double looping(?)");		  
		    //selected = true;
		    Real B[] = {dd_points[index][6+11*j],dd_points[index][7+11*j],dd_points[index][8+11*j]};
		    Real norm[] = {dd_points[index][12+11*j], dd_points[index][13+11*j], dd_points[index][14+11*j]};
		    // the offset-curve index stays -2.222 when the pad line of this segment could not
		    // be built (e.g. a DD node with 3 or more arms, such as a junction at a pinned
		    // Frank-Read end, breaks the 2-arm chain): skip the segment for this step
		    // instead of aborting; counted and reported once per call
		    Real idx_number_real = dd_points[index][15+11*j];
		    if(idx_number_real < 0. || idx_number_real >= (Real) num_dd_pts){
		      ++skipped_pad_segments;
		      continue;
		    }
		    Real Rpl[9];
		    const bool mapped = planeToY(norm, Rpl);
		    UInt slip_case = mapped ? 1 : slipCase(norm[0], norm[1], norm[2], "Barnett pad displacement");

		    ComputeAnalyticDisplacements(disp_for_segment,B,A,burg,pos0_pbc);
		    diagHuge("analytic", disp_for_segment, pos0_pbc, A, B, burg, norm);
		    
		    UInt idx_number = (UInt) idx_number_real;
		    Real pts3[] = {dd_points[idx_number][27], dd_points[idx_number][28], dd_points[idx_number][29]};
		    Real pts4[] = {dd_points[idx_number][30], dd_points[idx_number][31], dd_points[idx_number][32]};
		    bool in_square;
		    if (mapped) {
		      // the plane of this segment is not x or y: test in the frame where it is y
		      Real q1[3], q2[3], q3[3], q4[3], qp[3];
		      rotate3(Rpl, pts1, q1); rotate3(Rpl, pts2, q2); rotate3(Rpl, pts3, q3);
		      rotate3(Rpl, pts4, q4); rotate3(Rpl, pos0_pbc, qp);
		      in_square = PointInSquare(q1,q2,q3,q4,qp,1);
		    } else
		      in_square = PointInSquare(pts1,pts2,pts3,pts4,pos0_pbc,slip_case);
 		    if(in_square){
		          double distance = distance_between_line_and_point3D(pos0_pbc,A,B);
			  if(distance <= this->rmax){
			    bool success (false);
			    success = ComputeTemplateDisplacements(temp_disp,A,B,burg,norm,pos0_pbc);
			    if (success) diagHuge("template", temp_disp, pos0_pbc, A, B, burg, norm);
			    if(!success){
			      barnett_disp[0] += disp_for_segment[0];
			      barnett_disp[1] += disp_for_segment[1];
			      barnett_disp[2] += disp_for_segment[2];			      
			    } else {
			      if(distance/this->rmax <= this->factor){
				++count_pad_core;
				barnett_disp[0] += (temp_disp[0]+disp_for_segment[0]);
				barnett_disp[1] += (temp_disp[1]+disp_for_segment[1]);
				barnett_disp[2] += (temp_disp[2]+disp_for_segment[2]);
			      } else {
				temp_ratio = (this->rmax - distance) / (this->rmax - this->rmax*this->factor);
				++count_pad_around;
				barnett_disp[0] += temp_disp[0]*temp_ratio+disp_for_segment[0];
				barnett_disp[1] += temp_disp[1]*temp_ratio+disp_for_segment[1];
				barnett_disp[2] += temp_disp[2]*temp_ratio+disp_for_segment[2];
			      }
			    }
			  } else {
			    barnett_disp[0] += disp_for_segment[0];
			    barnett_disp[1] += disp_for_segment[1];
			    barnett_disp[2] += disp_for_segment[2];
			    ++count_far_field;
			  } 

		    } else {
		      barnett_disp[0] += disp_for_segment[0];
		      barnett_disp[1] += disp_for_segment[1];
		      barnett_disp[2] += disp_for_segment[2];
		      ++count_far_field;
		    } // if(PointInSquare(pts ... )
	      } //if(bmag/abs(bmag)>0)
	    } //for (UInt j=0; j < num_neigh; ++j){
	  } // for (UInt i=0; i < num_dd_pts;
	  dislo_disp[0] = barnett_disp[0];
	  dislo_disp[1] = barnett_disp[1];
	  dislo_disp[2] = barnett_disp[2];
	  applyDisplacement(at, dislo_disp);
	}
      }

      STOPTIMER("applyDisplacement");
      if (this->bad_pad_disp_count)
	DUMP("pad displacement: " << this->bad_pad_disp_count << " pad atoms kept in place on this MD rank:"
	     << " non-finite or > " << this->max_pad_disp << " A dislocation displacement", DBG_MESSAGE);
      this->bad_pad_disp_count = 0;
      if (skipped_pad_segments &&
	  Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_atomic) == 0)
	DUMP("pad displacement: " << skipped_pad_segments << " (atom, DD segment) pairs skipped on MD rank 0:"
	     << " the pad line of the segment could not be built (DD node with 3+ arms?)", DBG_MESSAGE);
      free(dd_points[0]);
      free(dd_points);
      dd_points = NULL;
      //this->domC.updatePAD();
    } // if(is_in_atomic ...)
    
  } // if(current 

  //for (RefAtom  at = it.getFirst(); !it.end(); at =  it.getNext()){
  IteratorAtoms it0 = this->domC.getContainer().getIterator();
  Geometry* pad = GeometryManager::getManager().getGeometry(pad_geom);
  for (RefAtom  at = it0.getFirst(); !it0.end(); at =  it0.getNext()){
    if(pad->contains(at.position(0),at.position(1),at.position(2))) {
      for (int i=0; i < 3; ++i){

	at.velocity(i) = 0.0;
	at.force(i) = 0.0;
      }
    }
  }

}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
bool CADD_template<DomainDD,DomainMD,Dim>::PointInSquare(Real pts1[], Real pts2[],
							 Real pts3[], Real pts4[],
							 Real pts[],  UInt slip_case)
{
  double area0 = 0.0;
  double area1  = AreaTriangle(pts1,pts3,pts4,slip_case);
  double area2  = AreaTriangle(pts4,pts2,pts1,slip_case);
  double area3  = AreaTriangle(pts1,pts2,pts3,slip_case);
  double area4  = AreaTriangle(pts2,pts3,pts4,slip_case);
  area0 = (fabs(area1)+fabs(area2)+fabs(area3)+fabs(area4))/2.;

  double int_x,int_z;
  if(intersectTwoD(pts1, pts3, pts2, pts4, &int_x, &int_z, slip_case)){
    Real temp[3] = {0.0, 0.0, 0.0};
    for (UInt i=0; i<3; ++i){
      temp[i] = pts2[i];
      pts2[i] = pts1[i];
      pts1[i] = temp[i];
    }
  }

  double tot_area = 0.0;
  double tot_area1 = AreaTriangle(pts,pts1,pts2,slip_case);
  double tot_area2 = AreaTriangle(pts,pts3,pts1,slip_case);
  double tot_area3 = AreaTriangle(pts,pts4,pts3,slip_case);
  double tot_area4 = AreaTriangle(pts,pts2,pts4,slip_case);

  tot_area = fabs(tot_area1)+fabs(tot_area2)+fabs(tot_area3)+fabs(tot_area4);

  if(area0+1.0 < tot_area)
    return false;
  else
    return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
UInt CADD_template<DomainDD,DomainMD,Dim>::slipCase(Real nx, Real ny, Real nz, const char * where)
{
  // Which axis the glide-plane normal of a segment is along: 0 (x), 1 (y), 2 (z).
  // This used to require |n_k| == 1 exactly, which a normal recomputed by ParaDiS after a
  // collision (b x l, normalised) or a zero normal (screw segment) fails -> LM_FATAL
  // (test2 at 18550 / 33850). Tolerate rounding; otherwise warn and use y, the slip
  // plane of all present CADD3D setups (as the pad-displacement code already did).
  const Real tol = 1.0e-3;
  if (fabs(fabs(nx)-1.0) < tol) return 0;
  if (fabs(fabs(ny)-1.0) < tol) return 1;
  if (fabs(fabs(nz)-1.0) < tol) return 2;
  static UInt nwarn = 0;
  if (nwarn < 50) {
    ++nwarn;
    DUMP("[warning] " << where << ": glide-plane normal (" << nx << ", " << ny << ", " << nz
	 << ") is not along x, y or z; using the y plane" << (nwarn == 50 ? " (further warnings suppressed)" : ""),
	 DBG_MESSAGE);
  }
  return 1;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
bool CADD_template<DomainDD,DomainMD,Dim>::planeToY(const Real n[3], Real R[9])
{
  // For a glide-plane normal n not along x or y (a cross-slip plane), the 180-degree
  // rotation about the bisector a of y and +-n: R = 2 a a^T - I, symmetric and its own
  // inverse, R n = +-y. With y = [111] the bisector of two {111} normals is a <100> or
  // <110> axis, both 2-fold axes of the FCC lattice, so R maps the crystal onto itself and
  // the core templates of the y plane apply. Returns false (R unset) for the x and y planes
  // and for a zero normal, which keep the old code path.
  Real ln = sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
  if (ln < 0.5) return false;
  Real nn[3] = {n[0]/ln, n[1]/ln, n[2]/ln};
  const Real tol = 1.0e-3;
  if (fabs(fabs(nn[0])-1.0) < tol || fabs(fabs(nn[1])-1.0) < tol) return false;
  const Real s = (nn[1] >= 0.) ? 1.0 : -1.0;
  Real a[3] = {s*nn[0], s*nn[1] + 1.0, s*nn[2]};
  Real la2 = a[0]*a[0]+a[1]*a[1]+a[2]*a[2];
  for (UInt r = 0; r < 3; ++r)
    for (UInt c = 0; c < 3; ++c)
      R[3*r+c] = 2.0*a[r]*a[c]/la2 - (r == c ? 1.0 : 0.0);
  return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::rotate3(const Real R[9], const Real v[3], Real out[3])
{
  for (UInt r = 0; r < 3; ++r)
    out[r] = R[3*r]*v[0] + R[3*r+1]*v[1] + R[3*r+2]*v[2];
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
bool CADD_template<DomainDD,DomainMD,Dim>::ComputeTemplateDisplacements(Real *tdisp,
									Real current_node[], 
									Real next_node[], 
									Real burger[],
									Real normal[],
									Real pos0[])
{
  {
    // a glide plane other than x or y (cross-slip): the 2-fold crystal rotation R maps the
    // segment onto the y plane, where the core templates were computed; u = R u'. R b is
    // -b for a Burgers vector in both planes: reverse b and the line together (the same
    // dislocation) so that b keeps the sense of ANGLE_BETWEEN_B_AND_X the templates assume.
    Real R[9];
    if (planeToY(normal, R)) {
      Real A2[3], B2[3], b2[3], n2[3], p2[3], u2[3];
      rotate3(R, current_node, A2); rotate3(R, next_node, B2); rotate3(R, burger, b2);
      rotate3(R, normal, n2); rotate3(R, pos0, p2);
      const Real th = this->angle_between_b_and_x/180.0*M_PI;
      bool ok;
      if (b2[0]*cos(th) + b2[2]*sin(th) < 0.) {
	for (UInt k = 0; k < 3; ++k) b2[k] = -b2[k];
	ok = ComputeTemplateDisplacements(u2, B2, A2, b2, n2, p2);
      } else
	ok = ComputeTemplateDisplacements(u2, A2, B2, b2, n2, p2);
      if (ok) rotate3(R, u2, tdisp);
      return ok;
    }
  }
  Real burgers_x = burger[0];  Real burgers_y = burger[1];  Real burgers_z = burger[2];
  Real nx = normal[0];         Real ny = normal[1];         Real nz = normal[2];
  
  UInt slip_case = slipCase(nx, ny, nz, "ComputeTemplateDisplacements");
  if (slip_case == 2)
    LM_FATAL("not developed yet");

  Real ax = current_node[0];   Real ay = current_node[1];   Real az = current_node[2];
  Real bx = next_node[0];      Real by = next_node[1];      Real bz = next_node[2];
  Real lx = bx-ax;             Real ly = by-ay;             Real lz = bz-az;
  
  Real lr = sqrt(lx*lx + ly*ly + lz*lz);
  lx /= lr; ly /= lr; lz /= lr;
  Real dd_line[] = {lx, ly, lz};
  
  Real ref_vec[] = {1.0, 0.0, 0.0};
  if(slip_case == 0)
    ref_vec[0] =-nx;
  if(slip_case == 1)
    ref_vec[0] = ny;
  if(slip_case == 2){
    LM_FATAL("not developed yet");
    // ref_vec[0] = nz;
  }
  
  Real cosn = ref_vec[2]*dd_line[2]+ref_vec[0]*dd_line[0];
  Real sine = ref_vec[2]*dd_line[0]-ref_vec[0]*dd_line[2];
  
  std::vector<Real> Rmat (9, 0.);
  if(slip_case == 0){    
    Rmat[0] = nx;   Rmat[1] = 0.0;  Rmat[2] = 0.0;
    Rmat[3] = 0.0;  Rmat[4] = cosn; Rmat[5] =-sine;
    Rmat[6] = 0.0;  Rmat[7] = sine; Rmat[8] = cosn;
  } else if(slip_case == 1){    
    Rmat[0] = cosn; Rmat[1] = 0.0; Rmat[2] = -sine;
    Rmat[3] = 0.0;  Rmat[4] = ny;  Rmat[5] = 0.0;
    Rmat[6] = sine; Rmat[7] = 0.0; Rmat[8] = cosn;
  } else if(slip_case == 2){
    LM_FATAL("not developed yet");
  }
  
  Real cx = pos0[0];  Real cy = pos0[1];  Real cz = pos0[2];
  //Real cx = pos[0];  Real cy = pos[1];  Real cz = pos[2];

  Real denom = (bx-ax)*(bx-ax) + (by-ay)*(by-ay) + (bz-az)*(bz-az);
  Real nom = (ax-cx)*(bx-ax) + (ay-cy)*(by-ay) + (az-cz)*(bz-az);
  Real t = -1.0*nom/denom;
  Real v[3] = {ax+t*(bx-ax), ay+t*(by-ay), az+t*(bz-az)};
  Real distance_from_dd_core0[3] = {cx-v[0], cy-v[1], cz-v[2]};
  Real burgers_m = sqrt(burgers_x*burgers_x + burgers_y*burgers_y + burgers_z*burgers_z);
  burgers_x/=burgers_m; 
  burgers_y/=burgers_m; 
  burgers_z/=burgers_m;
  // character angle: angle between burgers vector and dislocation line
  Real dangle = fabs(burgers_x*lx+burgers_y*ly+burgers_z*lz); 
  Real dangle_deg = acos(dangle)*180.0/M_PI; // character angle (degree)
  Real distance = fabs(90.0 - dangle_deg);   
  Real cangle = distance + 90.0;             // change in a range between 90 and 180

  if(burgers_m == 0.0)
    LM_FATAL("No found burgers vector for neighbors");
  
  Real template_coords0[3] = {0.0, 0.0, 0.0};
  template_coords0[0] = Rmat[0]*distance_from_dd_core0[0] +
                        Rmat[1]*distance_from_dd_core0[1] +
                        Rmat[2]*distance_from_dd_core0[2];
  
  template_coords0[1] = Rmat[3]*distance_from_dd_core0[0] +
                        Rmat[4]*distance_from_dd_core0[1] +
                        Rmat[5]*distance_from_dd_core0[2];
  
  template_coords0[2] = Rmat[6]*distance_from_dd_core0[0] +
                        Rmat[7]*distance_from_dd_core0[1] +
                        Rmat[8]*distance_from_dd_core0[2];

  Real template_coords[2] = {0.0, 0.0};
  if(slip_case == 0){
    template_coords[0] = template_coords0[2];
    template_coords[1] = template_coords0[0];
  } else if (slip_case == 1){
    template_coords[0] = template_coords0[2];
    template_coords[1] = template_coords0[1];    
  } else if (slip_case == 2){
    LM_FATAL("not developed yet");
    // template_coords[0] = template_coords0[1];
    // template_coords[1] = template_coords0[2];
  }
  
  Real nei_angles[2] = {0.0, 0.0};
  UInt two_indices[2] = {1, 1};
  compute_angle_ratio(cangle, two_indices, nei_angles);

  Real dx[2] = {0.0, 0.0};
  Real dy[2] = {0.0, 0.0};
  Real dz[2] = {0.0, 0.0};

  Real mdxlen = this->md_xrange0[1] - this->md_xrange0[0];
  Real mdylen = this->md_yrange0[1] - this->md_yrange0[0];
  Real mdzlen = this->md_zrange0[1] - this->md_zrange0[0];  

  //loop two neighboring angle templates for interpolation
  for (int j=0; j < 2; ++j) { 
    Real disp_template0[]= {0.0, 0.0, 0.0};
     
    bool found_element = this->core_templates[two_indices[j]]-> 
                               coreDispAtom(template_coords, 
					    disp_template0);
    if(!found_element)
      return false;

    Real tmp_angle = fabs(this->angle_between_b_and_x-cangle);

    // Real disp_mag = sqrt( disp_template0[0]*disp_template0[0] + 
    // 			  disp_template0[1]*disp_template0[1] + 
    // 			  disp_template0[2]*disp_template0[2] );

    if( !std::isfinite(disp_template0[0]) ||
	!std::isfinite(disp_template0[1]) ||
	!std::isfinite(disp_template0[2]) ||
	(fabs(disp_template0[0]) >= mdxlen) ||
	(fabs(disp_template0[1]) >= mdylen) ||
	(fabs(disp_template0[2]) >= mdzlen) ) {
      DUMP("[WARNING] Too large displacements from the core templates: ("<<
	   disp_template0[0]<<", "<<
	   disp_template0[1]<<", "<<
	   disp_template0[2]<<") for atom (" << 
	   pos0[0] <<", " << pos0[1] << ", "  << pos0[2] << ")",DBG_MESSAGE);
      return false;
    }

    dx[j] = disp_template0[2]*cos(tmp_angle/180.0*M_PI)+disp_template0[0]*sin(tmp_angle/180.0*M_PI);
    dy[j] = disp_template0[1];
    dz[j] = disp_template0[0]*cos(tmp_angle/180.0*M_PI)-disp_template0[2]*sin(tmp_angle/180.0*M_PI);
  }
  tdisp[0]=(dx[1]-dx[0])/(nei_angles[1]-nei_angles[0])*(cangle-nei_angles[0])+dx[0];
  tdisp[1]=(dy[1]-dy[0])/(nei_angles[1]-nei_angles[0])*(cangle-nei_angles[0])+dy[0];
  tdisp[2]=(dz[1]-dz[0])/(nei_angles[1]-nei_angles[0])*(cangle-nei_angles[0])+dz[0];
  return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::ComputeAnalyticDisplacements(Real *analytic_disp,Real B[], Real A[], Real burg[], Real pos0[])
{
  // Compute closure point for given AB segment
  Real C[3] = { 0.0, 0.0, 0.0 };
  this->domA.computeClosurePoint(B,A,burg,C);
  
  // Compute point P1, projected point of C on line consisted to A and Ab
  Real P1[3] = { 0.0, 0.0, 0.0 };
  this->domA.computeProjectedPoint(B,C,burg,P1);
  
  // Compute point P2, projected point of C on line consisted to B and Bb
  Real P2[3] = { 0.0, 0.0, 0.0 };
  this->domA.computeProjectedPoint(A,C,burg,P2);
  
  Real dispPointU1[3] = {0.0, 0.0, 0.0};
  this->domA.computeBarnett(P2,B,A,burg,dispPointU1,pos0,this->pois0);
    
  analytic_disp[0] += dispPointU1[0];
  analytic_disp[1] += dispPointU1[1];
  analytic_disp[2] += dispPointU1[2];
  
  Real dispPointU2[3] = {0.0, 0.0, 0.0};
  this->domA.computeBarnett(P1,B,P2,burg,dispPointU2,pos0,this->pois0);
  analytic_disp[0] += dispPointU2[0];
  analytic_disp[1] += dispPointU2[1];
  analytic_disp[2] += dispPointU2[2];
  
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::ComputeOffsetParallelCurve(UInt num_dd_pts,
								      Real **dd_points)
{

  for (UInt i=0; i < num_dd_pts; ++i){
    Real angles[2] = {0.0, 0.0};
    Real count = 2.0;
    Real node_x = dd_points[i][2];
    Real node_y = dd_points[i][3];
    Real node_z = dd_points[i][4];
    Real current_node[3] = {node_x, node_y, node_z};
    UInt slip_case = 3;

    // a glide plane other than x or y (cross-slip): build the offsets in the frame where
    // that plane is the y plane (2-fold crystal rotation R, R = R^-1) and rotate them back
    Real Rpl[9];
    bool mapped = false;
    for (int j = 1; j >= 0 && !mapped; --j) {
      Real nj[3] = {dd_points[i][12+j*11], dd_points[i][13+j*11], dd_points[i][14+j*11]};
      mapped = planeToY(nj, Rpl);
    }
    if (mapped) {
      Real c[3]; rotate3(Rpl, current_node, c);
      node_x = c[0]; node_y = c[1]; node_z = c[2];
    }

    for (UInt j=0; j < 2; ++j){
      Real next_x = dd_points[i][6+j*11];
      Real next_y = dd_points[i][7+j*11];
      Real next_z = dd_points[i][8+j*11];

      Real next_nx= dd_points[i][12+j*11];
      Real next_ny= dd_points[i][13+j*11];
      Real next_nz= dd_points[i][14+j*11];
      
      Real angle_between_neighbor = 0.0;
      
      if (mapped) {
	Real q[3] = {next_x, next_y, next_z}, r[3];
	rotate3(Rpl, q, r);
	next_x = r[0]; next_y = r[1]; next_z = r[2];
	slip_case = 1;
      } else
	slip_case = slipCase(next_nx, next_ny, next_nz, "ComputeOffsetParallelCurve");
      if (slip_case == 0)
	angle_between_neighbor = atan2(next_y-node_y, next_z-node_z);
      else if (slip_case == 1)
	angle_between_neighbor = atan2(next_z-node_z, next_x-node_x);
      else
	angle_between_neighbor = atan2(next_x-node_x, next_y-node_y);
	  
      angles[j] = angle_between_neighbor;
    }

    Real avgangle = (angles[0]+angles[1])/count;
    // if(fabs(count-1.0)<1e-2)
    //   avgangle += M_PI/2.;
      
    Real dX1[3] = {0.0, 0.0, 0.0};
    Real dX2[3] = {0.0, 0.0, 0.0};
    computeOffset(current_node,avgangle,dX1,dX2,slip_case);

    if(count != 0.0){
      if( isnan(dX1[0])||isnan(dX1[1])||isnan(dX1[2])||
	  isnan(dX2[0])||isnan(dX2[1])||isnan(dX2[2]) )
	LM_FATAL("wrong dX1 and dX2");
    }

    angles[0] = radian2degree(angles[0]);
    angles[1] = radian2degree(angles[1]);
    avgangle = (angles[0] + angles[1])/count;
    findCorrectOffsets(avgangle,dX1,dX2,slip_case);
    if (mapped) {
      Real r1[3], r2[3];
      rotate3(Rpl, dX1, r1); rotate3(Rpl, dX2, r2);
      for (UInt k = 0; k < 3; ++k) { dX1[k] = r1[k]; dX2[k] = r2[k]; }
      node_x = current_node[0]; node_y = current_node[1]; node_z = current_node[2];
    }

    dd_points[i][27] = node_x + dX1[0];
    dd_points[i][28] = node_y + dX1[1];
    dd_points[i][29] = node_z + dX1[2];
    dd_points[i][30] = node_x + dX2[0];
    dd_points[i][31] = node_y + dX2[1];
    dd_points[i][32] = node_z + dX2[2];      

  }
  return;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::computeOffset(Real *current_node,
							 Real ang,
							 Real *dX1,
							 Real *dX2,
							 UInt slip_case)
{
  Real rmax = this->rmax;
  Real slope = tan(ang);

  Real val1 = sqrt(rmax*rmax / (1.0+slope*slope));
  Real val2 = sqrt(rmax*rmax - rmax*rmax / (1.0+slope*slope));
  Real val3 =-sqrt(rmax*rmax / (1.0+slope*slope));
  Real val4 =-sqrt(rmax*rmax - rmax*rmax / (1.0+slope*slope));
    
  if(slip_case == 0){
    dX1[0] = 0.0;
    dX1[1] = val1;
    dX1[2] = val2;
    dX2[0] = 0.0;
    dX2[1] = val3;
    dX2[2] = val4;
  } else if(slip_case == 1){
    dX1[0] = val1;
    dX1[1] = 0.0;
    dX1[2] = val2;
    dX2[0] = val3;
    dX2[1] = 0.0;
    dX2[2] = val4;
  } else if(slip_case == 2){
    dX1[0] = val1;
    dX1[1] = val2;
    dX1[2] = 0.0;
    dX2[0] = val3;
    dX2[1] = val4;
    dX2[2] = 0.0;
  } else 
    LM_FATAL("cannot define angle with neighbor");    
  return;
}

/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::findCorrectOffsets(Real ang,
							      Real *dX1,
							      Real *dX2,
							      UInt slip_case)
{
  Real dev = 1e+5;
  Real saved_i = 1.0;
  Real saved_k = 1.0;

  for (int i=-1; i<3; ){
    for (int k=-1; k<3; ){
      Real tmp = -1.0;
      if(slip_case == 0)
	tmp = fabs(radian2degree(atan2(dX2[1]*(Real)i,dX2[2]*(Real)k))-ang);
      else if(slip_case == 1)
	tmp = fabs(radian2degree(atan2(dX2[2]*(Real)i,dX2[0]*(Real)k))-ang);
      else if(slip_case == 2)
	tmp = fabs(radian2degree(atan2(dX2[0]*(Real)i,dX2[1]*(Real)k))-ang);
      else 
	LM_FATAL("unknown slip_case");

      if(tmp<dev){
	dev = tmp;
	saved_i = (Real) i;
	saved_k = (Real) k;
      }
      k+=2;
    }
    i+=2;
  }

  if(slip_case == 0){
    dX1[0] = dX1[0];
    dX1[1] = dX1[1]*saved_i;
    dX1[2] = dX1[2]*saved_k;
    
    dX2[0] = dX2[0];
    dX2[1] = dX2[1]*saved_i;
    dX2[2] = dX2[2]*saved_k;
  }
  else if (slip_case == 1) {
    dX1[0] = dX1[0]*saved_k;
    dX1[1] = dX1[1];
    dX1[2] = dX1[2]*saved_i;
    
    dX2[0] = dX2[0]*saved_k;
    dX2[1] = dX2[1];
    dX2[2] = dX2[2]*saved_i;
  } else if (slip_case == 2){
    dX1[0] = dX1[0]*saved_i;
    dX1[1] = dX1[1]*saved_k;
    dX1[2] = dX1[2];
    
    dX2[0] = dX2[0]*saved_i;
    dX2[1] = dX2[1]*saved_k;
    dX2[2] = dX2[2];
  } 

  return;
}
/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::compute_angle_ratio(Real angle, 
							       UInt *two_indices, 
							       Real *two_angles)
{
  // to enforce the specific core template
  // if(this->use_specific_template) {
  //   angle = this->specific_template_angle;
  // } else {
    if(angle < 90.0){
      angle = 180.0-angle;
    }
    else if ((180.0<angle) && (angle<=270.0)){
      angle = 360.0-angle;
    }
    else if ((270.0<angle) && (angle<=360.0)){
      angle = angle-180.0;
    }
  // }

  for (UInt j=0; j < this->num_templates-1; ++j){
    two_angles[0] = this->core_templates[j]->get_theta();
    two_angles[1] = this->core_templates[j+1]->get_theta();
    two_indices[0] = j;
    two_indices[1] = j+1;
    if((angle-two_angles[0])*(angle-two_angles[1])<=0.0){
      break;}
  }
  return;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
bool CADD_template<DomainDD,DomainMD,Dim>::in_side_ellipse(double pos[], double rmax, double rmin, double *factor)
{
  double eq = ( (pos[0]/rmax)*(pos[0]/rmax)+(pos[1]/rmin)*(pos[1]/rmin) );
  double val = 1.0 - eq;
  if(val >= 0.0){
    *factor = sqrt(eq);
    return true;
  }
  else{
    *factor = sqrt(eq);
    return false;
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
bool CADD_template<DomainDD,DomainMD,Dim>::is_it_infinite_connection(UInt index0, UInt *index0_infinite)
{
  
  int int_index0_infinite;
  bool found = this->domA.getPairedIndex(index0, &int_index0_infinite);
  if(found){
    *index0_infinite = (UInt) int_index0_infinite;
    return true;
  }else
    return false;
}

/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::shear_strain(RefAtom at,Real disp[])
{
  Real eps_yx = this->shear_stresses[1]/this->mu0;
  Real eps_yz = this->shear_stresses[3]/this->mu0;

  Real eps_xy = this->shear_stresses[0]/this->mu0;
  Real eps_zy = this->shear_stresses[2]/this->mu0;

  disp[0] = eps_yx*at.position0(1);
  disp[1] = eps_xy*at.position0(0) + eps_zy*at.position0(2);
  disp[2] = eps_yz*at.position0(1) + this->shear_stress_xz/this->mu0*at.position0(0);
}

/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::tilt_strain(RefAtom at,Real disp[])
{
  //  Real LX = this->md_box_lengths[0];
  Real LY = this->md_box_lengths[1];
  Real LZ = this->md_box_lengths[2];

  // Real LY = fabs(this->md_yrange[1]) + fabs(this->md_yrange[0]);
  // Real LZ = fabs(this->md_zrange[1]) + fabs(this->md_zrange[0]);
    
  Real eps_xy = this->tilt_stresses[0]/this->mu0;
  Real eps_xz = this->tilt_stresses[1]/this->mu0;
  Real eps_yz = this->tilt_stresses[2]/this->mu0;

  disp[0] = -1.0*eps_xy*(at.position0(1) + LY/2.0) - 1.0*eps_xz*(at.position0(2) + LZ/2.0);
  //disp[1] = -1.0*eps_yz*(at.position0(2) + LZ/2.0); // full dislocation
  disp[1] = -1.0*eps_yz*(at.position0(2) + LZ/2.0); // half dislocation
  disp[2] = 0.0;
}

/* -------------------------------------------------------------------------- */
inline void template_disp(Real a[], Real b[], Real c[], 
			  Real Su[], Real SxInv[], Real atom_coords[], Real disp[]){
  UInt index[3][3] = {{0,1,2},{3,4,5},{6,7,8}};
  for (UInt i = 0; i < 3; ++i) {
    disp[i]=0.0;
    for (UInt j = 0; j < 3; ++j) {
      for (UInt k = 0; k < 3; ++k) {
	disp[i] += Su[index[i][j]] * SxInv[index[j][k]] * atom_coords[k];
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
template <typename RefAtom, typename IteratorAtoms,bool use_template>
bool TwoDTemplate<RefAtom, IteratorAtoms, use_template>::coreDispAtom(double pos_core[], 
								      double disp[]){
  int elem_num = findElement(pos_core);  
  if(elem_num != -1){
    double atom_coord[] = {1.0, pos_core[0], pos_core[1]};
    template_disp(this->coords[this->connectivity[elem_num][0]],
		  this->coords[this->connectivity[elem_num][1]],
		  this->coords[this->connectivity[elem_num][2]],
		  this->shape[elem_num],
		  this->x_l_transition[elem_num],
		  atom_coord, disp);  
  }
  else{
    return false;
  }
  return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::close_dislocation_loop(UInt num_dd_pts, 
								  Real **dd_points,
								  UInt data_length,
								  UInt num_dd_pts_global,
								  Real *dd_points_global,
								  UInt global_data_length){

  bool added_point_in_infinity(false);
  UInt count=0;   double idx_real = 0.0;
  UInt num_neigh = 0;  Real nbr_idx = 0.0;
  double nbr_x,nbr_y,nbr_z;
  double nbr_x_infinite = 0.0;
  double nbr_y_infinite = 0.0;
  double nbr_z_infinite = 0.0;
  double crr_x,crr_y,crr_z;
  double bx,by,bz;
  double nx,ny,nz;
  //double maxdist = this->domA.getMaxSeg();
  double maxdist = (this->dd_xrange[1] - this->dd_xrange[0])*0.5;
  UInt count2=0;
  
  for (UInt i = 0; i<num_dd_pts_global; ++i){
    if(count >= num_dd_pts)
      LM_FATAL("considered dd_points ("<<count<<
	       ") are more than allocated memory size ("<< num_dd_pts <<")");
    
    for(UInt j = 0; j < data_length; ++j) {
      dd_points[count][j] = 0.0;
    }

    
    idx_real = dd_points_global[count2];
    num_neigh = (UInt) dd_points_global[count2+1];

    crr_x = dd_points_global[count2+2];
    crr_y = dd_points_global[count2+3];
    crr_z = dd_points_global[count2+4];
    
    dd_points[count][0] = idx_real;
    dd_points[count][1] = (Real) num_neigh;
    dd_points[count][2] = crr_x;
    dd_points[count][3] = crr_y;
    dd_points[count][4] = crr_z;
    
    for (unsigned int n = 0; n < num_neigh; ++n){
      nbr_idx = dd_points_global[count2+6+n*10];
      nbr_x = dd_points_global[count2+7+n*10];
      nbr_y = dd_points_global[count2+8+n*10];
      nbr_z = dd_points_global[count2+9+n*10];
      
      bx = dd_points_global[count2+10+n*10];
      by = dd_points_global[count2+11+n*10];
      bz = dd_points_global[count2+12+n*10];

      nx = dd_points_global[count2+13+n*10];
      ny = dd_points_global[count2+14+n*10];
      nz = dd_points_global[count2+15+n*10];

      double dist = sqrt((nbr_x-crr_x)*(nbr_x-crr_x)+
			 (nbr_y-crr_y)*(nbr_y-crr_y)+
      			 (nbr_z-crr_z)*(nbr_z-crr_z));

      UInt nbr_idx0_infinite = 0;
      Real nbr_idx_infinite_real = 0.0;
      
      bool found (false);
      UInt idx0 = (UInt) dd_points_global[count2+5];
      
      if( (this->close_in_infinity) && 
	  (is_it_infinite_connection(idx0, &nbr_idx0_infinite)) && 
	  (num_neigh == 1) ){
	// connectivity over an infinity boundary for single neighbors nodes: frank-read sources

	UInt count3 = 0;
	for (UInt j = 0; j<num_dd_pts_global; ++j){  
	  UInt tmp = (UInt) dd_points_global[count3+5];
	  UInt nbnbr = (UInt) dd_points_global[count3+1];
	  if(((tmp-nbr_idx0_infinite) < 1e-2) && (nbnbr == 1)){
	    nbr_idx_infinite_real = dd_points_global[count3];
	    nbr_x_infinite = dd_points_global[count3+2];
	    nbr_y_infinite = dd_points_global[count3+3];
	    nbr_z_infinite = dd_points_global[count3+4];
	    found = true;
	  }
	  count3 += global_data_length;
	}
	
	if(!found)
	  LM_FATAL("not found a node infinitely connected for idx0 "<<idx0);

	DUMP("infinity points are considered between "<<
	     idx0<<" ("<<crr_x<<", "<<crr_y<<", "<<crr_z<<") and "<<
	     nbr_idx0_infinite<<" ("<<nbr_x_infinite<<", "<<nbr_y_infinite<<", "<<nbr_z_infinite<<") in ("<<
	     this->close_direction[0]<<", "<<this->close_direction[1]<<", "<<this->close_direction[2]<<") direction",DBG_MESSAGE);
	
	dd_points[count][1] = 2.0;

	dd_points[count][5] = nbr_idx;
	dd_points[count][6] = nbr_x;
	dd_points[count][7] = nbr_y;
	dd_points[count][8] = nbr_z;
	dd_points[count][9] = bx;
	dd_points[count][10]= by;
	dd_points[count][11]= bz;
	dd_points[count][12]= nx;
	dd_points[count][13]= ny;
	dd_points[count][14]= nz;
	
	// it should be defined correctly in computeoffset
	dd_points[count][15]=-2.222;

	dd_points[count][16] = -1.0*idx_real-10000.0;
	dd_points[count][17] = crr_x + this->close_direction[0]*1E+3;
	dd_points[count][18] = crr_y + this->close_direction[1]*1E+3;
	dd_points[count][19] = crr_z + this->close_direction[2]*1E+3;
	dd_points[count][20] =-1.0*bx;
	dd_points[count][21] =-1.0*by;
	dd_points[count][22] =-1.0*bz;
	dd_points[count][23] = nx;
	dd_points[count][24] = ny;
	dd_points[count][25] = nz;	

	// it should be defined correctly in computeoffset
	dd_points[count][26] = -2.222;

	dd_points[count+1][0] = -1.0*idx_real-10000.0;;
	dd_points[count+1][1] =  2.0;
	dd_points[count+1][2] = crr_x + this->close_direction[0]*1E+3;
	dd_points[count+1][3] = crr_y + this->close_direction[1]*1E+3;
	dd_points[count+1][4] = crr_z + this->close_direction[2]*1E+3;

	dd_points[count+1][5] = idx_real;
	dd_points[count+1][6] = crr_x;
	dd_points[count+1][7] = crr_y;
	dd_points[count+1][8] = crr_z;
	dd_points[count+1][9] = bx;
	dd_points[count+1][10]= by;
	dd_points[count+1][11]= bz;
	dd_points[count+1][12]= nx;
	dd_points[count+1][13]= ny;
	dd_points[count+1][14]= nz;	
	
	dd_points[count+1][15]=-2.222;
	
	dd_points[count+1][16] = -1.0*nbr_idx_infinite_real-10000.0;;
	dd_points[count+1][17] = nbr_x_infinite + this->close_direction[0]*1E+3;
	dd_points[count+1][18] = nbr_y_infinite + this->close_direction[1]*1E+3;
	dd_points[count+1][19] = nbr_z_infinite + this->close_direction[2]*1E+3;
	dd_points[count+1][20] = -1.0*bx;
	dd_points[count+1][21] = -1.0*by;
	dd_points[count+1][22] = -1.0*bz;
	dd_points[count+1][23] = nx;
	dd_points[count+1][24] = ny;
	dd_points[count+1][25] = nz;	
	
	dd_points[count+1][26]=-2.222;
	
	added_point_in_infinity = true;

	//      } else if ((close_in_infinity) && (num_neigh == 2) && (dist > 5.0*maxdist)) {
      } else if ((close_in_infinity) && (num_neigh == 2) && (dist > maxdist/3.*2.)) {
	// connectivity over an infinity boundary for double neighbors nodes: straight dislocation
	dd_points[count][5+n*11] = -1.0*dd_points[count][0]-10000.0;
	dd_points[count][6+n*11] = crr_x + this->close_direction[0]*1E+3;
	dd_points[count][7+n*11] = crr_y + this->close_direction[1]*1E+3;
	dd_points[count][8+n*11] = crr_z + this->close_direction[2]*1E+3;
	dd_points[count][9+n*11] = bx;
	dd_points[count][10+n*11]= by;
	dd_points[count][11+n*11]= bz;
	dd_points[count][12+n*11]= nx;
	dd_points[count][13+n*11]= ny;
	dd_points[count][14+n*11]= nz;

	// it should be defined correctly in computeoffset
	dd_points[count][15+n*8] = -2.222;

	dd_points[count+1][0] = -1.0*dd_points[count][0]-10000.0;
	dd_points[count+1][1] =  2.0;
	dd_points[count+1][2] = crr_x + this->close_direction[0]*1E+3;
	dd_points[count+1][3] = crr_y + this->close_direction[1]*1E+3;
	dd_points[count+1][4] = crr_z + this->close_direction[2]*1E+3;

	dd_points[count+1][5] = dd_points[count][0];
	dd_points[count+1][6] = crr_x;
	dd_points[count+1][7] = crr_y;
	dd_points[count+1][8] = crr_z;
	dd_points[count+1][9] = -1.0*bx;
	dd_points[count+1][10] = -1.0*by;
	dd_points[count+1][11] = -1.0*bz;
	dd_points[count+1][12] = nx;
	dd_points[count+1][13] = ny;
	dd_points[count+1][14] = nz;

	// it should be defined correctly in computeoffset
	dd_points[count+1][15] = -2.222;

	dd_points[count+1][16] = -1.0*nbr_idx-10000.0;
	dd_points[count+1][17] = nbr_x + this->close_direction[0]*1E+3;
	dd_points[count+1][18] = nbr_y + this->close_direction[1]*1E+3;
	dd_points[count+1][19] = nbr_z + this->close_direction[2]*1E+3;
	dd_points[count+1][20] = bx;
	dd_points[count+1][21] = by;
	dd_points[count+1][22] = bz;
	dd_points[count+1][23] = nx;
	dd_points[count+1][24] = ny;
	dd_points[count+1][25] = nz;

	//it should be defined correctly in computeoffset
	dd_points[count+1][26] = -2.222;
	
	DUMP("Implicit infinity connection between "<<idx0<<" ("<< 
	     dd_points[count][2]<<", "<< 
	     dd_points[count][3]<<", "<< 
	     dd_points[count][4]<<") and "<<dd_points[count+1][5]<<" ("<<
	     nbr_x<<", "<<
	     nbr_y<<", "<<
	     nbr_z<<").",DBG_MESSAGE);

	added_point_in_infinity = true;

      } else if (num_neigh == 1) {
	//	&& (this->detect_partial)) {
	// straight connection between two single neighbor node: partial detection
	dd_points[count][5] = nbr_idx;
	dd_points[count][6] = nbr_x;
	dd_points[count][7] = nbr_y;
	dd_points[count][8] = nbr_z;
	dd_points[count][9] = bx;
	dd_points[count][10]= by;
	dd_points[count][11]= bz;
	dd_points[count][12]= nx;
	dd_points[count][13]= ny;
	dd_points[count][14]= nz;	

	//it should be defined correctly in computeoffset
	dd_points[count][15] = -2.222;

	Real temp_val = 1e+4;
	//IteratorDDNodes nodes_loop3 = this->domA.getContainerNodes().getIterator();
	// Real tmpx,tmpy,tmpz;

	UInt count3 = 0;
	for (UInt j = 0; j<num_dd_pts_global; ++j){
	  UInt num_neigh0 = (UInt) dd_points_global[count3+1];
	  Real dist0 = sqrt( (dd_points_global[count3+2]-crr_x)*(dd_points_global[count3+2]-crr_x) + 
			     (dd_points_global[count3+3]-crr_y)*(dd_points_global[count3+3]-crr_y) + 
			     (dd_points_global[count3+4]-crr_z)*(dd_points_global[count3+4]-crr_z));

	  if( (num_neigh0 == 1) && // has to be terminated in MD domain
	      (0.1<dist0) &&       // avoid self selection
	      (dist0<temp_val) &&  // find the node minimum distance
	      (fabs(dd_points_global[count3+3]-crr_y)<1.0) ){ // avoid chosing the node in different slip plane
	    temp_val = dist;
	    dd_points[count][16] = (Real) dd_points_global[count3];
	    dd_points[count][17] = dd_points_global[count3+2];
	    dd_points[count][18] = dd_points_global[count3+3];
	    dd_points[count][19] = dd_points_global[count3+4];

	    DUMP("Straight connection between the two fixed DD nodes "<<
		 "("<<dd_points[count][2]<<", "<<dd_points[count][3]<< ", "<< dd_points[count][4]<<") and "<<
		 "("<<dd_points_global[count3+2]<<", "<<dd_points_global[count3+3]<<", "<<dd_points_global[count3+4]<<").",DBG_MESSAGE);
	  }
	  count3 += global_data_length;
	}
	

       	// DUMP("Partial connection between "<<
	//      "("<<dd_points[count][2]<<", "<<dd_points[count][3]<< ", "<< dd_points[count][4]<<") and "<<
	//      "("<<tmpx<<", "<<tmpy<<", "<<tmpz<<").",DBG_MESSAGE);
	
	dd_points[count][1]  = 2.0;
	dd_points[count][20] = -1.0*dd_points[count][9];
	dd_points[count][21] = -1.0*dd_points[count][10];
	dd_points[count][22] = -1.0*dd_points[count][11];
	dd_points[count][23] = dd_points[count][12];
	dd_points[count][24] = dd_points[count][13];
	dd_points[count][25] = dd_points[count][14];
	
	//it should be defined correctly in computeoffset
	dd_points[count][26] = -2.222;

      } else {
	// normal connection
	dd_points[count][5+n*11] = nbr_idx;
	dd_points[count][6+n*11] = nbr_x;
	dd_points[count][7+n*11] = nbr_y;
	dd_points[count][8+n*11] = nbr_z;
	dd_points[count][9+n*11] = bx;
	dd_points[count][10+n*11]= by;
	dd_points[count][11+n*11]= bz;
	dd_points[count][12+n*11]= nx;
	dd_points[count][13+n*11]= ny;
	dd_points[count][14+n*11]= nz;	

	// it should be defined correctly in computeoffset
	dd_points[count][15+n*11] = -2.222;
      }
    }
    if(added_point_in_infinity){
      count += 2;
      added_point_in_infinity = false;
    } else {
      count += 1;
    }
    count2 += global_data_length;
  }
  return;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
  UInt CADD_template<DomainDD,DomainMD,Dim>::CollectingLocalDDpoints(double *dd_points0_local, 
								     int num_dd_pts0_local,
								     int local_data_length){
  int  count = 0;
  IteratorDDNodes DDnodes = this->domA.getContainerNodes().getIterator();
  //UInt num_dd_pts0_local = this->domA.getNBNodes();
  bool problem_in_neigh = false;

  for (RefDDNode node = DDnodes.getFirst(); !DDnodes.end(); node = DDnodes.getNext()){
    double idx;
    idx = (double) node.getIndex();
    
    double idx0;
    idx0 = (double) node.getIndex0();
    
    int num_neigh = node.getNbrOfNeighs();
    
    double crr_x = roundf(node.position(0)*10.0)/10.0;
    double crr_y = roundf(node.position(1)*10.0)/10.0;
    double crr_z = roundf(node.position(2)*10.0)/10.0;
    if(num_neigh >= 3){
      DUMP("[collectingLocalDDpoints] problem in DD node idx"<<idx<<
	   " ("<<crr_x<<", "<<crr_y<<", "<<crr_z<<"): number of neighbors " << num_neigh,DBG_MESSAGE);
      num_neigh =2 ;
      problem_in_neigh = true;
    }
    dd_points0_local[count] = idx;
    dd_points0_local[count+1] = (double) num_neigh;
    dd_points0_local[count+2] = crr_x;
    dd_points0_local[count+3] = crr_y;
    dd_points0_local[count+4] = crr_z;
    
    dd_points0_local[count+5] = (double) idx0;
    
    for (int n = 0; n < num_neigh; ++n){
      double nbr_idx;
      nbr_idx= (double) node.getNeighborNodeIndex(n);
      
      double nbr_x = roundf(node.getNeighborNodeCoord(n,0)*10.0)/10.0;
      double nbr_y = roundf(node.getNeighborNodeCoord(n,1)*10.0)/10.0;
      double nbr_z = roundf(node.getNeighborNodeCoord(n,2)*10.0)/10.0;
      
      double bx = node.burgersVectorX(n);
      double by = node.burgersVectorY(n);
      double bz = node.burgersVectorZ(n);
      
      double nx = node.normalVectorX(n);
      double ny = node.normalVectorY(n);
      double nz = node.normalVectorZ(n);
      
      dd_points0_local[count+6+n*10] = nbr_idx;
      dd_points0_local[count+7+n*10] = nbr_x;
      dd_points0_local[count+8+n*10] = nbr_y;
      dd_points0_local[count+9+n*10] = nbr_z;
      dd_points0_local[count+10+n*10]= bx;
      dd_points0_local[count+11+n*10]= by;
      dd_points0_local[count+12+n*10]= bz;
      dd_points0_local[count+13+n*10]= nx;
      dd_points0_local[count+14+n*10]= ny;
      dd_points0_local[count+15+n*10]= nz;
      
    }
    count += local_data_length;
  }
  
  if(this->dd_points_out){
    
    UInt my_rank_in_DD = Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_dd);    
    std::stringstream fname0;
    fname0 << this->directory_dd_points << "/local_dd_points0_step"<< current_step << ".txt.proc"<<my_rank_in_DD;
    std::ofstream myfile0;
    for (int i=0; i<num_dd_pts0_local*local_data_length; ++i){
      if (!myfile0.is_open()){
	myfile0.open(fname0.str().c_str());
      }
      myfile0 << dd_points0_local[i] << "\t";
      if(i%local_data_length == 0)
	myfile0 << std::endl;
	
    }
    myfile0.close();
  }	
  if(problem_in_neigh)
    return 1;
  else
    return 0;
}


/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
bool CADD_template<DomainDD,DomainMD,Dim>::coarse_dislocation_loop(UInt *num_dd_pts, 
								   Real **dd_points,
								   UInt num_dd_pts0, 
								   Real **dd_points0){
  std::vector<UInt> indices;
  UInt master_count = 0;
  Real burg[] = {0.0, 0.0, 0.0};
  Real norm[] = {0.0, 0.0, 0.0};  
  Real ci = 0.;
  Real cp[] = {0.0, 0.0, 0.0};

  for (UInt i = 0; i < num_dd_pts0; ++i){
    if( !(std::find(indices.begin(), indices.end(), i)!=indices.end()) ){

      UInt count = 0;
      Real ci0 = dd_points0[i][0];
      Real cp0[] = {dd_points0[i][2], dd_points0[i][3], dd_points0[i][4]};

      if(master_count >= num_dd_pts0){
	DUMP("[coarse_dislocation_loop] exit 1",DBG_MESSAGE);
	return false;
      }

      dd_points[master_count][0] = ci0;    // idx
      dd_points[master_count][1] = 2.0;   // #nbr
      dd_points[master_count][2] = cp0[0]; // x-coord
      dd_points[master_count][3] = cp0[1]; // y-coord
      dd_points[master_count][4] = cp0[2]; // z-coord
      
      master_count += 1;
      count += 1;

      ci = ci0;
      cp[0] = cp0[0];
      cp[1] = cp0[1];
      cp[2] = cp0[2];
      
      indices.push_back(i);

      bool loop_start (true);
      bool not_finish (true);

      while(not_finish){
	if (!loop_start) {
	  if(is_it_closed(cp,cp0,ci,ci0)){
	    not_finish = false;

	    if(master_count-1 >= num_dd_pts0){
	      DUMP("[coarse_dislocation_loop] exit 2",DBG_MESSAGE);
	      return false;
	    }

	    dd_points[master_count-1][5] = ci0; // idx-nbr1
	    dd_points[master_count-1][6] = cp0[0]; // x-coord-nbr1
	    dd_points[master_count-1][7] = cp0[1]; // y-coord-nbr1
	    dd_points[master_count-1][8] = cp0[2]; // z-coord-nbr1
	    dd_points[master_count-1][9] = burg[0]; // bx-nbr1
	    dd_points[master_count-1][10]= burg[1]; // by-nbr1
	    dd_points[master_count-1][11]= burg[2]; // bz-nbr1
	    dd_points[master_count-1][12]= norm[0]; // bx-nbr1
	    dd_points[master_count-1][13]= norm[1]; // by-nbr1
	    dd_points[master_count-1][14]= norm[2]; // bz-nbr1	    
	    dd_points[master_count-1][15]=-2.222;

	    dd_points[master_count-count][16] = dd_points[master_count-1][0]; // idx-nbr2
	    dd_points[master_count-count][17] = dd_points[master_count-1][2]; // x-coord-nbr2
	    dd_points[master_count-count][18] = dd_points[master_count-1][3]; // y-coord-nbr2
	    dd_points[master_count-count][19] = dd_points[master_count-1][4]; // z-coord-nbr2
	    dd_points[master_count-count][20] = -1.0*burg[0]; // bx-nbr2
	    dd_points[master_count-count][21] = -1.0*burg[1]; // by-nbr2
	    dd_points[master_count-count][22] = -1.0*burg[2]; // bz-nbr2
	    dd_points[master_count-count][23] = norm[0]; // bx-nbr2
	    dd_points[master_count-count][24] = norm[1]; // by-nbr2
	    dd_points[master_count-count][25] = norm[2]; // bz-nbr2	    
	    dd_points[master_count-count][26]=-2.222;	    
	    
	    count = 0;
	    break;

	  }
	}
	UInt count_inside = 0;
	bool straight (true);

	while(straight){
	  Real n1[] = {dd_points0[i][6], dd_points0[i][7], dd_points0[i][8]};
	  Real b1mag = dd_points0[i][9]*cos(this->angle_between_b_and_x/180.0*M_PI) + 
	               dd_points0[i][11]*sin(this->angle_between_b_and_x/180.0*M_PI);
	  Real n1idx_real = dd_points0[i][15];
	  UInt n1idx = (UInt) n1idx_real;

	  Real n2[] = {dd_points0[i][17], dd_points0[i][18], dd_points0[i][19]};
	  Real b2mag = dd_points0[i][20]*cos(this->angle_between_b_and_x/180.0*M_PI) + 
	               dd_points0[i][22]*sin(this->angle_between_b_and_x/180.0*M_PI);
	  Real n2idx_real = dd_points0[i][26];
	  UInt n2idx = (UInt) n2idx_real;

	  UInt saved_i = i;
	  UInt tmp = find_one_direction(n1,n2,b1mag,b2mag,n1idx,n2idx,&i);
	  if((tmp == 0) && (master_count == 1)){
	    burg[0] = 1.0*dd_points0[saved_i][9];
	    burg[1] = 1.0*dd_points0[saved_i][10];
	    burg[2] = 1.0*dd_points0[saved_i][11];
	  } else if ((tmp == 1) && (master_count == 1)){
	    burg[0] = -1.0*dd_points0[saved_i][9];
	    burg[1] = -1.0*dd_points0[saved_i][10];
	    burg[2] = -1.0*dd_points0[saved_i][11];	    
	  }
	  norm[0] = dd_points0[saved_i][12];
	  norm[1] = dd_points0[saved_i][13];
	  norm[2] = dd_points0[saved_i][14];
	  
	  // check whether this local connection is important or not
	  Real area_in_yplane1 = AreaTriangle(cp, n1, n2, 1);

	  Real last_registered_node[] = {dd_points[master_count-1][2], 
					 dd_points[master_count-1][3], 
					 dd_points[master_count-1][4]};

	  Real next_node[] = {dd_points0[i][2], 
			      dd_points0[i][3], 
			      dd_points0[i][4]};

	  Real area_in_yplane2 = AreaTriangle(last_registered_node, cp, next_node, 1);

	  if( (area_in_yplane1>this->min_area) || (area_in_yplane2>this->min_area) || 
	      (fabs(n2[1]-cp[1])>1.0) || (fabs(n1[1]-cp[1])>1.0) ) {// || (dist > this->maxSeg0*10.0)){

	    if(master_count-1 >= num_dd_pts0-1){
	      DUMP("[coarse_dislocation_loop] exit 3",DBG_MESSAGE);
	      return false;
	    }
	    dd_points[master_count][16] = dd_points[master_count-1][0]; // idx-nbr2
	    dd_points[master_count][17] = dd_points[master_count-1][2]; // x-coord-nbr2
	    dd_points[master_count][18] = dd_points[master_count-1][3]; // y-coord-nbr2
	    dd_points[master_count][19] = dd_points[master_count-1][4]; // z-coord-nbr2
	    dd_points[master_count][20] = -1.0*burg[0]; // bx-nbr2
	    dd_points[master_count][21] = -1.0*burg[1]; // by-nbr2
	    dd_points[master_count][22] = -1.0*burg[2]; // bz-nbr2
	    dd_points[master_count][23] = norm[0]; // nx-nbr2
	    dd_points[master_count][24] = norm[1]; // ny-nbr2
	    dd_points[master_count][25] = norm[2]; // nz-nbr2	    
	    dd_points[master_count][26]=-2.222;	      


	    dd_points[master_count-1][5] = ci; // idx-nbr1
	    dd_points[master_count-1][6] = cp[0]; // x-coord-nbr1
	    dd_points[master_count-1][7] = cp[1]; // y-coord-nbr1
	    dd_points[master_count-1][8] = cp[2]; // z-coord-nbr1
	    dd_points[master_count-1][9] = 1.0*burg[0]; // bx-nbr1
	    dd_points[master_count-1][10]= 1.0*burg[1]; // by-nbr1
	    dd_points[master_count-1][11]= 1.0*burg[2]; // bz-nbr1
	    dd_points[master_count-1][12]= norm[0]; // bx-nbr1
	    dd_points[master_count-1][13]= norm[1]; // by-nbr1
	    dd_points[master_count-1][14]= norm[2]; // bz-nbr1
	    dd_points[master_count-1][15]=-2.222;
	    
	    if(!loop_start){
	      dd_points[master_count][0] = ci;    // idx
	      dd_points[master_count][1] = 2.0;   // #nbr
	      dd_points[master_count][2] = cp[0]; // x-coord
	      dd_points[master_count][3] = cp[1]; // y-coord
	      dd_points[master_count][4] = cp[2]; // z-coord
	      master_count += 1;
	      count += 1;
	    }
	  }
	  loop_start = false;
	  indices.push_back(i);
	  
	  ci    = dd_points0[i][0];
	  cp[0] = dd_points0[i][2];
	  cp[1] = dd_points0[i][3];
	  cp[2] = dd_points0[i][4];
	  count_inside += 1;

	  if(is_it_closed(cp,cp0,ci,ci0))
	    break;
	  if(count_inside >= num_dd_pts0){
	    DUMP("[coarse_dislocation_loop] exit 4",DBG_MESSAGE);
	    return false;
	  }
	}
	if(master_count >= num_dd_pts0){
	  DUMP("[coarse_dislocation_loop] exit 5",DBG_MESSAGE);
	  return false;
	}
      }
      if(master_count >= num_dd_pts0){
	DUMP("[coarse_dislocation_loop] exit 6",DBG_MESSAGE);
	return false;
      }
    }
    if(master_count >= num_dd_pts0){
      DUMP("[coarse_dislocation_loop] exit 7",DBG_MESSAGE);
      return false;
    }
  }

  *num_dd_pts = master_count;
  return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::SetPadAtoms(){
  UInt registered = 0;
  int my_rank_in_MDprocs = Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_atomic);
  this->pad_atoms.empty();
  ReferenceManagerInterface &ref_manager = this->domC.getContainer().getRefManager();
  Geometry* pad = GeometryManager::getManager().getGeometry(pad_geom);
  IteratorAtoms it = this->domC.getContainer().getIterator();
  for (RefAtom  at = it.getFirst(); !it.end(); at =  it.getNext()){
    if(pad->contains(at.position(0),at.position(1),at.position(2))) {
      this->pad_atoms.add(at);
      registered += 1;
    } 
  }
  Communicator::getCommunicator().reduce(&registered,1,
  					 this->comm_group_atomic,"atoms: registered as PAD",OP_SUM);
  ref_manager.addSubSet("pad atoms",this->pad_atoms);
  if(my_rank_in_MDprocs == 0){
    DUMP(registered << " atoms are registered as pad atoms",DBG_MESSAGE);
  }

}

// /* -------------------------------------------------------------------------- */
// template <typename DomainDD, typename DomainMD, UInt Dim>
// void CADD_template<DomainDD,DomainMD,Dim>::SetP0Atoms(){
//   UInt count = 0;    UInt changedP0 = 0;
//   int my_rank_in_MDprocs = Communicator::getCommunicator().groupRank(lm_my_proc_id,this->comm_group_atomic);

//   FilterID id = truedisp[0];
//   ComputeInterface * my_compute = dynamic_cast<ComputeInterface*>(FilterManager::getManager().getObject(id));
//   if (!my_compute)
//     LM_FATAL("invalid compute for true displacement " << truedisp[0]);
//   my_compute->build();
//   UInt n_atoms = my_compute->size();

//   Real mdxlen = this->md_xrange0[1] - this->md_xrange0[0];
//   Real mdylen = this->md_yrange0[1] - this->md_yrange0[0];
//   Real mdzlen = this->md_zrange0[1] - this->md_zrange0[0];

//   IteratorAtoms it = this->domC.getContainer().getIterator();
//   for (RefAtom  at = it.getFirst(); !it.end(); at =  it.getNext()){
//     if(count >=  n_atoms)
//       LM_FATAL("invalid number of atoms ");

//     Real t_disp[] = {my_compute->get(count), my_compute->get(count+1), my_compute->get(count+2)};
//     Real disp[] = {at.displacement(0), at.displacement(1), at.displacement(2)};
    
//     if( (fabs(disp[0]-t_disp[0]) >= mdxlen/2.) || 
// 	(fabs(disp[1]-t_disp[1]) >= mdylen/2.) || 
// 	(fabs(disp[2]-t_disp[2]) >= mdzlen/2.) ){
//       at.position0(0) = at.position0(0) - t_disp[0] + disp[0];
//       //at.position0(1) = at.position0(1) - t_disp[1] + disp[1];
//       at.position0(2) = at.position0(2) - t_disp[2] + disp[2];
      
//       at.displacement(0) = t_disp[0];
//       //at.displacement(1) = t_disp[1];
//       at.displacement(2) = t_disp[2];
      
//       changedP0 += 1;
//     }
//     count += 3;
//   }
//   Communicator::getCommunicator().reduce(&changedP0,1,
//   					 this->comm_group_atomic,"atoms: crossing PBC",OP_SUM);
//   if(my_rank_in_MDprocs == 0){
//     if(changedP0 != 0)
//       DUMP(changedP0 << " atoms cross periodic boundaries",DBG_MESSAGE);
//   }
//   this->domC.updatePAD();
// }

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::find_indices_for_neighbors(UInt num_dd_pts, 
								      Real **dd_points){
  for (UInt i=0; i < num_dd_pts; ++i){
    for (UInt j=0; j < 2; ++j){
      Real next_idx = dd_points[i][5+j*11];
      Real next_x = dd_points[i][6+j*11];
      Real next_y = dd_points[i][7+j*11];
      Real next_z = dd_points[i][8+j*11];
      
      for (UInt k=0; k < num_dd_pts; ++k){
	Real node_idx = dd_points[k][0];	
	Real nx = dd_points[k][2];
	Real ny = dd_points[k][3];
	Real nz = dd_points[k][4];
	Real dist = sqrt((nx-next_x)*(nx-next_x) + (ny-next_y)*(ny-next_y) + (nz-next_z)*(nz-next_z));

	if((dist<1e-3) && (fabs(node_idx-next_idx)<=1e-3) ){
	  dd_points[i][15+j*11] = (Real) k;
	  //break;
	}
      }
    }
  }
}

// /* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::applyDisplacement(RefAtom at,
							     double dislo_disp[])
{

  Real disp_strain[]={0.0, 0.0, 0.0}; 
  Real disp_tilt[]={0.0, 0.0, 0.0}; 

  // a pad atom's dislocation displacement is of the order of b; a non-finite or huge value
  // comes from a degenerate DD segment and would throw the atom out of the box (LAMMPS then
  // segfaults in Neighbor::bin_atoms): keep the atom where it is for this step
  for (UInt i = 0; i < 3; ++i)
    if (!std::isfinite(dislo_disp[i]) || fabs(dislo_disp[i]) > this->max_pad_disp) {
      ++this->bad_pad_disp_count;
      return;
    }
  
  shear_strain(at,disp_strain);
  tilt_strain(at,disp_tilt);

  at.position(0) = at.position0(0) + dislo_disp[0] - disp_strain[0] + disp_tilt[0];
  at.position(1) = at.position0(1) + dislo_disp[1] + disp_strain[1] + disp_tilt[1];
  at.position(2) = at.position0(2) + dislo_disp[2] + disp_strain[2] + disp_tilt[2];

}
/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
void CADD_template<DomainDD,DomainMD,Dim>::coordinate_for_2d_template(Real angle, 
								      Real local_coord[],
								      Real global_coord[],
								      Real template_coord[])
{
  template_coord[0] = local_coord[0]*local_coord[0]/fabs(local_coord[0]+1e-8)*sin(angle*M_PI/180.0)+  
                      local_coord[2]*local_coord[2]/fabs(local_coord[2]+1e-8)*cos(angle*M_PI/180.0);
  template_coord[1] = local_coord[1]*local_coord[1]/fabs(local_coord[1]+1e-8);
}

/////////////////////////////// This part below should be removed later ////////////////////////////////////////////////
/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::eval_q_coef(Real * X){

  Real inside = X[0]*X[0] + 2.0*X[0]*X[1]*this->lambda*cos(this->phi) + X[1]*X[1]*this->lambda*this->lambda;
  return sqrt(inside);
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::eval_t_coef(Real * X){
  Real inside = X[0]*X[0] - 2.0*X[0]*X[1]*this->lambda*cos(this->phi) + X[1]*X[1]*this->lambda*this->lambda;
  return sqrt(inside);
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::evalArctan(Real X, Real Y){  
  if( (X>=0.0) && (Y>0.0) ){
    return atan(Y/X);
  }
  else if( (X<0.0) && (Y>=0.0) ) {
    return atan(-Y/-X) + M_PI;
  }
  else if( (X<0.0) && (Y<0.0) ){
    return atan(-Y/-X) - M_PI;
  }
  else if( (X>=0.0) && (Y<0.0) ){
    return atan(Y/X);
  }
  else{
    LM_FATAL("unexpected case");    
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::computeBeDisplacementAniso(Real b_edge, Real * X){
  
  Real q = eval_q_coef(X);
  Real t = eval_t_coef(X);
  Real c12 = this->elastic_coefs[1];
  Real c66 = this->elastic_coefs[12];

  Real first = 0.0;
  first += evalArctan( (X[0]+X[1]*this->lambda*cos(this->phi)), (X[1]*this->lambda*sin(this->phi)) );
  first += evalArctan( (X[0]-X[1]*this->lambda*cos(this->phi)), (X[1]*this->lambda*sin(this->phi)) );
  
  // Real first = ( atan2( (X[1]+X[0]*this->lambda*cos(this->phi)), (X[0]*this->lambda*sin(this->phi)) )+ 
  // 		 atan2( (X[1]-X[0]*this->lambda*cos(this->phi)), (X[0]*this->lambda*sin(this->phi)) ));
  Real second= (this->c11bar*this->c11bar-c12*c12) / (2.0*this->c11bar*c66*sin(2.0*this->phi))*floor(log(q/t)*1e+5)/1e+5;

  Real res = b_edge / (4.0*M_PI) * (first + second);
  return res;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::computeNDisplacementAniso(Real b_edge, Real * X){
  Real q = eval_q_coef(X);
  Real t = eval_t_coef(X);
  Real c12 = this->elastic_coefs[1];
  
  Real first = (this->c11bar-c12)*cos(this->phi)*floor(log(q*t)*1e+5)/1e+5;
  Real second= (this->c11bar+c12)*sin(this->phi)*atan2( (X[1]*X[1]*this->lambda*this->lambda*sin(2.0*this->phi)), 
							(X[0]*X[0]-this->lambda*this->lambda*X[1]*X[1]*cos(2.0*this->phi)) );
  Real res = -this->lambda*b_edge/(4.0*M_PI*this->c11bar*sin(2.0*this->phi))*( first - second );
  return res;
}

/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::computeLDisplacementAniso(Real b_screw, Real * X){
  Real c44 = this->elastic_coefs[9];
  Real c45 = this->elastic_coefs[10];
  Real c55 = this->elastic_coefs[11];
  Real res = b_screw/2.0/M_PI*atan2( sqrt( c44*c55-c45*c45)*X[1], c44*X[0] - c45*X[1] );
  return res;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::computeBeDisplacement(Real b_edge, Real * X){
  Real x_2 = X[0]*X[0];
  Real y_2 = X[1]*X[1];
  Real nu = this->pois0;

  Real epsilon = 1e-15;
  Real res = b_edge/(2.0*M_PI)*(atan2(X[1],X[0]) +
                                X[0]*X[1]/(2.0*(1-nu)*(x_2 + y_2+epsilon))
                                );
  

  return res;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::computeNDisplacement(Real b_edge, Real * X){
  Real x_2 = X[0]*X[0];
  Real y_2 = X[1]*X[1];
  Real epsilon = 1e-15;
  Real nu = this->pois0;
  // Real b_edge2 = b_edge*b_edge;
  // Real res = -b_edge/(2.0*M_PI)*((1-2.0*nu)/(4.0*(1-nu))*(log((x_2 + y_2+epsilon)/b_edge2))
  //                            + (x_2 - y_2)/
  //                            (4.0*(1-nu)*(x_2 + y_2+epsilon))
  //                            );
  // return res;
  return -b_edge/(2.0*M_PI)*((1-2.0*nu)/(4.0*(1-nu))*log(x_2 + y_2+epsilon)
                             + (x_2 - y_2)/
                             (4.0*(1-nu)*(x_2 + y_2+epsilon))
                             );


}

/* -------------------------------------------------------------------------- */

template <typename DomainDD, typename DomainMD, UInt Dim>
inline Real CADD_template<DomainDD,DomainMD,Dim>::computeLDisplacement(Real b_screw, Real * X){
  Real res = b_screw/(2.0*M_PI)*(atan2(X[1],X[0]));
  return res;
}


///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/* -------------------------------------------------------------------------- */
/* LMDESC CADDTEMPLATE
   CADDTEMPLATE is a simple CADD-like coupler which can deal with straing egde
   dislocations normal to the interface (i.e., 1;3400;0cno elastic problem)
*/
/* LMEXAMPLE
   COUPLING_CODE 
*/

template <typename DomainDD, typename DomainMD,unsigned int Dim>
void CADD_template<DomainDD,DomainMD,Dim>::declareParams(){
  /* LMKEYWORD PAD_GEOM
     Identifier of the pad geom
  */
  this->parseKeyword("PAD_GEOM",this->pad_geom);
  /* LMKEYWORD DETECT_DXA
     Boolean to notify input from DXA results
  */
  this->parseTag("DETECT_DXA",this->detect_dxa,false);
  /* LMKEYWORD MULTIPLE_LOOPS
     Boolean to notify multiple loops
  */
  this->parseTag("MULTIPLE_LOOPS",this->multiple_loops,false);
  /* LMKEYWORD DETECT_PARTIAL
     Boolean to notify input for partially detection dislocation
  */
  this->parseTag("DETECT_PARTIAL",this->detect_partial,false);
  /* LMKEYWORD PRINT_DD_POINTS
     Boolean to print internal data named dd_points and its offset lines
  */
  this->parseTag("PRINT_DD_POINTS",this->dd_points_out,false);
  /* LMKEYWORD COARSEN_DD
     Boolean to decide to coarse dislocation loop before apply Barnett fields
  */
  this->parseTag("COARSEN_DD",this->coarsen_dd,false);
  /* LMKEYWORD MIN_AREA
     Specifies the minimum area to be coarsed out 
  */
  this->parseKeyword("MIN_AREA", this->min_area, 0.0);
  /* LMKEYWORD DIRECTORY_DD_POINTS
     fies the directory dd points are written
  */
  this->parseKeyword("DIRECTORY_DD_POINTS",this->directory_dd_points,"/.");
  /* LMKEYWORD DD_BOUNDARY
     Boolean to set DD boundary
  */
  this->parseTag("DD_BOUNDARY",this->dd_boundary,false);
  /* LMKEYWORD SLIP_PLANE
     Specifies the normal vector to the slip plane
  */
  this->parseVectorKeyword("SLIP_PLANE", 3, this->normal_quant);
  /* LMKEYWORD ANGLE_BETWEEN_B_AND_X
     Specifies the angle between Burgers vector and X(11-2) axis
  */
  this->parseKeyword("ANGLE_BETWEEN_B_AND_X", this->angle_between_b_and_x);
  /* LMKEYWORD MD_GEOM
     Identifier of the MD geometry
  */
  this->parseKeyword("MD_GEOM", this->md_geom);
  /* LMKEYWORD DD_GEOM
     Identifier of the DD geometry
  */
  this->parseKeyword("DD_GEOM", this->dd_geom);
  /* LMKEYWORD UPDATE_FREQUENCY
     Specifies the frequency at which detection computations are performed
  */
  this->parseKeyword("UPDATE_FREQUENCY", this->detect_freq, 50);
  /* LMKEYWORD DETECT_COMPUTE
     Add computes to input to filter
  */
  this->parseKeyword("DETECT_COMPUTE",compute_list);
  /* LMKEYWORD NUM_TEMPLATES
     Specifies the number of templates provided.
  */
  this->parseKeyword("NUM_TEMPLATES", this->num_templates);
  /* LMKEYWORD TEMPLATE_FILE
     Specifies the template file.
  */
  this->parseKeyword("TEMPLATE_FILE", this->templatefilename_list);
  /* LMKEYWORD RCUT
     Specifies the radius of the region where core template applied
  */
  this->parseKeyword("RCUT", this->rmax);
  /* LMKEYWORD RATIO_OF_PURE_CORE_TEMPLATE
     Specifies the ratio of region where only pure core template is applied
     with respect to ellipse defined by RMAX and RMIN
     where
  */
  this->parseKeyword("RATIO_OF_PURE_CORE_TEMPLATE", this->factor);
  /* LMKEYWORD SHEAR_STRESSES
     Specifies the shear stersses with respect to Y plane.
  */
  this->parseVectorKeyword("SHEAR_STRESSES", 4, this->shear_stresses);
  /* LMKEYWORD SHEAR_STRESS_XZ
     Shear stress sigma_xz imposed on the pad as the simple shear u_z = sigma_xz/mu x (the
     same form as sigma_yz in SHEAR_STRESSES); default 0. The MD initial strain and the
     ParaDiS applied stress must carry the same component.
  */
  this->parseKeyword("SHEAR_STRESS_XZ", this->shear_stress_xz, 0.0);
  /* LMKEYWORD TILT_STRESSES
     Specifies the shear stersses imposed by tilting.
  */
  this->parseVectorKeyword("TILT_STRESSES", 3, this->tilt_stresses);
  /* LMKEYWORD SHEAR_MODULUS
     Specifies the shear modulus in Burgers vector direction.
     mega-Pascal unit
  */
  this->parseKeyword("SHEAR_MODULUS", this->mu0);
  /* LMKEYWORD SHEAR_MODULUS
     Specifies the shear modulus in Burgers vector direction.
     mega-Pascal unit
  */
  this->parseKeyword("POISSON_RATIO", this->pois0);

  /* LMKEYWORD DOMAIN_DD
     Specifies the dd domain id
  */
  this->parseKeyword("DOMAIN_DD", this->domdd);

  /* LM_KEYWORD DISTANCE_DDLINE_FROM_PAD
     Specify the distance from pad (inner) boudaries to DD constrained nodes.
  */
  this->parseKeyword("DISTANCE_DDLINE_FROM_PAD", this->distance_ddline_from_pad);
  /* LMKEYWORD PAD_THICKNESS
     Specify the thickness of pad zone
  */
  this->parseKeyword("PAD_THICKNESS", this->pad_thickness);

  //In case of (0, 0, 1):			
  // point1                  point2
  // *----------------------*
  // |                      |       z
  // |                      |      ^ 
  // |                      |      |
  // o-o-o-x        x-o-o-o-o      +--->x
  /* LMKEYWORD CLOSE_IN_INFINITY
     Specifies the direction in order to close 
     dislocation loop
  */                              
  this->parseVectorKeyword("CLOSE_IN_INFINITY", 3, this->close_direction, VEC_DEFAULTS(0,0,0));
  /* LMKEYWORD NUBER_INFINITY_CONNECTION
     Specifies the direction in order to close 
     dislocation loop
  */                            
  this->parseKeyword("NUBER_INFINITY_CONNECTION", this->num_close_loop_in_infinity, 0);
  /* LMKEYWORD MD_BOX_LENGTHS
     Specifies the (original) MD box size 
     to specify correct tilt stress values
  */
  this->parseVectorKeyword("MD_BOX_LENGTHS", 3, this->md_box_lengths);
  /* LMKEYWORD DETECT_SIMPLE_DIRECTION
     Specifies the (original) MD box size 
     to specify correct tilt stress values
  */
  this->parseVectorKeyword("DETECT_SIMPLE_DIRECTION", 3, this->detect_simple_direction, VEC_DEFAULTS(0,0,0));
  /* LMKEYWORD SNAP_STRIP_WIDTH
     Half-width (along the DD line) of the strip used to snap a slaved DD node.
     Default 2. 0: the old rule, the node jumps to the nearest flagged MD atom.
     > 0: the node moves across its line, in its glide plane, to the mean position of the
     flagged atoms in a strip perpendicular to the line (only the connected run of atoms
     containing the one nearest to the node). For a dissociated core this is the middle
     between the partials, and it follows a leading partial that has entered the pad.
     Nodes with other than two arms keep the nearest-atom rule.
  */
  this->parseKeyword("SNAP_STRIP_WIDTH", this->snap_strip_halfwidth, 2.0);
  /* LMKEYWORD SNAP_STRIP_REACH
     How far (across the line, either side) the snapping strip reaches. Default 30.
  */
  this->parseKeyword("SNAP_STRIP_REACH", this->snap_strip_reach, 30.0);
  /* LMKEYWORD SNAP_STRIP_GAP
     A gap larger than this (across the line) between flagged atoms in the strip
     separates two runs of atoms; only the run containing the nearest atom is used. Default 4.
  */
  this->parseKeyword("SNAP_STRIP_GAP", this->snap_strip_gap, 4.0);
  /* LMKEYWORD DETECT_BOUNDARY_MARGIN
     Flagged MD atoms closer than this to a face of the MD box are ignored when slaved DD
     nodes are snapped (the outer atom layers and the MD/pad interface are flagged by the
     centro filter whether or not a dislocation is there). Default 6; 0 keeps all.
  */
  this->parseKeyword("DETECT_BOUNDARY_MARGIN", this->detect_boundary_margin, 6.0);
  /* LMKEYWORD DETECT_LINE_REACH
     Used when DETECT_COMPUTE returns 10 columns per row (x y z bx by bz nx ny nz piece_id:
     full-dislocation centrelines, e.g. from DXA): a slaved DD node moves to the closest
     point of a centreline segment with a parallel Burgers vector, but only if that point
     is closer than this. Default 30.
  */
  this->parseKeyword("DETECT_LINE_REACH", this->detect_line_reach, 30.0);
  /* LMKEYWORD DETECT_LINE_EXTEND
     With 10-column detection rows: where a centreline piece ends (the compute cut it at
     the MD region boundary) it is extended straight by this length for snapping. Default 6.
  */
  this->parseKeyword("DETECT_LINE_EXTEND", this->detect_line_extend, 6.0);
  /* LMKEYWORD MAX_PAD_DISPLACEMENT
     Largest dislocation displacement (A) applied to a pad atom; a pad atom whose computed
     displacement is larger or not finite keeps its position for that step. Default 20.
  */
  this->parseKeyword("MAX_PAD_DISPLACEMENT", this->max_pad_disp, 20.0);
  /* LMKEYWORD DETECT_LINE_RELEASE
     With 10-column detection rows: 1 (default) releases a slaved DD node that has no
     centreline within DETECT_LINE_REACH, and does not slave a free node inside the MD region
     until a centreline comes within reach, so DD moves the node meanwhile (e.g. both arms of
     a Frank-Read loop after the MD lines annihilated), and releases a slaved node whose move
     would put it on top of another node (two DD lines snapping onto one MD line).
     0: such nodes stay slaved, unmoved.
  */
  this->parseKeyword("DETECT_LINE_RELEASE", this->detect_line_release, (UInt)1);
  /* LMKEYWORD DETECT_LINE_CROSS_SLIP
     Line mode (10-column DETECT_COMPUTE) only. 1: when the MD line a slaved DD node is
     snapped to lies on another glide plane that contains the node's Burgers vector, the
     node's arms that lie in that plane (see DETECT_CROSS_SLIP_TOL) take its normal, so the
     node follows the MD line onto the cross-slip plane. 0 (default): such hits are only
     counted and the node stays in its plane.
  */
  this->parseKeyword("DETECT_LINE_CROSS_SLIP", this->detect_line_cross_slip, (UInt)0);
  /* LMKEYWORD DETECT_CROSS_SLIP_TOL
     An arm moves to the cross-slip plane n when |l.n| < DETECT_CROSS_SLIP_TOL |l| for its
     segment direction l (default 0.3: within about 18 degrees of screw for the two {111}
     planes of a <110> Burgers vector).
  */
  this->parseKeyword("DETECT_CROSS_SLIP_TOL", this->detect_cross_slip_tol, 0.3);
  /* LMKEYWORD DETECT_LINE_ORDERED
     Line mode (10-column DETECT_COMPUTE) only. 1: the slaved DD nodes of one DD line that
     match the same centreline piece get distinct targets along it, in the order of the DD
     line and spaced by its arc length (anchored at the best-matching node, spacing scaled by
     the ratio of the matched centreline length to the DD length, within [0.5, 2]); nodes
     whose target falls beyond the ends of the piece (plus DETECT_LINE_EXTEND) are released.
     This stops several nodes from snapping onto one point, e.g. the end of a piece when the
     MD line they belonged to has cross-slipped away. 0 (default): each node moves to its
     own closest point.
  */
  this->parseKeyword("DETECT_LINE_ORDERED", this->detect_line_ordered, (UInt)0);
  /* LMKEYWORD DETECT_LINE_LEFTOVER_SNAP
     With DETECT_LINE_ORDERED: 1 snaps a left-over node (target beyond the ends of its
     centreline piece) to its own closest point on the DXA lines, so every DD node inside MD
     with a line in reach stays slaved; it is released only if no line is in reach
     (DETECT_LINE_RELEASE) or its target lies on another node. 0 (default): left-over nodes
     are released and held free for DETECT_LINE_RESLAVE_DELAY cycles.
  */
  this->parseKeyword("DETECT_LINE_LEFTOVER_SNAP", this->detect_line_leftover_snap, (UInt)0);
  /* LMKEYWORD DETECT_LINE_RESLAVE_DELAY
     With DETECT_LINE_ORDERED: a node released because it was left over is not slaved again
     for this many detection cycles (default 4), so it does not flip between slaved and free.
  */
  this->parseKeyword("DETECT_LINE_RESLAVE_DELAY", this->detect_line_reslave_delay, (UInt)4);
  /* LMKEYWORD DETECT_LINE_ANY_B
     Line mode only. 1: a slaved node whose closest centreline of its own Burgers vector is
     beyond DETECT_LINE_REACH follows the closest centreline of any Burgers vector within
     reach instead (counted as "snapped to a line of another Burgers vector"), and a free node
     inside the MD region is slaved again when such a line is in reach. Meant for the residual
     centrelines of dxa_detection (rres > 0): sessile or faulted cores, e.g. stair-rod +
     Shockley bounding a fault, whose content is not a full 1/2<110>. 0 (default): such nodes
     are released (DETECT_LINE_RELEASE).
  */
  this->parseKeyword("DETECT_LINE_ANY_B", this->detect_line_any_b, (UInt)0);
  // /* LMKEYWORD NB_SLIPS
  //    Specifies the number of slip planes
  // */
  // this->parseKeyword("NB_SLIPS", this->nb_slips);
  // /* LMKEYWORD LEN_INTER_SLIPS
  //    Specifies length between two slip planes
  // */
  // this->parseKeyword("LEN_INTER_SLIPS", this->len_inter_slips);

  /* LMKEYWORD ANISO
     Boolean to set anisotropicity:     
     [1] Elastic Strain Fields and Dislocation Mobility, Volume 31, J.Lothe Dislocations in anisotropic media
     [2] Plane-strain discrete dislocation plasticity incorporating anisotropic elasticity IJSS 48(2), January 2011
  */
  this->parseTag("ANISO",this->aniso,false);
  /* LMKEYWORD ANISO
     Boolean to set anisotropicity:     
     [1] Elastic Strain Fields and Dislocation Mobility, Volume 31, J.Lothe Dislocations in anisotropic media
     [2] Plane-strain discrete dislocation plasticity incorporating anisotropic elasticity IJSS 48(2), January 2011
  */
  this->parseTag("VOLTERRA",this->volterra,false);

  /* LMKEYWORD ELASTIC_COEFS
     Specify the thirteen elastic coefficients
     of the constitutive matrix of anisotropic media in the following order:
     C11, C12, C13, C21, C22, C23, C31, C32, C33, C44, C45, C55, C66
  */
  this->parseVectorKeyword("ELASTIC_COEFS", 13, this->elastic_coefs, VEC_DEFAULTS(0.0, 0.0, 0.0, 
										  0.0, 0.0, 0.0, 
										  0.0, 0.0, 0.0, 
										  0.0, 0.0, 0.0, 0.0));


  this->addSubParsableObject(this->core_template);
}

/* -------------------------------------------------------------------------- */


template <typename RefAtom, typename IteratorAtoms, bool use_template>
void TwoDTemplate<RefAtom, IteratorAtoms, use_template>::declareParams() {
}
#ifdef LIBMULTISCALE_USE_LAMMPS
template class TwoDTemplate<RefLammps<2>, ContainerArray<RefLammps<2> >::iterator, true >;
template class TwoDTemplate<RefLammps<3>, ContainerArray<RefLammps<3> >::iterator, true >;
#endif

DECLARE_DD_ATOMIC_TEMPLATE(CADD_template);

__END_LIBMULTISCALE__
