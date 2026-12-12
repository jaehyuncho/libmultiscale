/**
 * @file   compute_fmm.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 22:14:14 2014
 *
 * @brief  This allows to perform a spatial convolution using a fast multipole approach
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
#include "lm_common.hh"
#include "compute_fmm.hh"
#include "fmm.hh"
#include "fmm_multigrid.hh"
#include "cube.hh"
#include "lib_md.hh"
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "constant_function.hh"
#include "gaussian_function.hh"
#include "spline_function.hh"
#include "hanning_window.hh"
#include "product_function.hh"
#include "compute_extract.hh"
#include "ref_point_data.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename Cont>
void ComputeFMM<Cont>::build(Cont & cont){

  static const UInt Dim = Cont::Dim;

  if (cont.nbElem() == 0) return;

  switch (order){
  case 0: this->computeConvolution<Dim,0>(cont);break;
  case 1: this->computeConvolution<Dim,1>(cont);break;
  case 2: this->computeConvolution<Dim,2>(cont);break;
  case 3: this->computeConvolution<Dim,3>(cont);break;
  default: LM_FATAL("no higher order yet coded");
  }
}

/* -------------------------------------------------------------------------- */
template <typename Cont>
template <UInt Dim,UInt Order>
void ComputeFMM<Cont>::buildFMMObject(Cont & cont){
  
  Cube & cube = cont.getBoundingBox();

  FMMMultigrid<Dim,Dim,Order> * fmm_tmp = 
    new FMMMultigrid<Dim,Dim,Order>(cube,start_level,nlevels);

  fmm_tmp->buildInteractionList(rcut);

  ComputeExtract<Cont> positions0("ComputeExtract:" + this->getID(),Dim);
  positions0.setParam("FIELD",_position0);
  positions0.build(cont);

  fmm_tmp->addPoints(positions0);

  fmm_ptr = fmm_tmp;
}
/* -------------------------------------------------------------------------- */

template <typename Cont>
template <UInt Dim,UInt Order>
void ComputeFMM<Cont>::computeConvolution(Cont & cont){

  if (current_step == 0) buildFMMObject<Dim,Order>(cont);

  this->empty();

  FMMMultigrid<Dim,Dim,Order> & fmm = 
    static_cast<FMMMultigrid<Dim,Dim,Order> & >(*fmm_ptr);

  STARTTIMER("FieldExtraction");
  ComputeExtract<Cont> field("ComputeExtract:"+this->getID(),Dim);
  field.setParam("FIELD",selected_field);
  field.build(cont);
  STOPTIMER("FieldExtraction");

  STARTTIMER("ComputeMoments");
  fmm.computeMoments(field);
  STOPTIMER("ComputeMoments");

  for (UInt i = 0; i < Dim; ++i) fmm.setReplicaNumber(i,pbc_flag[i]);

  if(func == "lowpass" || func == "highpass")  
    computeConvolution<Dim,Order,LowPassFilter<Dim> >(cont,field,fmm);
  if(func == "constant") computeConvolution<Dim,Order,ConstantFunction>(cont,field,fmm);

}


/* -------------------------------------------------------------------------- */
template <typename Cont>
template <UInt Dim, UInt Order, typename Function>
void ComputeFMM<Cont>::buildSplineFunction(){
  Function f(cutoff_wavelength);
  HanningWindow w(filter_size);
  
  typedef ProductFunction<Function , HanningWindow> FProduct;
  FProduct filter(f,w);
  SplineFunction<FProduct> fSpline(filter);
  fSpline.init(0,filter_size,filter_npoints,Order+1);
  RadialFunction<Dim,SplineFunction<FProduct> > * rF = new RadialFunction<Dim,SplineFunction<FProduct> >(fSpline);
  myFunc = rF;
}
/* -------------------------------------------------------------------------- */


template <typename Cont>
template <UInt Dim,UInt Order, typename Function, typename ContValues, typename TFMM>
void ComputeFMM<Cont>::computeConvolution(Cont & cont, ContValues & values, TFMM & fmm){

  if (current_step == 0) buildSplineFunction<Dim,Order,Function>();

  typedef ProductFunction<Function , HanningWindow> FProduct;
  RadialFunction<Dim,SplineFunction<FProduct> > & rF = 
    static_cast<RadialFunction<Dim,SplineFunction<FProduct> > &>(*myFunc); 


  this->resize(cont.nbElem()*Dim);

  typedef typename Cont::Ref RefPoint;  
  typename Cont::iterator it = cont.getIterator();  

  UInt cpt = 0;

  STARTTIMER("ComputeConvolution");
  if (func == "highpass"){
    for (RefPoint at = it.getFirst();!it.end();at = it.getNext()) 
      {
	Real x[Dim];
	at.getPositions0(x);
	Real res[3] = {0.0,0.0,0.0};
	fmm.computeConvolution(rF,x,values,res,rcut);
	for (UInt i = 0; i < Dim; ++i, ++cpt) {
	  Real u = at.displacement(i);
	  this->get(cpt) = u - res[i]*density;
	}
      }
  }
  else{
    for (RefPoint at = it.getFirst();!it.end();at = it.getNext()) 
      {
	Real x[Dim];
	at.getPositions0(x);
	Real res[3] = {0.0,0.0,0.0};
	fmm.computeConvolution(rF,x,values,res,rcut);
	for (UInt i = 0; i < Dim; ++i, ++cpt) 
	  this->get(cpt) = res[i]*density;
      }
  }

  this->setDim(Dim);
  STOPTIMER("ComputeConvolution");
}

/* -------------------------------------------------------------------------- */

/* LMDESC FMM
   This is a temporary compute to test the fast multipole developement
*/

/* LMEXAMPLE 
   COMPUTE fmm FMM INPUT md GRIDSPACE 5*r0 5*r0 0 CUTOFF_WAVELENGTH cut FILTER_SIZE fsize ORDER order FILTER_NPOINT 1000 FUNCTION lowpass RCUT fsize PBC 1 1 0 NLEVELS nlevels START_LEVEL startlevel DENSITY r0*r1/2  
*/

template <typename _Input>
inline void ComputeFMM<_Input>::declareParams(){

  /* LMKEYWORD GRID_DIVISION
     Allows to set the number of grid cells in all directions of 
     space
  */
  this->parseVectorKeyword("GRID_DIVISION",3,griddivision);

  /* LMKEYWORD GRIDSPACE
     Allows to set the size of the grid cells in all directions of 
     space
   */
  this->parseVectorKeyword("GRIDSPACE",3,gridspace);

  /* LMKEYWORD FILTER_SIZE
     set the filter size parameter
   */
  this->parseKeyword("FILTER_SIZE",filter_size);

  /* LMKEYWORD ORDER
     The order of the functions for the multipole approximation
   */
  this->parseKeyword("ORDER",order);

  /* LMKEYWORD DENSITY
     The integral density to use for the filtering process.\\
     The dimesion of this quantity depends on the dimension: $[m^d]$ with $d$ the dimension.\\
     Then no conversion is done for the user.
  */
  this->parseKeyword("DENSITY",density);

  /* LMKEYWORD CUTOFF_WAVELENGTH
     Specify if cutoff in the wavelength for the filtering
  */
  this->parseKeyword("CUTOFF_WAVELENGTH",cutoff_wavelength);

  /* LMKEYWORD FILTER_NPOINT
     Number of discretization points to be used for the Cubic spline representation
  */
  this->parseKeyword("FILTER_NPOINT",filter_npoints);

  /* LMKEYWORD FUNCTION
     This specifies the function to use for the convolution.\\
     Possible choices are:
     \begin{itemize}
     \item lowpass: lowpass filter
     \item highpass: highpass filter
     \item constant: a constant function set to 1.0 (test purpose mainly)
     \end{itemize}
  */
  this->parseKeyword("FUNCTION",func);

  /* LMKEYWORD PBC
     Specify if periodic boundary conditions should be considered for each direction
  */
  this->parseVectorKeyword("PBC",3,pbc_flag);

  this->parseKeyword("RCUT",rcut);

  /* LMKEYWORD FIELD
     Specify the field to extract
  */
  this->parseKeyword("FIELD",selected_field);

  /* LMKEYWORD NLEVELS
     Specify the number of levels for the multigrid FMM approach
  */
  this->parseKeyword("NLEVELS",nlevels);

  /* LMKEYWORD START_LEVEL
     Specify the number of division for the top level grid
  */
  this->parseKeyword("START_LEVEL",start_level);

}

/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REF(ComputeFMM,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputeFMM,LIST_CONTINUUM_MODEL);
DECLARE_COMPUTE_REF(ComputeFMM,LIST_DD_MODEL);
DECLARE_COMPUTE_REFPOINT(ComputeFMM)
DECLARE_COMPUTE_GENERIC_MESH(ComputeFMM)

__END_LIBMULTISCALE__
