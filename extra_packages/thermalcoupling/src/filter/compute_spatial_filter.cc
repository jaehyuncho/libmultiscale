/**
 * @file   compute_spatial_filter.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This compute allows to perform spatial filtering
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
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "compute_spatial_filter.hh"
#include "low_pass_filter.hh"
#include "constant_function.hh"
#include "filter_manager.hh"
#include "filter.hh"
#include "ref_point_data.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__


template <typename _Input>
void ComputeSpatialFilter<_Input>::build(){
  Compute<_Input>::build();
}

/* -------------------------------------------------------------------------- */


template <typename _Input>
template <UInt Dim, typename Func,typename Cont>
void ComputeSpatialFilter<_Input>::buildContainerFunc(Cont & cont, Real param){
  
  spatial_filter.setNumberofReplica(nReplica);
  spatial_filter.buildNeighbors<Dim>(rcut,pbc_flag,cont);
  Func lp(param);
  if (window == "hanning")
    spatial_filter.buildKernelFromFunction<Dim>(lp, 0, filter_size,filter_npoints,
						SpatialFilterAtomic::Hanning);
  else if (window == "hamming")
    spatial_filter.buildKernelFromFunction<Dim>(lp, 0, filter_size,filter_npoints,
						SpatialFilterAtomic::Hamming);
  
  else if (window == "rectangular")
    spatial_filter.buildKernelFromFunction<Dim>(lp, 0, filter_size,filter_npoints,
						SpatialFilterAtomic::Rectangular);
  else LM_FATAL("unlnown window");
  
  spatial_filter.setDensity(density);
}
/* -------------------------------------------------------------------------- */
template <typename Cont>
template <UInt Dim, FieldType ftype>
void ComputeSpatialFilter<Cont>::buildFilteredField(Cont & cont){

  //  typedef ContainerArray<typename Cont::Ref> ContainerSubset;

  spatial_filter.buildFilteredField<Dim>(this->getArray(),ftype,pbc_flag,cont);

  if (func == "highpass")  {
    typedef typename Cont::Ref RefPoint;  
    typename Cont::iterator it = cont.getIterator();  
  
    UInt cpt = 0;
    for (RefPoint at = it.getFirst();!it.end();at = it.getNext()) 
      {
	for (UInt i = 0; i < Dim; ++i, ++cpt){
	  Real x = (*this).get(cpt);
	  (*this).get(cpt) = at.template field<ftype>(i) - x;
	}
      }
  }
}
/* -------------------------------------------------------------------------- */

template <typename _Input>
template <UInt Dim, typename Cont>
void ComputeSpatialFilter<_Input>::buildContainerFunc(Cont & neighbor_container,
						      const std::string & func){

  if(func == "lowpass" || func == "highpass")  
    buildContainerFunc<Dim,LowPassFilter<Dim> >(neighbor_container,cutoff_wavelength);
  if(func == "constant") buildContainerFunc<Dim,ConstantFunction>(neighbor_container,filter_size);
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
void ComputeSpatialFilter<Cont>::build(Cont & cont){

  STARTTIMER(this->getID());
  static const UInt Dim = Cont::Dim;  
  this->setDim(Dim);

  if (!spatial_filter.isInitialized()){
    if (neighbors_container != invalidFilter){
      try { 
	typedef typename Cont::Ref::Domain Domain;
	Domain * ptr = dynamic_cast<Domain*>(DomainMultiScale::getManager().
					     getObject(neighbors_container));
	if (!ptr) LM_FATAL("incompatible model provided (" << neighbors_container << ") not a " 
			   << typeid(Domain).name());
	buildContainerFunc<Dim>(ptr->getContainer(),this->func);	
      }
      catch (LibMultiScaleException & e){
	Filter<typename Cont::ContainerSubset> * ptr = 
	  dynamic_cast<Filter<typename Cont::ContainerSubset> *>(FilterManager::getManager().
								 getObject(neighbors_container));
	if (!ptr) LM_FATAL("incompatible filter provided (" << neighbors_container << ")");
	buildContainerFunc<Dim>(*ptr,this->func);	
      }
    }
    else buildContainerFunc<Dim>(cont,this->func);
  }

  switch (field_type){
  case _position0   : buildFilteredField<Dim,_position0   >(cont); break;
  case _position    : buildFilteredField<Dim,_position    >(cont); break;
  case _displacement: buildFilteredField<Dim,_displacement>(cont); break;
  case _velocity    : buildFilteredField<Dim,_velocity    >(cont); break;
  case _force       : buildFilteredField<Dim,_force       >(cont); break;
  case _stress      : buildFilteredField<Dim,_stress      >(cont); break;
  default: LM_FATAL("Unknown type " << field_type);
  }

  STOPTIMER(this->getID());
}
/* -------------------------------------------------------------------------- */

/* LMDESC SPATIAL_FILTER
   Perform a filtering by doing the spatial convolution against a specified kernel 
   function.
*/

/* LMEXAMPLE
   COMPUTE sf SPATIAL_FILTER INPUT md CUTOFF_WAVELENGTH cut FILTER_SIZE filtersize RCUT rcut FILTER_NPOINT 10000 DENSITY r0*r1/2 PBC 1 1 0
*/

template <typename _Input>
inline void ComputeSpatialFilter<_Input>::declareParams(){
  
  /* LMKEYWORD PBC
     Specify if periodic boundary conditions should be considered for each direction
  */
  this->parseVectorKeyword("PBC",spatial_dimension,pbc_flag);

  /* LMKEYWORD CUTOFF_WAVELENGTH
     Specify if cutoff in the wavelength for the filtering
  */
  this->parseKeyword("CUTOFF_WAVELENGTH",cutoff_wavelength);

  /* LMKEYWORD NEIGHBORS 
     provide the id of a filter or domain from which the neighboring information should
     be extracted. \\
     If none is provided the input of the SpatialFilter compute is used.
  */
  this->parseKeyword("NEIGHBORS",neighbors_container,invalidFilter);

  /* LMKEYWORD FILTER_SIZE
     Size of the filter to be used
  */
  this->parseKeyword("FILTER_SIZE",filter_size,100.);

  /* LMKEYWORD FILTER_NPOINT
     Number of discretization points to be used for the Cubic spline representation
  */
  this->parseKeyword("FILTER_NPOINT",filter_npoints,100000u);

  /* LMKEYWORD DENSITY
     The integral density to use for the filtering process.\\
     The dimesion of this quantity depends on the dimension: $[m^d]$ with $d$ the dimension.\\
     Then no conversion is done for the user.
  */
  this->parseKeyword("DENSITY",density);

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

  /* LMKEYWORD WINDOW
     This specifies the window function to be used on the kernel.
     possible values are:
     \begin{itemize}
     \item hanning: hanning window. $\frac{1}{2} \left( 1 + cos(\pi/L*x) \right)\qquad  \forall  x < L$
     \item hamming: hamming window. $0.54 + 0.46 \cdot cos(\pi/L*x)\qquad \forall  x < L$
     \item rectangular: rectangle window. $1$
     \end{itemize}
  */
  this->parseKeyword("WINDOW",window,"hamming");

  /* LMKEYWORD RCUT
     TODO
  */
  this->parseKeyword("RCUT",rcut);

  /* LMKEYWORD FIELD
     Specify the field to extract
  */
  this->parseKeyword("FIELD",field_type);

  /* LMKEYWORD REPLICA
     Specify if periodic replica is to be considered in each direction
  */
  this->parseVectorKeyword("REPLICA",spatial_dimension,nReplica,VEC_DEFAULTS(0u,0u,0u));


};



/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REF(ComputeSpatialFilter,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputeSpatialFilter,LIST_CONTINUUM_MODEL);
DECLARE_COMPUTE_REF(ComputeSpatialFilter,LIST_DD_MODEL);
DECLARE_COMPUTE_REFPOINT(ComputeSpatialFilter);
DECLARE_COMPUTE_GENERIC_MESH(ComputeSpatialFilter);

__END_LIBMULTISCALE__
