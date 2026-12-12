/**
 * @file   compute_spatial_filter.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Tue Dec 10 16:00:49 2013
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

#ifndef __LIBMULTISCALE_COMPUTE_SPATIAL_FILTER_HH__
#define __LIBMULTISCALE_COMPUTE_SPATIAL_FILTER_HH__
/* -------------------------------------------------------------------------- */
#include "spatial_filter_atomic.hh"
#include "filter_compatibility.hh"
#include "factory_multiscale.hh"
#include "compute.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeSpatialFilter : public Compute<_Input> {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeSpatialFilter(const std::string & name,UInt dim = 1):
    Compute<_Input>(name,dim){
    cutoff_wavelength = 0;
    neighbors_container = invalidFilter;
    filter_size = 100;
    filter_npoints = 100000;
    density = 1.0;
    func = "lowpass";
    window = "hamming";
    for (UInt i = 0; i < 3; ++i) {pbc_flag[i] = 0;nReplica[i]=0;}
    field_type = _displacement;
  };

  ComputeSpatialFilter(const std::string & name,ComponentLMInterface & d):
    Compute<_Input>(name,d,d.getDim()){
    cutoff_wavelength = 0;
    neighbors_container = invalidFilter;
    filter_size = 100;
    filter_npoints = 100000;
    density = 1.0;
    func = "lowpass";
    window = "hamming";
    for (UInt i = 0; i < 3; ++i) {pbc_flag[i] = 0;nReplica[i]=0;}
    field_type = _displacement;
  };

  virtual ~ComputeSpatialFilter(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  void build();

  void declareParams();

  template <UInt Dim, typename Func, typename Cont>
  void buildContainerFunc(Cont & cont, Real param);

  template <UInt Dim, FieldType ftype>
  void buildFilteredField(_Input & cont);

  void build(_Input & cont);

  template <UInt Dim, typename Cont>
  void buildContainerFunc(Cont & neighbor_container,const std::string & func);

protected:

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
  
public:
  
  
  // void setFieldType(const FieldType & t){
  //   field_type = t;
  // };

  // std::string getDOFSubset(){return neighbors_container;};

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:  

  SpatialFilterAtomic spatial_filter;

  //! periodic boundary conditions in each direction
  bool pbc_flag[3];
  //! Number of periodic replica in each direction
  UInt nReplica[3];

  Quantity<Length> cutoff_wavelength;

  Quantity<Length> filter_size;
  UInt filter_npoints;
 
  Real density;

  std::string func;
  std::string window;
  
  Quantity<Length> rcut;

  FieldType field_type;

  FilterID neighbors_container;
};

/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_COMPUTE_SPATIAL_FILTER_HH__ */
