/**
 * @file   compute_fmm.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Tue Dec 10 16:00:49 2013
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

#ifndef __LIBMULTISCALE_COMPUTE_FMM_HH__
#define __LIBMULTISCALE_COMPUTE_FMM_HH__
/* -------------------------------------------------------------------------- */
#include "compute.hh"
#include "fmm_interface.hh"
#include "function_interface.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeFMM : public Compute<_Input> {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeFMM(const std::string & name,UInt dim):
    Compute<_Input>(name,1){
    cutoff_wavelength = 2.0;
    filter_size = 4.0;
    order = 1.0;
    density = 1.0;
    filter_npoints = 100000;
    func = "lowpass";
    for (UInt i = 0; i < 3; ++i) pbc_flag[i] = 0;
    selected_field = _displacement;
    start_level = 4;
    nlevels = 1;
  };

  ComputeFMM(const std::string & name,ComponentLMInterface & d):
    Compute<_Input>(name,d,1){
    cutoff_wavelength = 2.0;
    filter_size = 4.0;
    density = 1.0;
    filter_npoints = 100000;
    func = "lowpass";
    for (UInt i = 0; i < 3; ++i) pbc_flag[i] = 0;
    selected_field = _displacement;
    start_level = 4;
    nlevels = 1;
  };

  virtual ~ComputeFMM(){
    delete (fmm_ptr);
  };

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  void build(_Input & cont);

  void declareParams();

  //! fill the grid function
  template <UInt Dim, UInt Order> void computeConvolution(_Input & cont);

  //! compute the convolution
  template <UInt Dim,UInt Order, typename Function, typename ContValues, typename TFMM>
  void computeConvolution(_Input & cont, ContValues & values, TFMM & fmm);

  template <UInt Dim, UInt Order> 
  void buildFMMObject(_Input & cont);

  template <UInt Dim,UInt Order, typename Function>
  void buildSplineFunction();
public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:  

  Quantity<Length,3> gridspace;  
  UInt griddivision[3];
  Quantity<Length> cutoff_wavelength;
  Quantity<Length> filter_size;
  UInt order;
  Real density;
  UInt filter_npoints;
  std::string func;
  bool pbc_flag[3];
  Quantity<Length> rcut;
  FieldType selected_field;
  UInt start_level;
  UInt nlevels;

  FMMInterface * fmm_ptr;

  FunctionInterface * myFunc;
};
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_COMPUTE_FMM_HH__ */
