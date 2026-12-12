/**
 * @file   stimulation.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This is the mother of all stimulation
 *
 * @section LICENSE
 *
 * Copyright INRIA and CEA
 *
 * The LibMultiScale is a C++ parallel framework for the multiscale
 * coupling methods dedicated to material simulations. This framework
 * provides an API which makes it possible to program coupled simulations
 * and integration of already existing codes.
 *
 * This Project was initiated in a collaboration between INRIA Futurs Bordeaux
 * within ScAlApplix team and CEA/DPTA Ile de France. 
 * The project is now continued at the Ecole Polytechnique Fédérale de Lausanne
 * within the LSMS/ENAC laboratory.
 *
 * This software is governed by the CeCILL-C license under French law and
 * abiding by the rules of distribution of free software.  You can  use, 
 * modify and/ or redistribute the software under the terms of the CeCILL-C
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info". 
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability. 
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or 
 * data to be ensured and,  more generally, to use and operate it in the 
 * same conditions as regards security. 
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL-C license and that you accept its terms.
 *
 */

#ifndef __LIBMULTISCALE_STIMULATION_HH__
#define __LIBMULTISCALE_STIMULATION_HH__
/* -------------------------------------------------------------------------- */
#include "stimulation_interface.hh"
#include "filter_interface.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
class Stimulation : public ComponentLM<_Input,ComponentNull,OUTPUT_NULL> ,
		    public StimulationInterface
{
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  Stimulation(const std::string & name, ComponentLMInterface & d):
    ComponentLM<_Input,ComponentNull,OUTPUT_NULL>(d),StimulationInterface(name) {
  };

  virtual ~Stimulation(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  virtual void init(){};

  virtual void stimulate();

  virtual void build();

private:
  
  virtual void stimulate(_Input & cont, UInt stage) = 0;

  void visit(ComponentLMOut<_Input> & obj);


public:
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:
  UInt current_stage;
};
/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__

#include <boost/preprocessor.hpp>

#define BOOST_INSTANCIATE_STIMULATION_TEMPLATE(r,data,x)		\
  template class data<BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerPoints>;	\
  template class data<BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerSubset>;

#define STIMULATION_REF_TEMPLATE_TOIMPLEMENT(data,type)                 \
  template <> void data<type>::stimulate                                \
  (type & cont, UInt stage)                                             \
  {                                                                     \
    LM_TOIMPLEMENT;                                                     \
  };                                                                    \
  template <> void data<type>::declareParams()                          \
  {                                                                     \
    LM_TOIMPLEMENT;                                                     \
  };


#define BOOST_INSTANCIATE_STIMULATION_REF_TEMPLATE_TOIMPLEMENT(r,data,x) \
  STIMULATION_REF_TEMPLATE_TOIMPLEMENT(data,                            \
                                       BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerPoints) \
  STIMULATION_REF_TEMPLATE_TOIMPLEMENT(data,                            \
                                       BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerSubset)

#define DECLARE_STIMULATION(obj,list)                                   \
  BOOST_PP_SEQ_FOR_EACH(BOOST_INSTANCIATE_STIMULATION_TEMPLATE,obj,list) \

#define DECLARE_STIMULATION_REFPOINT(data)			\
  template class data<ContainerArray<RefPointData> >;

#define DECLARE_STIMULATION_GENERIC_MESH(data)			\
  template class data<ContainerGenericMesh>;

#define DECLARE_STIMULATION_REF_TOIMPLEMENT(obj,list)                   \
  BOOST_PP_SEQ_FOR_EACH(BOOST_INSTANCIATE_STIMULATION_REF_TEMPLATE_TOIMPLEMENT,obj,list)

#define DECLARE_STIMULATION_REFPOINT_TOIMPLEMENT(data)              \
  template <> void data<ContainerArray<RefPointData> >::stimulate   \
  (ContainerArray<RefPointData> & cont, UInt stage) {LM_TOIMPLEMENT;}   \
  template <> void data<ContainerArray<RefPointData> >::declareParams() \
  {LM_TOIMPLEMENT;}

#define DECLARE_STIMULATION_GENERIC_MESH_TOIMPLEMENT(data)              \
  template <> void data<ContainerGenericMesh>::stimulate   \
  (ContainerGenericMesh & cont, UInt stage) {LM_TOIMPLEMENT;} \
  template <> void data<ContainerGenericMesh>::declareParams() \
  {LM_TOIMPLEMENT;}



/* -------------------------------------------------------------------------- */
//file generated by CMake
#include "stimulation_ref_input_list.hh"
#include "stimulation_real_input_list.hh"
/* -------------------------------------------------------------------------- */
#define LIST_STIMULATION			\
  LIST_STIMULATION_REF_INPUT
/* -------------------------------------------------------------------------- */

#endif /* __LIBMULTISCALE_STIMULATION_HH__ */
