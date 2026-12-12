/**
 * @file   factory_multiscale_inline_impl.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Oct 28 19:23:14 2013
 *
 * @brief  This is the central factory for all the objects created through the parser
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

#include "stimulation.hh"
#include "filter.hh"
#include "dumper.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */
template <typename T,typename IT>
template <typename Obj>
void FactoryMultiScale<T,IT>::create(Obj & obj){
  LM_FATAL("what is this manager ?");
};

/* -------------------------------------------------------------------------- */
template <COutputType output_type,ActionType action_type>			

class FactoryMultiScaleTemplateProxy {		
  
public:						
  
  FactoryMultiScaleTemplateProxy(const std::string & obj_type_being_created,
				 const std::string & obj_id_being_created):			
    obj_type_being_created(obj_type_being_created),	
    obj_id_being_created(obj_id_being_created)		
  {};							

  template <typename Obj,typename Fact>
  void create(Obj & obj, Fact & factory){
    LM_FATAL("internal error");

  };				
  
  std::string obj_type_being_created;				
  std::string obj_id_being_created;			
};							


/* -------------------------------------------------------------------------- */




template <>
template <typename Obj>
void FactoryMultiScale<ActionInterface,ActionManager>::create(Obj & obj){
  
  if (obj_type_being_created == "NULL") return;
  
  if (obj_kind_being_created == at_stimulator) {
    FactoryMultiScaleTemplateProxy<Obj::output_type,at_stimulator> proxy(obj_type_being_created,
									 obj_id_being_created);
    proxy.create(obj,*this);
  }
  else if (obj_kind_being_created == at_dumper) {
    FactoryMultiScaleTemplateProxy<Obj::output_type,at_dumper> proxy(obj_type_being_created,
								     obj_id_being_created);
    proxy.create(obj,*this);
  }
}

/* -------------------------------------------------------------------------- */

template <>
template <typename Obj>
void FactoryMultiScale<FilterInterface,FilterManager>::create(Obj & obj){

  if (obj_type_being_created  == "NULL") return;

  if (obj_kind_being_created  == at_filter) {
    FactoryMultiScaleTemplateProxy<Obj::output_type,at_filter> proxy(obj_type_being_created,
								     obj_id_being_created);

    proxy.create(obj,*this);
  }
  else if (obj_kind_being_created  == at_compute) {
    FactoryMultiScaleTemplateProxy<Obj::output_type,at_compute> proxy(obj_type_being_created,
								      obj_id_being_created);
    
    proxy.create(obj,*this);
  }
}

/* -------------------------------------------------------------------------- */
#define BOOST_IF_ELSE(r,data,n,x)					\
  else if (obj_type_being_created ==					\
	   stringify_macro(BOOST_PP_TUPLE_ELEM(2,1,x))) {		\
    typedef BOOST_PP_TUPLE_ELEM(2,0,x)<typename Obj::Output> NewObj; 	\
    NewObj * _ptr = new NewObj(obj_id_being_created,obj);		\
    factory.addObject(_ptr);						\
    }

/* -------------------------------------------------------------------------- */

template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REF,at_stimulator>
::create(Obj & obj,Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_STIMULATION_REF_INPUT)
  else {
    LM_FATAL("Unknown/incompatible stimulator " << obj_type_being_created);
  }
};

/* -------------------------------------------------------------------------- */

template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REAL,at_stimulator>
::create(Obj & obj,Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_STIMULATION_REAL_INPUT)
  else {
    LM_FATAL("Unknown/incompatible stimulator(with another compute as input) "
	     << obj_type_being_created);
  }
};


/* -------------------------------------------------------------------------- */

template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REF,at_dumper>
::create(Obj & obj, Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_DUMPER_REF_INPUT)
  else {
    LM_FATAL("Unknown/incompatible dumper(with reference set as input) " 
	     << obj_type_being_created); 
  }
};
/* -------------------------------------------------------------------------- */

template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REAL,at_dumper>
::create(Obj & obj, Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_DUMPER_REAL_INPUT)
  else {
  LM_FATAL("Unknown/incompatible dumper(with another compute as input) " 
	   << obj_type_being_created); 
  }
};

/* -------------------------------------------------------------------------- */

template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REF,at_filter>
::create(Obj & obj, Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_FILTER)
  else {
    LM_FATAL("Unknown/incompatible filter " << obj_type_being_created);
  }
};
/* -------------------------------------------------------------------------- */
template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REF,at_compute>
::create(Obj & obj, Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_COMPUTE_REF_INPUT)
  else {
    LM_FATAL("Unknown/incompatible compute(with a reference set as input) " 
	     << obj_type_being_created);
  }
};
/* -------------------------------------------------------------------------- */
template <>
template <typename Obj,typename Fact>				
void FactoryMultiScaleTemplateProxy<OUTPUT_REAL,at_compute>
::create(Obj & obj, Fact & factory){
  if (1 == 2){}
  BOOST_PP_SEQ_FOR_EACH_I(BOOST_IF_ELSE,~,LIST_COMPUTE_REAL_INPUT)
  else {
    LM_FATAL("Unknown/incompatible compute(with another compute as input) " 
	     << obj_type_being_created);
  }
};

/* -------------------------------------------------------------------------- */
#undef BOOST_IF_ELSE
/* -------------------------------------------------------------------------- */



__END_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */
