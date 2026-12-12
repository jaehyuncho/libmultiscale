/**
 * @file   lib_bridging.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Sun Jan 06 01:16:34 2013
 *
 * @brief  Macro to boost coupling instanciation of templates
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

#ifndef __LIBMULTISCALE_LIB_BRIDGING_HH__
#define __LIBMULTISCALE_LIB_BRIDGING_HH__
/* -------------------------------------------------------------------------- */
#include <boost/preprocessor.hpp>
#include "for_each2.hpp"
/* -------------------------------------------------------------------------- */
#define BOOST_PRINT3(...) __VA_ARGS__
#define BOOST_PRINT2(x) BOOST_PRINT3 x
#define BOOST_PRINT(x) BOOST_PRINT2(x)
/* -------------------------------------------------------------------------- */


#define DECLARE_OBJ_TEMPLATE(obj,classMD,classFE,d1,d2)\
  BOOST_PRINT( \
  BOOST_PP_IF( \
  BOOST_PP_EQUAL(d1,d2),					\
  (template class obj<classMD,classFE,d1>;)\
  , ()))

#define BOOST_DECLARE_MESH_TEMPLATE(r,data,x)				\
  DECLARE_OBJ_TEMPLATE(BOOST_PP_TUPLE_ELEM(2,0,data),			\
                       BOOST_PP_TUPLE_ELEM(3,0,BOOST_PP_TUPLE_ELEM(2,1,data)), \
                       BOOST_PP_TUPLE_ELEM(3,0,x),			\
                       BOOST_PP_TUPLE_ELEM(3,1,BOOST_PP_TUPLE_ELEM(2,1,data)), \
                       BOOST_PP_TUPLE_ELEM(3,1,x))

#define BOOST_DECLARE_MESH_LOOP(r,obj,model) \
BOOST_PP_SEQ_FOR_EACH2(BOOST_DECLARE_MESH_TEMPLATE,(obj,model),LIST_CONTINUUM_MODEL)

#define BOOST_DECLARE_DD_TEMPLATE(r,data,x)				\
  DECLARE_OBJ_TEMPLATE(BOOST_PP_TUPLE_ELEM(2,0,data),			\
                       BOOST_PP_TUPLE_ELEM(3,0,x),			\
                       BOOST_PP_TUPLE_ELEM(3,0,BOOST_PP_TUPLE_ELEM(2,1,data)), \
                       BOOST_PP_TUPLE_ELEM(3,1,x),			\
                       BOOST_PP_TUPLE_ELEM(3,1,BOOST_PP_TUPLE_ELEM(2,1,data)))

#define BOOST_DECLARE_DD_LOOP(r,obj,x) \
BOOST_PP_SEQ_FOR_EACH2(BOOST_DECLARE_DD_TEMPLATE,(obj,x),LIST_DD_MODEL)

#define DECLARE_ATOMIC_CONTINUUM_TEMPLATE(obj) BOOST_PP_SEQ_FOR_EACH(BOOST_DECLARE_MESH_LOOP,obj,LIST_ATOM_MODEL)
#define DECLARE_DD_CONTINUUM_TEMPLATE(obj) BOOST_PP_SEQ_FOR_EACH(BOOST_DECLARE_MESH_LOOP,obj,LIST_DD_MODEL)
#define DECLARE_DD_ATOMIC_TEMPLATE(obj) BOOST_PP_SEQ_FOR_EACH(BOOST_DECLARE_DD_LOOP,obj,LIST_ATOM_MODEL)


/* special case for bridging object */

#define DECLARE_BRIDGING_TEMPLATE(obj,containerP,containerM,d1,d2) \
  BOOST_PRINT( \
  BOOST_PP_IF( \
  BOOST_PP_EQUAL(d1,d2),					\
  (template class obj<containerP,containerM,d1>;) \
  , ()))

#define BOOST_DECLARE_ATOMIC_BRIDGING_MESH_TEMPLATE(r,data,x) \
DECLARE_BRIDGING_TEMPLATE(BOOST_PP_TUPLE_ELEM(2,0,data), \
BOOST_PP_TUPLE_ELEM(3,0,BOOST_PP_TUPLE_ELEM(2,1,data))::ContainerAtoms, \
BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerPoints, \
BOOST_PP_TUPLE_ELEM(3,1,x), \
BOOST_PP_TUPLE_ELEM(3,1,BOOST_PP_TUPLE_ELEM(2,1,data)) \
)
#define BOOST_DECLARE_ATOMIC_BRIDGING_MESH_LOOP(r,obj,x) \
  BOOST_PP_SEQ_FOR_EACH2(BOOST_DECLARE_ATOMIC_BRIDGING_MESH_TEMPLATE,(obj,x),LIST_CONTINUUM_MODEL)

#define BOOST_DECLARE_CONTINUUM_BRIDGING_ATOMIC_TEMPLATE(r,data,x) \
DECLARE_BRIDGING_TEMPLATE(BOOST_PP_TUPLE_ELEM(2,0,data),		\
BOOST_PP_TUPLE_ELEM(3,0,BOOST_PP_TUPLE_ELEM(2,1,data))::ContainerPoints, \
BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerAtoms, \
BOOST_PP_TUPLE_ELEM(3,1,x), \
BOOST_PP_TUPLE_ELEM(3,1,BOOST_PP_TUPLE_ELEM(2,1,data)) \
)

#define BOOST_DECLARE_CONTINUUM_BRIDGING_ATOMIC_LOOP(r,obj,x) \
  BOOST_PP_SEQ_FOR_EACH2(BOOST_DECLARE_CONTINUUM_BRIDGING_ATOMIC_TEMPLATE,(obj,x),LIST_ATOM_MODEL)


#define BOOST_DECLARE_DD_BRIDGING_MESH_TEMPLATE(r,data,x) \
DECLARE_BRIDGING_TEMPLATE(BOOST_PP_TUPLE_ELEM(2,0,data), \
BOOST_PP_TUPLE_ELEM(3,0,BOOST_PP_TUPLE_ELEM(2,1,data))::ContainerPoints, \
BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerPoints, \
BOOST_PP_TUPLE_ELEM(3,1,x), \
BOOST_PP_TUPLE_ELEM(3,1,BOOST_PP_TUPLE_ELEM(2,1,data)) \
)
// DECLARE_BRIDGING_TEMPLATE(BOOST_PP_TUPLE_ELEM(2,0,data),
// BOOST_PP_TUPLE_ELEM(3,0,BOOST_PP_TUPLE_ELEM(2,1,data))::ContainerSources,
// BOOST_PP_TUPLE_ELEM(3,0,x)::ContainerPoints,
// BOOST_PP_TUPLE_ELEM(3,1,x),
// BOOST_PP_TUPLE_ELEM(3,1,BOOST_PP_TUPLE_ELEM(2,1,data))
// )

#define BOOST_DECLARE_DD_BRIDGING_MESH_LOOP(r,obj,x) \
BOOST_PP_SEQ_FOR_EACH2(BOOST_DECLARE_DD_BRIDGING_MESH_TEMPLATE,(obj,x),LIST_CONTINUUM_MODEL)


#define DECLARE_BRIDGING_ATOMIC_CONTINUUM_TEMPLATE(obj) BOOST_PP_SEQ_FOR_EACH(BOOST_DECLARE_ATOMIC_BRIDGING_MESH_LOOP,obj,LIST_ATOM_MODEL)
#define DECLARE_BRIDGING_CONTINUUM_ATOMIC_TEMPLATE(obj) BOOST_PP_SEQ_FOR_EACH(BOOST_DECLARE_CONTINUUM_BRIDGING_ATOMIC_LOOP,obj,LIST_CONTINUUM_MODEL)
#define DECLARE_BRIDGING_DD_CONTINUUM_TEMPLATE(obj) BOOST_PP_SEQ_FOR_EACH(BOOST_DECLARE_DD_BRIDGING_MESH_LOOP,obj,LIST_DD_MODEL)


#endif /* __LIBMULTISCALE_LIB_BRIDGING_HH__ */
