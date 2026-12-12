/**
 * @file   filter_geometry.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Thu Jul 24 14:22:22 2014
 *
 * @brief  This filter allows to select DOFs based on geometrical criteria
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

#include "lm_common.hh"
#include "lib_md.hh"
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "filter_geometry.hh"
#include "filter_manager.hh"
/* -------------------------------------------------------------------------- */


__BEGIN_LIBMULTISCALE__


/* -------------------------------------------------------------------------- */


/* LMDESC GEOM
   This filter allows to extract a set of points and/or
   elements contained in a provided geometry
*/

/* LMHERITANCE filter */

/* LMEXAMPLE
   FILTER topAtoms GEOM INPUT md GEOMETRY top
*/

/* -------------------------------------------------------------------------- */
template<typename Cont>
void FilterGeometry<Cont>::init() {
  std::vector<ComputeInterface*> computes_ptr;
  computes_ptr.resize(compute_list.size());
  for (UInt comp = 0; comp < compute_list.size(); ++comp) {
    FilterID id = compute_list[comp];
    ComputeInterface * my_compute
      = dynamic_cast<ComputeInterface*>(FilterManager::getManager().getObject(id));
    if (!my_compute)
      LM_FATAL("invalid compute passed to dumper text " << compute_list[0]);
    computes_ptr[comp] = my_compute;
    my_compute->build();
    ComputeCompatibility<> * out_compute = new ComputeCompatibility<>("",computes_ptr[comp]->getDim());
    out_computes.push_back(out_compute);
  }

  for (UInt comp = 0; comp < compute_list.size(); ++comp) {

    FilterID id = compute_list[comp];
    std::stringstream out_compute_name;
    out_compute_name << id << ":" << this->getID();

    this->out_computes[comp]->name_computed.push_back(out_compute_name.str());
    this->out_computes[comp]->setID(out_compute_name.str());
    this->out_computes[comp]->setDim(this->out_computes[comp]->getDim());
    FilterManager::getManager().addObject(out_computes[comp], false);   
  }
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
void FilterGeometry<Cont>::declareParams(){

  Filter<Cont>::declareParams();

  /* LMKEYWORD GEOMETRY
     Specify the geometry on which the filtering must proceed
  */
  this->parseKeyword("GEOMETRY",geom);

  /* LMKEYWORD CURRENT_POSITION
     Specify that the selection should be based on the
     current position as opposed to the initial position
  */
  this->parseTag("CURRENT_POSITION",current_position_flag,false);

  /* LMKEYWORD DONOTRESETBOUNDINGBOX
     Flag to use the bounding box of complete domain
  */
  this->parseTag("DONOTRESETBOUNDINGBOX",do_not_reset_boundingbox_flag,false);

  /* LMKEYWORD CENTROID
     Specify that the selection should be based on the
     centriod of the element
  */
  this->parseTag("CENTROID",centroid_flag,false);

  /* LMKEYWORD BASED_ON_NODES
     Specify that the selection should be based on the
     nodes of the element
  */
  this->parseTag("BASED_ON_NODES",based_on_nodes_flag,false);

  /* LMKEYWORD SORT
     Flag to sort the container elements
  */
  this->parseTag("SORT",sort_flag,false);

  /* LMKEYWORD DO_NOT_REGISTER
     used in point association
  */
  this->parseTag("DO_NOT_REGISTER", do_not_register,false);

  /* LMKEYWORD ADD_COMPUTE
     Add computes to input to filter
  */
  this->parseKeyword("ADD_COMPUTE",compute_list);

};


/* -------------------------------------------------------------------------- */
DECLARE_FILTER(FilterGeometry,LIST_ATOM_MODEL);
DECLARE_FILTER(FilterGeometry,LIST_DD_MODEL);
DECLARE_FILTER(FilterGeometry,LIST_CONTINUUM_MODEL);
DECLARE_FILTER_REFPOINT(FilterGeometry);
DECLARE_FILTER_GENERIC_MESH(FilterGeometry);

__END_LIBMULTISCALE__
