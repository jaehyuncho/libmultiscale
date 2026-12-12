/**
 * @file   domain_dd.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Fri Jul 11 15:47:44 2014
 *
 * @brief  Common mother for all DD domain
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

/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include "lib_dd.hh"
#include "lib_dumper.hh"
#include "lib_filter.hh"
#include "lib_stimulation.hh"
/* -------------------------------------------------------------------------- */
#include "filter_manager.hh"
#include "action_manager.hh"
#include "factory_multiscale_inline_impl.hh"
#include "geometry_manager.hh"
#include "domain_dd.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename ContNodes, typename ContSources,
	  typename ContObstacles, UInt Dim>
inline void DomainDD<ContNodes,ContSources,ContObstacles,Dim>
::connect(FilterManager & f){
  f.create<DomainDD<ContNodes,ContSources,ContObstacles,Dim> >(*this);
}
/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources,
	  typename ContObstacles, UInt Dim>
inline void DomainDD<ContNodes,ContSources,ContObstacles,Dim>::connect(ActionManager & f){
  f.create<DomainDD<ContNodes,ContSources,ContObstacles,Dim> >(*this);
}

/* -------------------------------------------------------------------------- */


template <typename ContNodes, typename ContSources, typename ContObstacles, UInt Dim>
ContNodes & DomainDD<ContNodes,ContSources,ContObstacles,Dim>::getContainerNodes(){
  Cube c;
  c.setDim(getDim());
  Communicator & comm = Communicator::getCommunicator();
  if (comm.amIinGroup(getGroupID())){
    getDomainDimensions(c);
    this->nodes.getBoundingBox() = c;
  }
  this->nodes.setCommGroup(getGroupID());
  return this->nodes;
}

/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources, typename ContObstacles, UInt Dim>
ContSources & DomainDD<ContNodes,ContSources,ContObstacles,Dim>::getContainerSources(){
  Cube c;
  c.setDim(getDim());
  if (Communicator::getCommunicator().amIinGroup(getGroupID())){
    getDomainDimensions(c);
    sources.getBoundingBox() = c;
  }
  sources.setCommGroup(getGroupID());
  return sources;
}

/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources, typename ContObstacles, UInt Dim>
ContObstacles & DomainDD<ContNodes,ContSources,ContObstacles,Dim>::getContainerObstacles(){
  Cube c;
  c.setDim(getDim());
  if (Communicator::getCommunicator().amIinGroup(getGroupID())){
    getDomainDimensions(c);
    obstacles.getBoundingBox() = c;
  }
  obstacles.setCommGroup(getGroupID());
  return obstacles;
}

/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources, typename ContObstacles, UInt Dim>
typename DomainDD<ContNodes,ContSources,ContObstacles,Dim>::ContainerPoints &
DomainDD<ContNodes,ContSources,ContObstacles,Dim>::getContainer(){
  Cube c;
  c.setDim(getDim());
  if (Communicator::getCommunicator().amIinGroup(getGroupID())){
    getDomainDimensions(c);
    dd_container.getBoundingBox() = c;
  }
  dd_container.setCommGroup(getGroupID());
  return dd_container;
}


/* -------------------------------------------------------------------------- */
template <typename ContNodes, typename ContSources, typename ContObstacles, UInt Dim>
Geometry & DomainDD<ContNodes,ContSources,ContObstacles,Dim>::
getGeom(){
  return *GeometryManager::getManager().getGeometry(this->geom);
}
/* -------------------------------------------------------------------------- */

/* LMDESC DomainDD
   This section describe the section that is associated
   with dislocation dynamics models. It is the starting
   point of every DD plugin.
*/

/* LMHERITANCE domain_interface */

template <typename ContNodes,
	  typename ContSources,
	  typename ContObstacles,
	  UInt Dim>

void DomainDD<ContNodes,ContSources, ContObstacles, Dim>::declareParams(){


  DomainInterface::declareParams();

  /* LMKEYWORD DOMAIN_GEOMETRY
     Specify the geometry/region describing the domain
  */
  this->parseKeyword("DOMAIN_GEOMETRY",geom);

}
/* -------------------------------------------------------------------------- */


#ifdef LIBMULTISCALE_USE_PARADIS
template class DomainDD<ContainerPARADISNode,DummySource,DummyObstacle,3>;
#endif
__END_LIBMULTISCALE__
