/**
 * @file   container_dd.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Thu Jul 24 14:21:58 2014
 *
 * @brief  Generic container for DD DOFs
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

#ifndef __LIBMULTISCALE_CONTAINER_DD_HH__
#define __LIBMULTISCALE_CONTAINER_DD_HH__
/* -------------------------------------------------------------------------- */
#include "container.hh"
#include "container_array.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__


template <typename ContNodes, typename ContSources,typename ContObstacles>
class ContainerDD : public Container_base<typename ContNodes::Ref> {
  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */

public:

  typedef ContNodes ContainerNodes;
  typedef ContSources ContainerSources;
  typedef ContObstacles ContainerObstacles;

  typedef typename ContNodes::iterator iterator;
  typedef typename ContSources::iterator iteratorSources;
  typedef typename ContObstacles::iterator iteratorObstacles;

  typedef typename ContNodes::Ref Ref;
  typedef typename ContSources::Ref RefSource;
  typedef typename ContObstacles::Ref RefObstacle;

  typedef ContainerDD<ContainerArray<Ref>, ContainerArray<RefSource>,
		      ContainerArray<RefObstacle> > ContainerSubset;

  static const UInt Dim = Ref::Dim; 

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  iterator getIterator(DOFType dt = dt_local){return container_nodes->getIterator(dt);};

  ContainerDD(ContNodes & cN, ContSources & cS, ContObstacles & cO);
  ContainerDD();
  virtual ~ContainerDD();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  void incRelease(){
    Container_base<typename ContNodes::Ref>::incRelease();
    container_nodes->incRelease();
    container_sources->incRelease();
    container_obstacles->incRelease();
  };

  void setRelease(UInt rel){
    Container_base<typename ContNodes::Ref>::setRelease(rel);
    container_nodes->setRelease(rel);
    container_sources->setRelease(rel);
    container_obstacles->setRelease(rel);
  };


  operator ContainerNodes & (){
    LM_FATAL("silent conversion from ContainerDD to ContainerNode is not allowed");
    return *container_nodes;
  }

  void empty(){
    container_nodes->empty();
    container_sources->empty();
    container_obstacles->empty();
  }


  std::vector<Ref> & getArray(){
    return getContainerNodes().getArray();
  }

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:

  ContNodes & getContainerNodes(){return *container_nodes;};
  ContSources & getContainerSources(){return *container_sources;};
  ContObstacles & getContainerObstacles(){return *container_obstacles;};

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:

  ContNodes * container_nodes;
  ContSources * container_sources;
  ContObstacles * container_obstacles;
};

/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources, typename ContObstacles>
ContainerDD<ContNodes,ContSources, ContObstacles>::ContainerDD(ContNodes & cN, 
							       ContSources & cS, 
							       ContObstacles & cO):
  container_nodes(&cN),container_sources(&cS), 
  container_obstacles(&cO) {

}
/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources, typename ContObstacles>
ContainerDD<ContNodes,ContSources, ContObstacles>::ContainerDD():
  container_nodes(new ContNodes()),container_sources(new ContSources()),
  container_obstacles(new ContObstacles()) {
}
/* -------------------------------------------------------------------------- */

template <typename ContNodes, typename ContSources, typename ContObstacles>
ContainerDD<ContNodes,ContSources, ContObstacles>::~ContainerDD(){

}
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__


#endif /* __LIBMULTISCALE_CONTAINER_DD_HH__ */
