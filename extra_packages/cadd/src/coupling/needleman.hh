/**
 * @file   needleman.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 *
 * @date   Wed Jan 15 17:00:43 2014
 *
 * @brief  Needleman style discrete dislocation coupler between DD and FEM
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

#ifndef NEEDLEMAN_H
#define NEEDLEMAN_H
/* -------------------------------------------------------------------------- */
//#define CONTINUFLAG 1
//#define DISLOFLAG 2
/* -------------------------------------------------------------------------- */
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "coupling_dd_continuum.hh"
#include "bridging.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename DomainDD, typename DomainC,UInt Dim>
  class Needleman : public CouplingDDContinuum<DomainDD,DomainC,Dim> {

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */


 public:

  typedef CouplingDDContinuum<DomainDD,DomainC,Dim> Parent;

  typedef typename DomainDD::RefNode RefDDNode;
  typedef typename DomainDD::ContainerNodes ContainerDDNodes;
  typedef typename DomainDD::ContainerPoints ContainerDD;
  typedef typename DomainDD::IteratorNodes IteratorDDNodes;

  typedef typename DomainDD::RefSource RefDDSource;
  typedef typename DomainDD::ContainerSources ContainerDDSources;
  typedef typename DomainDD::IteratorSources IteratorDDSources;

  typedef typename DomainC::RefElem RefElem;
  typedef typename DomainC::RefNode RefNode;
  typedef typename DomainC::_Vec_ _Vec_;
  typedef typename DomainC::ContainerPoints ContainerMesh;
  typedef typename DomainC::ContainerElems ContainerElems;
  typedef typename DomainC::IteratorElems IteratorElems;
  typedef typename DomainC::ContainerNodes ContainerNodes;
  typedef typename DomainC::IteratorNodes IteratorNodes;

  typedef ContainerArray<RefDDNode> ContainerDDNodesSubset;
  typedef ContainerArray<RefDDSource> ContainerDDSourcesSubset;
  typedef ContainerArray<RefNode> ContainerNodesSubset;
  typedef ContainerArray<RefElem>  ContainerElemsSubset;

  typedef typename ContainerArray<RefNode>::iterator IteratorNodesSubset;
  typedef typename ContainerArray<RefElem>::iterator IteratorElemsSubset;
  typedef typename ContainerArray<RefDDNode>::iterator IteratorDDNodesSubset;
  typedef typename ContainerArray<RefDDSource>::iterator IteratorDDSourcesSubset;


  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

  Needleman<DomainDD,DomainC,Dim>(const std::string & name,
				  DomainInterface & domA,DomainInterface & domC):
  CouplingDDContinuum<DomainDD,DomainC,Dim>(name,domA,domC),
    bridging_nodes("bridging:" + name,
		   this->domA.getContainer(),this->domC.getContainer())
    //,
    //    bridging_sources(this->domA.getContainerNodes(),this->domC.getContainer())
  {};

  ~Needleman(){
    clearAll();
  }

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  virtual void clearAll(){}

  void coupling(CouplingStage stage);
  void declareParams();
  void init();

 protected:

  void applyStressesOnNodes();
  void applyStressesOnSources();
  void recomputeBridgingInformationOnNodes();
  void applyBoundaryConditionToFEM();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */


  //! The bridging zone
  Bridging<ContainerDD,ContainerMesh,Dim> bridging_nodes;
  //Bridging<ContainerDDSources,ContainerMesh,Dim> bridging_sources;

};
/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__
#endif //NEEDLEMAN
