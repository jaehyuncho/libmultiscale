/**
 * @file   container_md1d.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Thu Jul 24 14:21:58 2014
 *
 * @brief  Generic container of references for the MD1D model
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

#ifndef __LIBMULTISCALE_CONTAINER_MD1D_HH__
#define __LIBMULTISCALE_CONTAINER_MD1D_HH__
/* -------------------------------------------------------------------------- */
#include "container.hh"
#include "ref_atom_md1d.hh"
//#include "reference_manager_md1d.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */
class ReferenceManagerMD1D;
/* -------------------------------------------------------------------------- */



/**
 * Class ContainerMD1D
 * 
 */
class ContainerMD1D : public Container_base<RefMD1D>{

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
public:

  friend class DomainMD1D;

  class iterator;

  static const UInt Dim = 1;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  
  ContainerMD1D();
  ~ContainerMD1D(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  iterator getIterator(DOFType dt = dt_local);
  RefMD1D & get(UInt index);
  UInt nbElem(DOFType dt = dt_local);
  void setDofs(std::vector<DOF> & dofs);
  //  virtual ReferenceManagerMD1D & getRefManager(){return *refmanager;}
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  
 protected:
  
  std::vector<DOF> * dofs;
  
  //! reference manager object
  //  ReferenceManagerMD1D * refmanager;
};

/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__
#include "iterator_md1d.hh"
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */

inline ContainerMD1D::ContainerMD1D():
  Container_base<RefMD1D>(){
  dofs = NULL;
}

/* -------------------------------------------------------------------------- */

inline UInt ContainerMD1D::nbElem(DOFType dt){
  if (!dofs) return 0;
  return dofs->size();
}

/* -------------------------------------------------------------------------- */

inline void ContainerMD1D::setDofs(std::vector<DOF> & dofs){
  this->dofs = &dofs;
}

/* -------------------------------------------------------------------------- */

inline ContainerMD1D::iterator ContainerMD1D::getIterator(DOFType dt){
  ContainerMD1D::iterator it(*this);
  return it;
}
/* -------------------------------------------------------------------------- */

inline RefMD1D & ContainerMD1D::get(UInt index){
  LM_ASSERT(dofs,"dof vector was not initialized");
  RefMD1D * ptr = new RefMD1D(*dofs);
  ptr->index_atom = index;
  return *ptr;
}
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_CONTAINER_MD1D_HH__ */
