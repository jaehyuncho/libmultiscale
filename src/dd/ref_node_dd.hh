/**
 * @file   ref_node_dd.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 * @author Max Hodapp <max.hodapp@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 *
 * @date   Fri Nov 15 14:49:04 2013
 *
 * @brief  Generic reference to DD nodes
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

#ifndef __LIBMULTISCALE_REF_NODE_DD_HH__
#define __LIBMULTISCALE_REF_NODE_DD_HH__
/* -------------------------------------------------------------------------- */
#define DECLARE_ACCESOR(name, func)		\
  inline void get##name(Real * x){		\
    for (UInt i = 0; i < Dim; ++i) {		\
      x[i] = func(i);				\
    }						\
  }

/* -------------------------------------------------------------------------- */
#include "ref_point.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */

template <UInt Dim> class RefDDNode;
/* -------------------------------------------------------------------------- */


template <UInt Dim,FieldType ftype>
class AccessorDDNodalDof {
  
public:
  
  AccessorDDNodalDof(RefDDNode<Dim> & nd, UInt i);

  
  inline operator Real() const{return nd;}

  template <typename T> inline Real & operator =(const T & val){
    nd = val;
    return nd;
  }

  template <typename T> inline Real & operator +=(const T & val){
    nd += val;
    return nd;
  }

private:
  
  Real & nd;
};

/* -------------------------------------------------------------------------- */


/**
 * Class Refnode
 *
 */
template <UInt Dim>
class RefDDNode : public RefPoint<RefDDNode,Dim>
{
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

 public:

  virtual ~RefDDNode(){};

  RefDDNode(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  virtual Real & position(UInt i)=0;
  virtual Real & prev_position(UInt i)=0;
  virtual Real & position0(UInt i)=0;
  virtual Real & burgersVectorX(UInt n)=0;
  virtual Real & burgersVectorY(UInt n)=0;
  virtual Real & burgersVectorZ(UInt n)=0;
  virtual Real & force(UInt i)=0;
  virtual Real & stress(UInt i)=0;
  virtual Real getEPot(){LM_TOIMPLEMENT;};

  virtual Real & getNeighborNodeCoord(UInt n, UInt i)=0;
  virtual int  & getNeighborNodeIndex(UInt n)=0;
  //virtual int  & isNeighborNodeSlave(UInt n)=0;
  virtual int  & getNbrNeighborsOfNeighbor(UInt n)=0;

  virtual int  & numNbrsIndexNode(UInt idx)=0;
  Real & mass(){LM_FATAL("this function does not exist for Dislocation dynamics models");};
  Real & velocity(UInt i){LM_FATAL("this function does not exist for Dislocation dynamics models");};
  Real & displacement(UInt i){LM_FATAL("this function does not exist for Dislocation dynamics models");};
  UInt getIndex(){LM_FATAL("this function does not exist for Dislocation dynamics models");};
  template<FieldType ftype> AccessorDDNodalDof<Dim,ftype> field(UInt i);

  DECLARE_ACCESOR(Positions,  position);
  DECLARE_ACCESOR(Positions0, position0);
  DECLARE_ACCESOR(BurgersVectorX,  burgersVectorX);
  DECLARE_ACCESOR(BurgersVectorY,  burgersVectorY);
  DECLARE_ACCESOR(BurgersVectorZ,  burgersVectorZ);
  DECLARE_ACCESOR(Velocities, velocity);
  DECLARE_ACCESOR(Displacements, displacement);

  template <FieldType ftype>
  inline void getField(Real * x){	       
    for (UInt i = 0; i < Dim; ++i) {	       
      x[i] = field<ftype>(i);			       
    }					       
  };
  
  /* Method - data structure */
  
  // Get nodex index
  virtual void getIndexes( int &n ) = 0; 
  // Get nbr of neighbors
  virtual UInt getNbrOfNeighs() = 0;
  // Get index of the n-th neighbor
  // virtual void getNeighIdx (int &idxNh_neigh, const int n ) = 0;
  
  
public:

  static const UInt dim = Dim;
};

/* -------------------------------------------------------------------------- */


template <UInt Dim>
class RefDDSource
{

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

 public:

  virtual ~RefDDSource(){};

  RefDDSource(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  virtual Real & position(UInt i)=0;
  virtual Real & position0(UInt i)=0;
  virtual Real & burgersVectorX(UInt i)=0;
  virtual Real & burgersVectorY(UInt i)=0;
  virtual Real & burgersVectorZ(UInt i)=0;
  virtual Real & stress(UInt i)=0;
  virtual Real getEPot(){LM_TOIMPLEMENT;};

public:

  static const UInt dim = Dim;
};

template <UInt Dim>
class RefDDObstacle
{
 public:

  virtual ~RefDDObstacle(){};

  RefDDObstacle(){};

  virtual Real & position(UInt i)=0;
  virtual Real & position0(UInt i)=0;
  virtual Real & burgersVectorX(UInt i)=0;
  virtual Real & burgersVectorY(UInt i)=0;
  virtual Real & burgersVectorZ(UInt i)=0;
  virtual Real & stress(UInt i)=0;

  virtual Real getEPot(){LM_TOIMPLEMENT;};

public:

  static const UInt dim = Dim;
};

template <UInt Dim>
class RefDDDisplacement
{
 public:

  virtual ~RefDDDisplacement(){};

  RefDDDisplacement(){};

  virtual Real & position(UInt i)=0;
  virtual Real & position0(UInt i)=0;
  virtual Real & burgersVectorX(UInt i)=0;
  virtual Real & burgersVectorY(UInt i)=0;
  virtual Real & burgersVectorZ(UInt i)=0;
  virtual Real & displacement(UInt i)=0;

public:

  static const UInt dim = Dim;
};

/* -------------------------------------------------------------------------- */
template <UInt Dim>
template <FieldType ftype>
AccessorDDNodalDof<Dim,ftype> RefDDNode<Dim>::field(UInt i){
  AccessorDDNodalDof<Dim,ftype> acc(*this,i);
  return acc;
}

/* -------------------------------------------------------------------------- */



template <UInt Dim,FieldType ftype>
inline AccessorDDNodalDof<Dim,ftype>::AccessorDDNodalDof(RefDDNode<Dim> & nd, UInt i):nd(nd.displacement(i)){
  LM_TOIMPLEMENT;
}
template <>
inline AccessorDDNodalDof<1,_position>::AccessorDDNodalDof(RefDDNode<1> & nd, UInt i):nd(nd.position0(i)){}
template <>
inline AccessorDDNodalDof<2,_position>::AccessorDDNodalDof(RefDDNode<2> & nd, UInt i):nd(nd.position0(i)){}
template <>
inline AccessorDDNodalDof<3,_position>::AccessorDDNodalDof(RefDDNode<3> & nd, UInt i):nd(nd.position0(i)){}
template <>
inline AccessorDDNodalDof<1,_position0>::AccessorDDNodalDof(RefDDNode<1> & nd, UInt i):nd(nd.position0(i)){}
template <>
inline AccessorDDNodalDof<2,_position0>::AccessorDDNodalDof(RefDDNode<2> & nd, UInt i):nd(nd.position0(i)){}
template <>
inline AccessorDDNodalDof<3,_position0>::AccessorDDNodalDof(RefDDNode<3> & nd, UInt i):nd(nd.position0(i)){}
// template <>
// inline AccessorDDNodalDof<1,_burgersVector>::AccessorDDNodalDof(RefDDNode<1> & nd, UInt i):nd(nd.burgersVector(i)){}
// template <>
// inline AccessorDDNodalDof<2,_burgersVector>::AccessorDDNodalDof(RefDDNode<2> & nd, UInt i):nd(nd.burgersVector(i)){}
// template <>
// inline AccessorDDNodalDof<3,_burgersVector>::AccessorDDNodalDof(RefDDNode<3> & nd, UInt i):nd(nd.burgersVector(i)){}
template <>
inline AccessorDDNodalDof<1,_displacement>::AccessorDDNodalDof(RefDDNode<1> & nd, UInt i):nd(nd.displacement(i)){}
template <>
inline AccessorDDNodalDof<2,_displacement>::AccessorDDNodalDof(RefDDNode<2> & nd, UInt i):nd(nd.displacement(i)){}
template <>
inline AccessorDDNodalDof<3,_displacement>::AccessorDDNodalDof(RefDDNode<3> & nd, UInt i):nd(nd.displacement(i)){}
template <>
inline AccessorDDNodalDof<1,_velocity>::AccessorDDNodalDof(RefDDNode<1> & nd, UInt i):nd(nd.velocity(i)){}
template <>
inline AccessorDDNodalDof<2,_velocity>::AccessorDDNodalDof(RefDDNode<2> & nd, UInt i):nd(nd.velocity(i)){}
template <>
inline AccessorDDNodalDof<3,_velocity>::AccessorDDNodalDof(RefDDNode<3> & nd, UInt i):nd(nd.velocity(i)){}
template <>
inline AccessorDDNodalDof<1,_force>::AccessorDDNodalDof(RefDDNode<1> & nd, UInt i):nd(nd.force(i)){}
template <>
inline AccessorDDNodalDof<2,_force>::AccessorDDNodalDof(RefDDNode<2> & nd, UInt i):nd(nd.force(i)){}
template <>
inline AccessorDDNodalDof<3,_force>::AccessorDDNodalDof(RefDDNode<3> & nd, UInt i):nd(nd.force(i)){}
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__
#endif /* __LIBMULTISCALE_REF_NODE_DD_HH__ */
