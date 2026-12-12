/**
 * @file   ref_point.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:40:22 2014
 *
 * @brief  This is the class for reference that are any reference using a point-like description should inheritate from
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

#ifndef __LIBMULTISCALE_REF_POINT_HH__
#define __LIBMULTISCALE_REF_POINT_HH__
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */

template <template <UInt d> class Parent, UInt Dim>
class RefPoint {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  RefPoint(){};
  virtual ~RefPoint(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  //! get the distance between the current reference and a point, pbc corrected
  template <bool pbc_x, bool pbc_y, bool pbc_z>
  inline Real computeDistance(const Real * pos_nd, Cube & bounding_box);

  //! get the distance between the current reference and a point
  inline Real computeDistance(const Real * pos_nd);

  //! get the initial distance between the current reference and a point, pbc corrected
  template <bool pbc_x, bool pbc_y, bool pbc_z>
  inline Real computeInitialDistance(const Real * pos_nd, Cube & bounding_box);

  //! get the initial distance between the current reference and a point
  inline Real computeInitialDistance(const Real * pos_nd);

  //! return the dof_type
  virtual DOFType getDOFType(){return dt_local_master;};

  

  
protected:

  //! compute the distance between points pbc corrected (internal)
  template <bool pbc_x, bool pbc_y, bool pbc_z>
  inline Real computeDistance(const Real * pos_at, Real * d_size, Real * d_size_half);

  //! compute the initial distance between points pbc corrected (internal)
  template <bool pbc_x, bool pbc_y, bool pbc_z>
  inline Real computeInitialDistance(const Real * pos_at,
				     Real * d_size, Real * d_size_half);


};

/* -------------------------------------------------------------------------- */

template <template <UInt d> class Parent, UInt Dim>
template <bool pbc_x, bool pbc_y, bool pbc_z>
inline Real RefPoint<Parent,Dim>::computeDistance(const Real * pos_at,
						  Real * d_size,
						  Real * d_inv_size_half){
  Real x[3];
  static_cast<Parent<Dim> *>(this)->getPositions(x);
  Real dx[Dim];
  Real d2 = 0.0;
  for (UInt i = 0; i < Dim; ++i) {
    dx[i]= x[i] - pos_at[i];
    if ((pbc_x && i == 0) ||
	(pbc_y && i == 1) ||
	(pbc_z && i == 2)){
      int offset = static_cast<int>(dx[i]*d_inv_size_half[i]);
      dx[i] -= offset*d_size[i];
    }
    d2 += dx[i]*dx[i];
  }
  return d2;
}
/* -------------------------------------------------------------------------- */

template <template <UInt d> class Parent, UInt Dim>
template <bool pbc_x, bool pbc_y, bool pbc_z>
inline Real RefPoint<Parent,Dim>::computeInitialDistance(const Real * pos_at,
							 Real * d_size,
							 Real * d_inv_size_half){
  Real x[3];
  static_cast<Parent<Dim> *>(this)->getPositions0(x);
  Real dx[Dim];
  Real d2 = 0.0;
  for (UInt i = 0; i < Dim; ++i) {
    dx[i]= x[i] - pos_at[i];
    if ((pbc_x && i == 0) ||
	(pbc_y && i == 1) ||
	(pbc_z && i == 2)){
      int offset = static_cast<int>(dx[i]*d_inv_size_half[i]);
      dx[i] -= offset*d_size[i];
    }
    d2 += dx[i]*dx[i];
  }
  return d2;
}
/* -------------------------------------------------------------------------- */

template <template <UInt d> class Parent, UInt Dim>
template <bool pbc_x, bool pbc_y, bool pbc_z>
inline Real RefPoint<Parent,Dim>::computeDistance(const Real * pos_at, Cube & bounding_box){
  return computeDistance<pbc_x,pbc_y,pbc_z>(pos_at,
					    bounding_box.getSize(),
					    bounding_box.getInvSizeHalf());
}
/* -------------------------------------------------------------------------- */
template <template <UInt d> class Parent, UInt Dim>
template <bool pbc_x, bool pbc_y, bool pbc_z>
inline Real RefPoint<Parent,Dim>::computeInitialDistance(const Real * pos_at,
						 Cube & bounding_box){
  return computeInitialDistance<pbc_x,pbc_y,pbc_z>(pos_at,
						bounding_box.getSize(),
						bounding_box.getInvSizeHalf());
}
/* -------------------------------------------------------------------------- */

template <template <UInt d> class Parent, UInt Dim>
inline Real RefPoint<Parent,Dim>::computeInitialDistance(const Real * pos_at){
  return this->computeInitialDistance<false,false,false>(pos_at,NULL,NULL);
}
/* -------------------------------------------------------------------------- */

template <template <UInt d> class Parent, UInt Dim>
inline Real RefPoint<Parent,Dim>::computeDistance(const Real * pos_at){
  return this->computeDistance<false,false,false>(pos_at,NULL,NULL);
}
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_REF_POINT_HH__ */
