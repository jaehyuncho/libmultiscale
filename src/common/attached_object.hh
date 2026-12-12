/**
 * @file   attached_object.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:40:22 2014
 *
 * @brief  This object is used to describe objects attached to containers of references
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

#ifndef __LIBMULTISCALE_ATTCHED_OBJECT_HH__
#define __LIBMULTISCALE_ATTCHED_OBJECT_HH__
/* -------------------------------------------------------------------------- */
#include "pack_buffer.hh"
/* -------------------------------------------------------------------------- */


__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */


class AttachedObject {

public: 

  virtual ~AttachedObject(){};

  virtual void packData(UInt index,PackBuffer & buffer,UInt toproc)=0;
  virtual void unpackData(UInt index,PackBuffer & buffer,UInt fromproc)=0;
  virtual void moveAttachedValues(UInt i_src,UInt i_dest)=0;
  virtual void resize(UInt sz) {LM_TOIMPLEMENT;};
};

/* -------------------------------------------------------------------------- */
template <typename T>
class AttachedVector : public AttachedObject {

public:
  
  AttachedVector(std::vector<T> & vector, UInt nb_components):
    AttachedObject(),v(vector),stride(nb_components){};

  virtual ~AttachedVector(){};

  void packData(UInt index,PackBuffer & buffer,UInt proc){
    for (UInt i = 0 ; i < stride ; ++i){
      buffer << v[stride*index+i];
    }
  }
  void unpackData(UInt index,PackBuffer & buffer,UInt proc){
    if (index*stride >= v.size()) v.resize(stride*(index+1));
    for (UInt i = 0 ; i < stride ; ++i){
      buffer >> v[stride*index+i];
    }
  }
  void moveAttachedValues(UInt i_src,UInt i_dest){
    for (UInt i = 0 ; i < stride ; ++i){
      v[stride*i_dest+i] = v[stride*i_src+i];
    }
  }

  void resize(UInt sz){
    DUMP(&v << " resizes from " << v.size()
	 << " to " << sz*stride,DBG_DETAIL);

    v.resize(sz*stride);
  }

  std::vector<T> & getV(){return v;};
  
private :
  std::vector<T> & v;
  UInt stride;
};
/* -------------------------------------------------------------------------- */



__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_ATTCHED_OBJECT_HH__ */
