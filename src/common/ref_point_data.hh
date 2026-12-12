/**
 * @file   ref_point_data.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:40:22 2014
 *
 * @brief  This is the class for reference that are simple points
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

#ifndef __LIBMULTISCALE_REF_POINT_DATA_HH__
#define __LIBMULTISCALE_REF_POINT_DATA_HH__
/* -------------------------------------------------------------------------- */
#include "cube.hh"
#include "container_array.hh"
#include "ref_point.hh"

/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */

class RefPointData;
/* -------------------------------------------------------------------------- */

class UnusableDomain {

public:

  typedef ContainerArray<RefPointData> ContainerPoints;

public:

  ContainerArray<RefPointData> & getContainer(){
    LM_TOIMPLEMENT;
  }
};
/* -------------------------------------------------------------------------- */


#define DECLARE_ACCESSOR(name, func)		\
  inline void get##name(Real * x){		\
    for (UInt i = 0; i < 3; ++i) {		\
      x[i] = func(i);				\
    }						\
  }

#define TO_IMPLEMENT_ACCESSOR(type_ret,name,params)	\
  virtual type_ret name(params){LM_TOIMPLEMENT;};

class RefPointData{

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */

public:

  typedef UnusableDomain Domain;

  static const UInt Dim = 3;
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  RefPointData(){};
  virtual ~RefPointData(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  static const UInt dim = 3;

  Real & position0(UInt i){return pos[i];};
  Real & position(UInt i){return pos[i];};
  TO_IMPLEMENT_ACCESSOR(Real &,velocity,UInt i);
  TO_IMPLEMENT_ACCESSOR(Real&,displacement,UInt i);
  TO_IMPLEMENT_ACCESSOR(Real&,force,UInt i);
  TO_IMPLEMENT_ACCESSOR(Real&,stress,UInt i);
  TO_IMPLEMENT_ACCESSOR(Real&,mass, );
  TO_IMPLEMENT_ACCESSOR(Real&,getEPot, );
  TO_IMPLEMENT_ACCESSOR(Real&,charge, );
  TO_IMPLEMENT_ACCESSOR(Real&,alpha, );
  TO_IMPLEMENT_ACCESSOR(Real&,electronic_density, );
  TO_IMPLEMENT_ACCESSOR(UInt&,tag, );

  UInt & id(){return index;};
  UInt & getIndex(){return index;};

  DECLARE_ACCESSOR(Positions,  position);
  DECLARE_ACCESSOR(Positions0, position0);
  DECLARE_ACCESSOR(Velocities, velocity);
  DECLARE_ACCESSOR(Displacements, displacement);

  virtual Real & appliedForce(UInt coord){LM_TOIMPLEMENT;}
  virtual Real & temperature(){LM_TOIMPLEMENT;};
  virtual Real & temperatureVar(){LM_TOIMPLEMENT;};
  virtual Real & capacity(){LM_TOIMPLEMENT;};
  virtual Real & heatRate(){LM_TOIMPLEMENT;};
  virtual Real & externalHeatRate(){LM_TOIMPLEMENT;};
  virtual bool & boundary(UInt coord){LM_TOIMPLEMENT;};
  
  template<FieldType ftype> Real &  field(UInt i){
    if(ftype == _position){
      return this->pos[i];
    }else{
      LM_TOIMPLEMENT;
    }
  };

  template <bool pbc_x, bool pbc_y, bool pbc_z>
  inline Real computeInitialDistance(const Real * pos_at, Cube & bounding_box)
  {LM_TOIMPLEMENT;};

  template <bool pbc_x, bool pbc_y, bool pbc_z>
  inline Real computeDistance(const Real * pos_at, Cube & bounding_box)
  {LM_TOIMPLEMENT;};

  inline Real computeInitialDistance(const Real * pos_at)
  {LM_TOIMPLEMENT;};


  template <FieldType ftype>
  inline void getField(Real * x){
    for (UInt i = 0; i < 3; ++i) {
      x[i] = field<ftype>(i);
    }
  };


  inline bool operator == (RefPointData & ref){
    return (ref.index == index);
  };

  template <typename Ref>
  RefPointData & operator =(Ref & r){
    for (UInt i = 0; i < Ref::Dim; ++i) {
      this->pos[i] = r.position(i);
    }
    return *this;
  };

  //! return the dof_type
  virtual DOFType getDOFType(){return dt_local;};

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:

  UInt index;
  Real pos[3];

};

#undef DECLARE_ACCESSOR
/* -------------------------------------------------------------------------- */

inline std::ostream& operator << (std::ostream& os,RefPointData &ref){
  UInt n = ref.id();

  os << "Point Data reference : " << n
     << " [P] " << ref.position(0) << " " << ref.position(1) << " " << ref.position(2);
  return os;
}
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_REF_POINT_DATA_HH__ */
