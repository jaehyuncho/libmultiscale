/**
 * @file   compute_extract_point.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 * @author Moseley Philip Arthur <philip.moseley@epfl.ch>
 *
 * @date   Thu Sep 18 16:13:19 2014
 *
 * @brief  This compute extract data from point-like references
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
#include "lib_md.hh"
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "compute_extract.hh"
#include "ref_point_data.hh"
#include "communicator.hh"
#include "filter_geometry.hh"
#include "container.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename Cont>
void ComputeExtract<Cont>::build(Cont & cont){

  static const UInt Dim = Cont::Dim;

  this->empty();

  switch(field){
  case _displacement: buildContainerField<Dim,_displacement>(cont);break;
  case _position0   : buildContainerField<Dim,_position0>(cont);break;
  case _position    : buildContainerField<Dim,_position>(cont);break;
  case _velocity    : buildContainerField<Dim,_velocity>(cont);break;
  case _force       : buildContainerField<Dim,_force>(cont);break;
  case _grouprank   : buildContainerField<1,_grouprank>(cont);break;
  case _epot        : buildContainerField<1,_epot>(cont);break;
  case _tag         : buildContainerField<1,_tag>(cont);break;
  default: LM_FATAL("unknown field type " << field);
  }
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
template <UInt Dim, FieldType ftype>
void ComputeExtract<Cont>::buildContainerField(Cont & cont){

  if (component >= 0)  this->setDim(1);
  else this->setDim(Dim);

  if(ftype==_grouprank){
    CommGroup group = cont.getCommGroup();
    Communicator &comm = Communicator::getCommunicator();
    this->add(comm.groupRank(lm_my_proc_id,group));
  }else{
    typename Cont::iterator it = cont.getIterator();
    typedef typename Cont::Ref RefPoint;

    for (RefPoint at = it.getFirst();!it.end();at = it.getNext()) {
      if (component >= 0)
        this->add(at.template field<ftype>(component));
      else
        for (UInt i = 0; i < Dim; ++i) {
          this->add(at.template field<ftype>(i));
        }
    }
  }
 
//  FilterGeometry fg =  new FilterGeometry(cont,3);

  this->name_computed.clear();
  for (UInt i = 0; i < Dim; ++i) {
    std::stringstream field_name;
    field_name << ftype << i;
    this->name_computed.push_back(field_name.str());
  }
}
/* -------------------------------------------------------------------------- */
DECLARE_COMPUTE_REF(ComputeExtract,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputeExtract,LIST_DD_MODEL);
DECLARE_COMPUTE_REFPOINT(ComputeExtract);
DECLARE_COMPUTE_GENERIC_MESH(ComputeExtract);
__END_LIBMULTISCALE__
