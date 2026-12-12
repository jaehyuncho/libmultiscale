/**
 * @file   compute_periodic_position.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This computes periodic positions by correcting for PBC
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

#define TIMER
/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "compute_periodic_position.hh"
#include "compute_extract.hh"
#include "filter.hh"
#include <cmath>
#include "ref_point_data.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */


template <typename Cont>
void ComputePeriodicPosition<Cont>::build(Cont & cont){

  static const UInt Dim = Cont::Dim;

  if (this->pbc[0] == 0 && this->pbc[1] == 0 && this->pbc[2] == 0)
    buildWithPBC<Dim,false,false,false>(cont);

  if (this->pbc[0] == 1 && this->pbc[1] == 0 && this->pbc[2] == 0)
    buildWithPBC<Dim,true,false,false>(cont);

  if (this->pbc[0] == 1 && this->pbc[1] == 1 && this->pbc[2] == 0)
    buildWithPBC<Dim,true,true,false>(cont);

  if (this->pbc[0] == 1 && this->pbc[1] == 1 && this->pbc[2] == 1)
    buildWithPBC<Dim,true,true,true>(cont);

  if (this->pbc[0] == 1 && this->pbc[1] == 0 && this->pbc[2] == 1)
    buildWithPBC<Dim,true,false,true>(cont);

  if (this->pbc[0] == 0 && this->pbc[1] == 1 && this->pbc[2] == 0)
    buildWithPBC<Dim,false,true,false>(cont);

  if (this->pbc[0] == 0 && this->pbc[1] == 1 && this->pbc[2] == 1)
    buildWithPBC<Dim,false,true,true>(cont);

  if (this->pbc[0] == 0 && this->pbc[1] == 0 && this->pbc[2] == 1)
    buildWithPBC<Dim,false,false,true>(cont);
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
template <UInt Dim, bool pbc_x, bool pbc_y, bool pbc_z>
void ComputePeriodicPosition<Cont>::buildWithPBC(Cont & cont){

  this->setDim(Dim);

  this->empty();

  Cube & bbox = cont.getBoundingBox();
  Real * d_size          = bbox.getSize();
  const Quantity<Length,3> & xmin = bbox.getXmin();

  typename Cont::iterator it = cont.getIterator();
  typedef typename Cont::Ref RefPoint;

  UInt cpt = 0;
  DUMP("here is my geom " << bbox,DBG_DETAIL);
  DUMP("here is interesting info " << 
       d_size[0] << " " << d_size[1] << " " << d_size[2] << " " <<
       xmin[0] << " " << xmin[1] << " " << xmin[2],DBG_DETAIL);



  for (RefPoint at = it.getFirst();!it.end();at = it.getNext(), ++cpt) {

    Real position[3] = {0.0,0.0,0.0};
    at.getPositions(position);
    for (UInt i = 0; i < Dim; ++i) {
      if ((pbc_x && i == 0) ||
          (pbc_y && i == 1) ||
          (pbc_z && i == 2)){
        int offset = floor((position[i] - xmin[i]) / d_size[i]);
        position[i] -= offset*d_size[i];
      }
      this->add(position[i]);
    }
  }

}
/* -------------------------------------------------------------------------- */

/* LMDESC PERIODICPOSITION
   TODO
*/

/* LMEXAMPLE
   COMPUTE periodicDisp PERIODICDISP INPUT md PBC 1 1 0
*/

/* LMHERITANCE compute_true_displacement */

template <typename _Input>
void ComputePeriodicPosition<_Input>::declareParams(){

  ComputeTrueDisplacement<_Input>::declareParams();
  
};

/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REF(ComputePeriodicPosition,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputePeriodicPosition,LIST_CONTINUUM_MODEL);
DECLARE_COMPUTE_REF(ComputePeriodicPosition,LIST_DD_MODEL);
DECLARE_COMPUTE_REFPOINT(ComputePeriodicPosition);
DECLARE_COMPUTE_GENERIC_MESH(ComputePeriodicPosition);

__END_LIBMULTISCALE__
