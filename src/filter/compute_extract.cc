/**
 * @file   compute_extract.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 * @author Moseley Philip Arthur <philip.moseley@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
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

/* -------------------------------------------------------------------------- */
/* LMDESC EXTRACT
   This computes generate an array of real containing the requested field
*/

/* LMEXAMPLE
   COMPUTE disp EXTRACT INPUT md FIELD displacement COMPONENT 0
 */

template <typename _Input>
inline void ComputeExtract<_Input>::declareParams(){

  /* LMKEYWORD FIELD
     Specify the field to extract
  */
  this->parseKeyword("FIELD",field);

  /* LMKEYWORD COMPONENT
     Specify the coordinate to extract. Default is -1 and means all 3 coordinates are extracted
  */
  this->parseKeyword("COMPONENT",component,-1);

};

/* -------------------------------------------------------------------------- */
DECLARE_COMPUTE_REF(ComputeExtract,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputeExtract,LIST_DD_MODEL);
DECLARE_COMPUTE_REF(ComputeExtract,LIST_CONTINUUM_MODEL);
DECLARE_COMPUTE_REFPOINT(ComputeExtract);
DECLARE_COMPUTE_GENERIC_MESH(ComputeExtract);
__END_LIBMULTISCALE__
