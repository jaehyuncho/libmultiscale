/**
 * @file   compute_epot.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This computes the potential energy of a set of DOFs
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
#include "compute_epot.hh"
#include "ref_point_data.hh"
#include "communicator.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__


/* -------------------------------------------------------------------------- */
/* LMDESC EPOT
   This computes the potential energy of the region provided as input
*/

/* LMEXAMPLE COMPUTE epot EPOT INPUT md */


/* -------------------------------------------------------------------------- */
template <typename _Input>
void ComputeEPot<_Input>::declareParams(){
};


/* -------------------------------------------------------------------------- */
DECLARE_COMPUTE_REF(ComputeEPot,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputeEPot,LIST_DD_MODEL);
DECLARE_COMPUTE_REF(ComputeEPot,LIST_CONTINUUM_MODEL);

DECLARE_COMPUTE_REFPOINT(ComputeEPot);
DECLARE_COMPUTE_GENERIC_MESH(ComputeEPot);

__END_LIBMULTISCALE__
