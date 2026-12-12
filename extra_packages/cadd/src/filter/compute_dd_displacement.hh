/**
 * @file   compute_dd_displacement.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Moseley Philip Arthur <philip.moseley@epfl.ch>
 *
 * @date   Thu Nov 21 22:11:13 2013
 *
 * @brief  This compute allows to compute the displacement field on a set of points due to dislocation segments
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

#ifndef __LIBMULTISCALE_COMPUTE_DD_DISPLACEMENT_HH__
#define __LIBMULTISCALE_COMPUTE_DD_DISPLACEMENT_HH__
/* -------------------------------------------------------------------------- */
#include "compute.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeDDDisplacement : public Compute<_Input> {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeDDDisplacement(const std::string & name,UInt dim = 1):
    Compute<_Input>(name,dim), allPositions(NULL) {};

  ComputeDDDisplacement(const std::string & name,ComponentLMInterface & d):
    Compute<_Input>(name,d,d.getDim()), allPositions(NULL) {};

  virtual ~ComputeDDDisplacement(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  void declareParams();

  void build(_Input & cont);

protected:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:  

  //! the domain ID to be used to generate the displacement data
  DomainID dom;
  //! Combined vector containing all fieldpoints.
  std::vector<Real> *allPositions;
  std::vector<FilterID> compute_list;
};


/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_COMPUTE_DD_DISPLACEMENT_HH__ */
