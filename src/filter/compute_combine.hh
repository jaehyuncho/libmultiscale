/**
 * @file   compute_combine.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Oct 28 19:23:14 2013
 *
 * @brief  This is a compute made from other computes and a provided operator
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

#ifndef __LIBMULTISCALE_COMPUTE_COMBINE_HH__
#define __LIBMULTISCALE_COMPUTE_COMBINE_HH__
/* -------------------------------------------------------------------------- */
#include "compute.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeCombine : public Compute<_Input> {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeCombine(const std::string & name, UInt dim):
    Compute<_Input>(name,1){
  };

  ComputeCombine(const std::string & name, ComponentLMInterface & d):
    Compute<_Input>(name,d,1){
  };

  virtual ~ComputeCombine(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  void build(_Input & cont);

  void declareParams();


private:

  //! combines the names from registered computes in a single list
  template <typename Op> void combine(_Input & cont);

  template <Operator op> void makeName(_Input & cont);

protected:

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */

public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:

  std::vector<UInt> list_columns;
  Operator op;
  std::string name_col;
};


/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__


#endif /* __LIBMULTISCALE_COMPUTE_COMBINE_HH__ */
