/**
 * @file   compute_concat.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Tue Dec 10 16:00:49 2013
 *
 * @brief  This is a compute which allows the concatenation of several computes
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

#ifndef __LIBMULTISCALE_COMPUTE_CONCAT_HH__
#define __LIBMULTISCALE_COMPUTE_CONCAT_HH__
/* -------------------------------------------------------------------------- */
#include "compute.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeConcat : public Compute<_Input> {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeConcat(const std::string & name, UInt dim):
    Compute<_Input>(name,1){
    no_input_name_flag = true;
  };

  ComputeConcat(const std::string & name, ComponentLMInterface & d):
    Compute<_Input>(name,d,1){
    no_input_name_flag = true;
  };

  virtual ~ComputeConcat(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  void build(_Input & cont);

  void declareParams();


private:

  //! concats the names from registered computes in a single list
  void appendNames(_Input & cont);
  //! add one entry from the provided container to this compute
  void addEntry(_Input & cont, UInt entry);

protected:

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */

public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:

  std::vector<FilterID> list_computes;
  // std::vector<UInt> list_columns;
  // Operator op;

  bool no_input_name_flag;
};

/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__


#endif /* __LIBMULTISCALE_COMPUTE_CONCAT_HH__ */
