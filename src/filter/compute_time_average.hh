/**
 * @file   compute_time_average.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Tue Dec 10 16:00:49 2013
 *
 * @brief  This allows to compute time averages of other computes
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

#ifndef __LIBMULTISCALE_COMPUTE_TIME_AVERAGE_HH__
#define __LIBMULTISCALE_COMPUTE_TIME_AVERAGE_HH__
/* -------------------------------------------------------------------------- */
#include "compute.hh"
#include "math_tools.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class ComputeTimeAverage : public Compute<_Input> {
  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
  typedef typename Compute<_Input>::Output Output;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  ComputeTimeAverage(const std::string & name, UInt dim);

  ComputeTimeAverage(const std::string & name, ComponentLMInterface & d);

  virtual ~ComputeTimeAverage();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  virtual void build();					
  
  void build(_Input & cont);
  void account(_Input & cont);

  virtual void accept(ComponentLMInterface & visitor); 

  void action();
  
  virtual void visit(ComponentLMOut<_Input> & obj);
  
  void declareParams();

  //! this function holds to possible restriction to action calls
  virtual bool shouldMakeAction();

protected:

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
  
public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:  

  //! the operator results
  std::vector<MathTools::AverageOperator<Real> > average_data;
  Operator op;
  //! Number of steps an action's activity starts ahead of the actual action.
  UInt window_size;

  UInt last_accounted_k;
  UInt last_accounted_step;
  bool build_phase;
  };


/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__
#endif /* __LIBMULTISCALE_COMPUTE_TIME_AVERAGE_HH__ */
