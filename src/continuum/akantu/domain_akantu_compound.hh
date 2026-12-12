/**
 * @file   domain_akantu_compound.hh
 *
 * @author Till Junge <till.junge@epfl.ch>
 *
 * @date   Wed Jan 22 17:41:05 2014
 *
 * @brief  This is the model wrapping Akantu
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

#ifndef __DD2D_DOMAIN_AKANTU_COMPOUND_HH__
#define __DD2D_DOMAIN_AKANTU_COMPOUND_HH__
/* -------------------------------------------------------------------------- */
#include "domain_akantu_static.hh"
#include "domain_akantu_dynamic.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <UInt Dim>
class DomainAkantuCompound:
  public DomainAkantuDynamic<Dim>,
  public DomainAkantuStatic<Dim>
{
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  DomainAkantuCompound(DomainID ID,CommGroup GID);
  virtual ~DomainAkantuCompound();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:


  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:
  void performStep1();
  void performStep3();
  void performStep2();
  void init();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

protected:
  //! function for keyword parsing
  void declareParams();

  //! whether to minimize or timestep
  bool is_static;
};

__END_LIBMULTISCALE__

#endif /* __DD2D_DOMAIN_AKANTU_COMPOUND_HH__ */
