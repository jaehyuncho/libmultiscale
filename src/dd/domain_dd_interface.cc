/**
 * @file   domain_dd_interface.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Fri Dec 21 17:40:53 2012
 *
 * @brief  Common interface to all dd domain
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
// #include "../common/lm_common.hh"
// #include "domain_dd_interface.hh"
// /* -------------------------------------------------------------------------- */
// #ifdef LIBMULTISCALE_USE_DD2D
// //#include "dd2d/material_dd2d.hh"
// #include "dd2d/domain_dd2d.hh"
// #endif //LIBMULTISCALE_USE_DD2D
// /* -------------------------------------------------------------------------- */
// #ifdef LIBMULTISCALE_USE_PARADIS
// //#include "ParaDiS/material_paradis.hh"
// #include "ParaDiS/domain_paradis.hh"
// #endif //LIBMULTISCALE_USE_PARADIS
/* -------------------------------------------------------------------------- */


// DomainDDInterface *  DomainDDInterface::build(const string & config,UInt nature,UInt Dim,Communicator & groups,UInt ID,UInt GID){

//   DomainDDInterface * dom=NULL;
  
//   switch (nature){
// #ifdef LIBMULTISCALE_USE_DD2D
//   case _DD2D: {
//   MaterialDD * mat = NULL;
//   mat = new MaterialDD2D();
//   mat->loadConfigFile(config);

//   dom = new DomainDD2D(*mat,groups,ID,GID);

//   /* avant tout je teste si le communicator est null , ie je ne fait pas partie du communicator */
//   if (groups.amIinGroup(GID))
//     dom->init();
//   }
//   break;
// #endif
// #ifdef LIBMULTISCALE_USE_PARADIS
//   case _PARADIS: {
//     MaterialDD * mat = NULL;
//     mat = new MaterialPARADIS();
//     mat->loadConfigFile(config);
//     dom = new DomainPARADIS(*mat,groups,ID,GID);
//     /* avant tout je teste si le communicator est null , ie je ne fait pas partie du communicator */
//     if (groups.amIinGroup(GID)) dom->init();
//   }
//     break;
// #endif
//   default:
//     LM_FATAL("unknown domain type : code = " << nature);
//   }
//   return dom;
// }

