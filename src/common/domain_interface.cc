/**
 * @file   domain_interface.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:45:56 2014
 *
 * @brief  This is the interface to all domain (model/plugins)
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

#include "lm_common.hh"
#include "domain_interface.hh"
#include "cube.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */


DomainInterface::DomainInterface(DomainID id,CommGroup gid){
  this->id = id;
  group_id = gid;
  restartfile = "";
}
/* -------------------------------------------------------------------------- */
DomainInterface::DomainInterface(UInt Dim){
  this->id = "MULTISCALE";
  group_id = group_all;
  restartfile = "";
}
/* -------------------------------------------------------------------------- */
DomainInterface::DomainInterface(){
  this->id = "MULTISCALE";
  group_id = group_all;
  restartfile = "";
}
/* -------------------------------------------------------------------------- */

DomainInterface::~DomainInterface(){

}

/* -------------------------------------------------------------------------- */

Real DomainInterface::getEpot(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */
void DomainInterface::performStep1(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */

void DomainInterface::performStep2(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */

void DomainInterface::performStep3(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */
void DomainInterface::performStep4(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */
void DomainInterface::performStep5(){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */

UInt DomainInterface::getType(){
  return type;
}
/* -------------------------------------------------------------------------- */

CommGroup DomainInterface::getGroupID(){
  return group_id;
}
/* -------------------------------------------------------------------------- */

DomainID DomainInterface::getID(){
  return id;
}
/* -------------------------------------------------------------------------- */

void DomainInterface::setID(const DomainID & name){
  id = name;
}
/* -------------------------------------------------------------------------- */

void DomainInterface::getDomainDimensions(Cube & bbox){
  Real xmin[3];
  Real xmax[3];
  getDomainDimensions(xmin,xmax);
  bbox.setDimensions(xmin,xmax);
  }
/* -------------------------------------------------------------------------- */

void DomainInterface::getSubDomainDimensions(Cube & bbox){
  Real xmin[3];
  Real xmax[3];
  getSubDomainDimensions(xmin,xmax);
  bbox.setDimensions(xmin,xmax);
}

/* -------------------------------------------------------------------------- */
 
 
bool DomainInterface::shouldRestart(){
  return restartfile.size();
}
/* -------------------------------------------------------------------------- */

const std::string & DomainInterface::getRestartFile(){
  return restartfile;
}

/* -------------------------------------------------------------------------- */

void DomainInterface::printself(std::ostream & stream, int indent) const{

}

/* -------------------------------------------------------------------------- */

void DomainInterface::connect(FilterManager & f){
  LM_TOIMPLEMENT;
}

/* -------------------------------------------------------------------------- */

void DomainInterface::connect(ActionManager & f){
  LM_TOIMPLEMENT;
}

/* -------------------------------------------------------------------------- */

/* LMDESC DomainInterface
   This section describe the section that is associated
   with every model. 
*/

void DomainInterface::declareParams(){
  
  /* LMKEYWORD RESTART_FILE
     Specifies a filename to perform a restart just after initialization.
  */
  this->parseKeyword("RESTART_FILE",restartfile,"");
  /* LMKEYWORD RESTART_CONTINUE_IF_NOTFOUND
     Set a flag that allow RESTART routine to ignore the absence of a file
     while restarting. If the restart file is not existing no restart 
     procedure is launched at and a warning message is outputed.
  */
  this->parseTag("RESTART_CONTINUE_IF_NOTFOUND",restart_continue_if_notfound,false);
}
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__




