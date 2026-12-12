/**
 * @file   dumper_paraview.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This dumper allows to generate paraview files for vizualization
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
#include "dumper_paraview.hh"
#include <sys/stat.h>
#include <iomanip>
#include "lib_md.hh"
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "ref_point_data.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
DumperParaview<_Input>::DumperParaview(const std::string & name, 
				       ComponentLMInterface & d):
  Dumper<_Input>(name,d),
  dep_serie(false),p0_serie(false),vel_serie(false),
  force_serie(false),proc_serie(false),
  stress_serie(false), strain_serie(false),epot_serie(false), mass_serie(false),
  charge_serie(false),id_serie(false),flag_compressed(false),
  flag_text(false),flag_base64(false),
  alpha_serie(false),
  e_density_serie(false),
  barycenters_serie(false),
  temperature_serie(false),
  temperatureVar_serie(false),
  heatCapacity_serie(false),
  heatRate_serie(false),
  external_heatRate_serie(false),
  tag_serie(false){

}

/* -------------------------------------------------------------------------- */

template <typename _Input>
DumperParaview<_Input>::~DumperParaview(){

}

/* -------------------------------------------------------------------------- */
template <typename _Input>
void DumperParaview<_Input>::init(){
  Dumper<_Input>::init();
  if (flag_compressed) paraHelper.setMode(ParaviewHelper::COMPRESSED);
  if (flag_text) paraHelper.setMode(ParaviewHelper::TEXT);
  if (flag_base64) paraHelper.setMode(ParaviewHelper::BASE64);
}

/* -------------------------------------------------------------------------- */
/* LMDESC PARAVIEW
   This dumper ouputs paraview files from any domain description.
   It admits several options that could be model dependent.
*/
/* LMEXAMPLE DUMPER para PARAVIEW INPUT md PROC DISP PREFIX /home/titeuf */
/* LMHERITANCE dumper */

template <typename _Input>
void DumperParaview<_Input>::declareParams(){
  Dumper<_Input>::declareParams();
  
  /* LMKEYWORD PROC
     Flag to request processor number to each DOF
   */
  this->parseTag("PROC",proc_serie,false);
  /* LMKEYWORD DISP
     Flag to request displacements stored at each DOF
  */
  this->parseTag("DISP",dep_serie,false);
  /* LMKEYWORD ELECTRONIC_DENSITY
     Flag to request electronic density (for EAM systems) stored at each atom
  */
  this->parseTag("ELECTRONIC_DENSITY",e_density_serie,false);
  /* LMKEYWORD ALPHA
     Flag to request output of alpha line (for Arlequin testing)
  */
  this->parseTag("ALPHA",alpha_serie,false);
  /* LMKEYWORD P0
     Flag to request output of initial position stored at each DOFs
  */
  this->parseTag("P0",p0_serie,false);
  /* LMKEYWORD TEMPERATURE
     Only for continuum domains. 
     Flag to request output of temperature stored at each DOFs.
  */
  this->parseTag("TEMPERATURE",temperature_serie,false);
  /* LMKEYWORD TEMPERATURE_VARIATION
     Only for continuum domains. Flag to request the output of the temperature variation
     at each DOFs.
  */
  this->parseTag("TEMPERATURE_VARIATION",temperatureVar_serie,false);
  /* LMKEYWORD HEAT_CAPACITY
     return the heat capacity associated with nodal DOF. This
     is applicable only for FE domains.
  */
  this->parseTag("HEAT_CAPACITY",heatCapacity_serie,false);
  /* LMKEYWORD HEAT_RATE
     return the heat rate (residual) associated with nodal DOF. This
     is applicable only for FE domains.
  */
  this->parseTag("HEAT_RATE",heatRate_serie,false);
  /* LMKEYWORD EXTERNAL_HEAT_RATE
     return the external applied heat rate associated with nodal DOF. This
     is applicable only for FE domains.
  */
  this->parseTag("EXTERNAL_HEAT_RATE",external_heatRate_serie,false);

  /* LMKEYWORD VEL
     Flag to request output of velocity stored at each DOFs
  */
  this->parseTag("VEL",vel_serie,false);
  /* LMKEYWORD FORCE
     Flag to request output of force stored at each DOFs
  */
  this->parseTag("FORCE",force_serie,false);
  /* LMKEYWORD APPLIED_FORCE
     Flag to request output of applied force stored at each DOFs
  */
  this->parseTag("APPLIED_FORCE",applied_force_serie,false);
  /* LMKEYWORD STRESS
     Flag to request output of stress field. This is implemented only for atomic
     systems where the stress is computed using LAMMPS compute\_stress object.
  */
  this->parseTag("STRESS",stress_serie,false);
  /* LMKEYWORD STRAIN
     Flag to request output of strain field. This is implemented only for FE
     systems.
  */
  this->parseTag("STRAIN",strain_serie,false);
  /* LMKEYWORD EPOT
     Flag to request the output of the potential energy associated to each
     degree of freedom. Only for MD domains.
  */
  this->parseTag("EPOT",epot_serie,false);
  /* LMKEYWORD MASS
     Flag to request output of mass stored to each degree of freedom. Only applicable
     to MD and FE systems.
  */
  this->parseTag("MASS",mass_serie,false);
  /* LMKEYWORD BARYCENTERS
     Flag to request the output of the mass associated to each degree of freedom
  */
  this->parseTag("BARYCENTERS",barycenters_serie,false);
  /* LMKEYWORD CHARGE
     Flag to request the output of the charge associated to each degree of freedom.
     Only for MD domains
  */
  this->parseTag("CHARGE",charge_serie,false);
  /* LMKEYWORD ID
     Flag to request output of internal id associated to each degree of freedom.
  */
  this->parseTag("ID",id_serie,false);

  /* LMKEYWORD COMPRESSED
     Flag to request output in compressed mode.
  */
  this->parseTag("COMPRESSED",flag_compressed,false);

  /* LMKEYWORD TEXT
     The sections in XML paraview files are set to be written in simple TEXT encoding.
  */
  this->parseTag("TEXT",flag_text,false);

  /* LMKEYWORD BASE64
     The sections in XML paraview files are set to be written in base64 encoding.
  */
  this->parseTag("BASE64",flag_base64,false);


  /* LMKEYWORD TAG
     provide the tag of the degree of freedom (for usage with lammps)
  */

  this->parseTag("TAG",tag_serie,false);

  /* LMKEYWORD ADDFIELD
     provide the id of compute as an additional field
  */

  this->parseKeyword("ADDFIELD",additional_fields);

  /* LMKEYWORD BOUNDARY
     flag to request output of nodal blockage
  */

  this->parseKeyword("BOUNDARY", flag_boundary, false);

}

/* -------------------------------------------------------------------------- */


template <typename _Input>
void DumperParaview<_Input>::openPVTU(){
  std::stringstream fname;
  fname << this->getBaseName() << "_pvf" 
	<< std::setfill('0') << std::setw(4) << this->action_step
	<< ".pvtu";
  /* ouverture du fichier parallele vtk */
  file.open(fname.str());
  paraHelper.setOutputFile(file);
}
/* -------------------------------------------------------------------------- */

template <typename _Input>
void DumperParaview<_Input>::openVTU(){
  std::string dirname;
  dirname += this->prefix + "/" + this->getID() + "-VTUs";
  mkdir(dirname.c_str(),0755);
  std::stringstream fname;
  fname << dirname << "/" << this->getID() 
	<< "_pvf" <<  std::setfill('0') << std::setw(4) << this->action_step 
	<< ".proc" << std::setfill('0') << std::setw(4) << lm_my_proc_id
	<< ".vtu";
  
  file.open(fname.str(),"wb+",flag_compressed);
  paraHelper.setOutputFile(file);
}

/* -------------------------------------------------------------------------- */
DECLARE_DUMPER_REF(DumperParaview,LIST_ATOM_MODEL);
DECLARE_DUMPER_REF(DumperParaview,LIST_CONTINUUM_MODEL);
DECLARE_DUMPER_REF(DumperParaview,LIST_DD_MODEL);
DECLARE_DUMPER_REFPOINT(DumperParaview);
DECLARE_DUMPER_GENERIC_MESH(DumperParaview);





__END_LIBMULTISCALE__
