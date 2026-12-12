/**
 * @file   compute_concat.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Fri Jan 10 20:47:45 2014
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

/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include "lib_md.hh"
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "compute_concat.hh"
#include "filter_manager.hh"
/* -------------------------------------------------------------------------- */
#include <typeinfo>
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename Cont>
void ComputeConcat<Cont>::build(Cont & cont){

  const UInt Dim = cont.getDim();

  this->empty();
  this->name_computed.clear();

  if (cont.size()) this->appendNames(cont);

  std::vector<ComputeInterface*> computes_ptr;
  computes_ptr.resize(list_computes.size());
  for (UInt comp = 0; comp < list_computes.size(); ++comp) {
    FilterID id = list_computes[comp];
    ComputeInterface * my_compute 
      = dynamic_cast<ComputeInterface*>(FilterManager::getManager().getObject(id));
    if (!my_compute) LM_FATAL("invalid compute passed to dumper text " 
			      << list_computes[comp]);
    computes_ptr[comp] = my_compute;
    my_compute->build();
    if (my_compute->size()) this->appendNames(*computes_ptr[comp]);
  }
  
  LM_ASSERT(cont.nbElem()%Dim == 0, "invalid container");
  
  UInt n_entries = cont.nbElem()/Dim;
  for (UInt entry = 0;  entry < n_entries; ++entry){
    if (cont.size()) this->addEntry(cont,entry);
    for (UInt comp = 0; comp < list_computes.size(); ++comp) 
      if (computes_ptr[comp]->size()) this->addEntry(*computes_ptr[comp],entry);
  }

  this->setDim(this->name_computed.size());
}
/* -------------------------------------------------------------------------- */

template <typename Cont>
void ComputeConcat<Cont>::appendNames(Cont & cont){
  if (cont.name_computed.size() != cont.getDim())
    LM_FATAL("this compute " << 
  	     typeid(cont).name() << " is not ready for compute concat "
  	     << cont.name_computed.size() << "!=" << cont.getDim()
  	     << " " << cont.size());

  //typename Cont::iterator it = cont.getIterator();
  
  for (UInt i = 0; i < cont.getDim(); ++i){
    std::stringstream sstr_name;
    if (cont.getID() != "" && !no_input_name_flag)
      sstr_name << cont.getID() << ":";
        sstr_name << cont.name_computed[i];
    this->name_computed.push_back(sstr_name.str());
  }
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
void ComputeConcat<Cont>::addEntry(Cont & cont, UInt entry){

  UInt dim = cont.getDim();
  if (dim*entry >= cont.nbElem()) 
    LM_FATAL("this compute does not have the right number of entries");

  for (UInt i = 0; i < dim; ++i) {
    Real value = cont[entry*dim+i];
    this->add(value);
  }
}

/* -------------------------------------------------------------------------- */

/* LMDESC CONCAT
   This computes makes a compute out of two different computes.
   The number of computed entries in the compute should be the
   same whereas the dimension of the resulting compute is the 
   sum of all the concated computes dimensions.
*/

/* LMEXAMPLE COMPUTE concat CONCAT INPUT epot ADD_COMPUTE ekinls */

template <typename _Input>
inline void ComputeConcat<_Input>::declareParams(){
  
  /* LMKEYWORD ADD_COMPUTE
     add a compute to the input list
  */
  this->parseKeyword("ADD_COMPUTE",list_computes);

  /* LMKEYWORD NO_INPUT_NAME
     To name the columns, it uses only the name\_computed object and do 
     not repeat the input compute name.
  */
  this->parseTag("NO_INPUT_NAME",no_input_name_flag,false);


};

/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REAL(ComputeConcat);

__END_LIBMULTISCALE__
