/**
 * @file   component_libmultiscale.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:40:22 2014
 *
 * @brief  This describe the root objects to be combined into valid LM components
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

#ifndef __LIBMULTISCALE_COMPONENT_LIBMULTISCALE_HH__
#define __LIBMULTISCALE_COMPONENT_LIBMULTISCALE_HH__

__BEGIN_LIBMULTISCALE__

struct ComponentNull{};

class ComponentLMInterface{

public:

  ComponentLMInterface():input(NULL){};

  ComponentLMInterface(ComponentLMInterface & input):input(&input),dim(input.getDim()){};
  ComponentLMInterface(UInt dim):input(NULL),dim(dim){};

  UInt getDim(){LM_ASSERT(dim,"dimension was not set by the visitable object");return dim;};
  void setDim(UInt d){dim = d;};

  virtual void accept(ComponentLMInterface & visitor){LM_TOIMPLEMENT;};

  ComponentLMInterface * getInput(){return input;};

protected:

  ComponentLMInterface * input;

  UInt dim;

};

/* -------------------------------------------------------------------------- */
template <typename _Output> class ComponentLMOut;

template <typename _Input>
class ComponentLMIn:
  public virtual ComponentLMInterface {

public:

  ComponentLMIn(UInt dim){this->dim = dim;};
  ComponentLMIn(ComponentLMInterface & input){
    this->input = &input;
    this->dim = input.getDim();
  };
  ComponentLMIn(ComponentLMInterface & input, UInt dim){
    this->input = &input;
    this->dim = dim;
  };

  virtual void visit(ComponentLMOut<_Input> & obj) = 0;

  typedef _Input  Input;


};

/* -------------------------------------------------------------------------- */

template <typename _Output>
class ComponentLMOut :
  public virtual ComponentLMInterface {

public:

  ComponentLMOut(UInt dim){this->dim = dim;};
  ComponentLMOut(ComponentLMInterface & input){this->input = &input;};
  ComponentLMOut(ComponentLMInterface & input, UInt dim){
    this->input = &input;
    this->dim = dim;
  };

  virtual void accept(ComponentLMInterface & visitor){
    //test the input of the visitor
    if (ComponentLMIn<_Output> * ptr
	= dynamic_cast<ComponentLMIn<_Output> *>(&visitor)){
      //if good, first build myself
      this->build();
      //then allow the visitor to visit me
      ptr->visit(*this);
    }
  };

  typedef _Output Output;

  virtual void build() = 0;

  virtual _Output & getOutput(){return *output;};

  operator _Output & (){return getOutput();};

  void setOutput(_Output & _output){
    output = &_output;
  };

private:

  _Output * output;

};

/* -------------------------------------------------------------------------- */

template <typename _Output, COutputType _type>
class ComponentLMOutTyped :
  public ComponentLMOut<_Output> {

public:

  ComponentLMOutTyped(UInt dim)
  :ComponentLMOut<_Output>(dim){};

  ComponentLMOutTyped(ComponentLMInterface & input)
  :ComponentLMOut<_Output>(input){};

  ComponentLMOutTyped(ComponentLMInterface & input, UInt dim)
    :ComponentLMOut<_Output>(input,dim){};

  static const COutputType output_type = _type;

};

/* -------------------------------------------------------------------------- */

template <typename _Output,COutputType type>
class ComponentLMOutContainer :
  public ComponentLMOutTyped<_Output,type>,
  public _Output
{

public:

  ComponentLMOutContainer(UInt dim)
  :ComponentLMOutTyped<_Output,type>(dim){};

  ComponentLMOutContainer(ComponentLMInterface & input)
  :ComponentLMOutTyped<_Output,type>(input){};

  ComponentLMOutContainer(ComponentLMInterface & input, UInt dim)
    :ComponentLMOutTyped<_Output,type>(input,dim){};

  virtual _Output & getOutput(){return *this;};

};
/* -------------------------------------------------------------------------- */



template <typename Comp_Input, typename Comp_Output>
class ComponentLMTemplate :
  public Comp_Input,
  public Comp_Output
{

public:

  ComponentLMTemplate(UInt dim):
  ComponentLMInterface(dim),
  Comp_Input(dim),
  Comp_Output(dim)
  {};

  ComponentLMTemplate(ComponentLMInterface & input):
  ComponentLMInterface(input),
  Comp_Input(input),
  Comp_Output(input)
  {};

  ComponentLMTemplate(ComponentLMInterface & input,UInt dim):
  ComponentLMInterface(input),
  Comp_Input(input,dim),
  Comp_Output(input,dim)
  {};

  virtual ~ComponentLMTemplate(){};

};

/* -------------------------------------------------------------------------- */

template <typename _Input, typename _Output, COutputType type>
class ComponentLM :
  public ComponentLMTemplate<
  ComponentLMIn<_Input>,
  ComponentLMOutTyped<_Output,type> > {

public:

  ComponentLM(ComponentLMInterface & input):ComponentLMTemplate<
  ComponentLMIn<_Input>,
  ComponentLMOutTyped<_Output,type> >(input){};

  ComponentLM(ComponentLMInterface & input, UInt dim):ComponentLMTemplate<
    ComponentLMIn<_Input>,
    ComponentLMOutTyped<_Output,type> >(input,dim){};

  ComponentLM(UInt dim):ComponentLMTemplate<
    ComponentLMIn<_Input>,
    ComponentLMOutTyped<_Output,type> >(dim){};


  virtual ~ComponentLM(){};

};

/* -------------------------------------------------------------------------- */


template <typename _Input, typename _Output, COutputType type>
class ComponentLMContainer :
  public ComponentLMTemplate<
  ComponentLMIn<_Input>,
  ComponentLMOutContainer<_Output,type> > {

public:

  ComponentLMContainer(ComponentLMInterface & input):
  ComponentLMTemplate<
  ComponentLMIn<_Input>,
  ComponentLMOutContainer<_Output,type> >(input){};

  ComponentLMContainer(ComponentLMInterface & input, UInt dim):
  ComponentLMTemplate<
  ComponentLMIn<_Input>,
    ComponentLMOutContainer<_Output,type> >(input,dim){};

  ComponentLMContainer(UInt dim):
  ComponentLMTemplate<
  ComponentLMIn<_Input>,
    ComponentLMOutContainer<_Output,type> >(dim){};

  virtual ~ComponentLMContainer(){};

};


/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_COMPONENT_LIBMULTISCALE_HH__ */
