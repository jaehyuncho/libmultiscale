/**
 * @file   iterator_array.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Thu Sep 06 20:05:31 2012
 *
 * @brief  Iterator over contiguous arrays
 *
 * @section LICENSE
 *
 * Copyright INRIA and CEA
 *
 * The LibMultiScale is a C++ parallel framework for the multiscale
 * coupling methods dedicated to material simulations. This framework
 * provides an API which makes it possible to program coupled simulations
 * and integration of already existing codes.
 *
 * This Project was initiated in a collaboration between INRIA Futurs Bordeaux
 * within ScAlApplix team and CEA/DPTA Ile de France. 
 * The project is now continued at the Ecole Polytechnique Fédérale de Lausanne
 * within the LSMS/ENAC laboratory.
 *
 * This software is governed by the CeCILL-C license under French law and
 * abiding by the rules of distribution of free software.  You can  use, 
 * modify and/ or redistribute the software under the terms of the CeCILL-C
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info". 
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability. 
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or 
 * data to be ensured and,  more generally, to use and operate it in the 
 * same conditions as regards security. 
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL-C license and that you accept its terms.
 *
 */

#ifndef __LIBMULTISCALE_ITERATOR_ARRAY_HH__
#define __LIBMULTISCALE_ITERATOR_ARRAY_HH__
/* -------------------------------------------------------------------------- */

/**
 * Class IteratorArray
 * Generic iterator over array containers
 */

template <typename T>
class ContainerArray<T>::iterator : 
  public ContainerArray<T>::iterator_base {

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
  typedef typename ContainerArray<T>::iterator_base Parent;


  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  iterator(ContainerArray<T> &c, UInt stride=1);
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  //! get fist item
  T & getFirst();
  //! get next item in course
  T & getNext();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  
 private:

  //! current index in course
  UInt index_courant;
  //! first index in course
  UInt index_debut;
  //! last index in course
  UInt index_fin;

  //! reference to invalid item
  T invalid_ref;
  //! pointer to avoid over-cost in using STL vector
  T* tab_parcours;

  //! pointer to undefined item
  T NULL_ELEM;

  UInt stride;
};

/* -------------------------------------------------------------------------- */

template <typename T>
ContainerArray<T>::iterator::iterator(ContainerArray<T> &c, UInt stride):
  ContainerArray<T>::iterator_base(c),
  index_courant(0),
  index_debut(0),
  stride(stride) {

  ContainerArray<T> & cont = static_cast<ContainerArray<T> &>(Parent::my_cont);
  index_fin = cont.nbElem();
}

/* -------------------------------------------------------------------------- */

template <typename T>
T & ContainerArray<T>::iterator::getFirst(){
  Parent::end_flag = false;
  index_courant = 0;
  tab_parcours = &(static_cast<ContainerArray<T>&>(Parent::my_cont).array[0]);

  if (static_cast<ContainerArray<T>&>(Parent::my_cont).array.size() == 0){
    Parent::end_flag = true;
    return NULL_ELEM;
  }

  return tab_parcours[index_courant];
}

/* -------------------------------------------------------------------------- */

template <typename T>
T & ContainerArray<T>::iterator::getNext(){
  index_courant +=stride;
  
  if(index_courant >= index_fin){
    --index_courant;
    ContainerArray<T>::iterator::end_flag = true;
  }
  return tab_parcours[index_courant];
}

/* -------------------------------------------------------------------------- */



#endif /* __LIBMULTISCALE_ITERATOR_ARRAY_HH__ */
