/**
 * @file   iterator_lammps.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Apr 03 23:50:25 2013
 *
 * @brief  Iterator over lammps atomic references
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

#ifndef __LIBMULTISCALE_ITERATOR_LAMMPS_HH__
#define __LIBMULTISCALE_ITERATOR_LAMMPS_HH__
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__
/**
 * Specialization of class iterator with RefLammps
 * 
 */

template <UInt _Dim>
class ContainerLammps<_Dim>::iterator : 
  public ContainerLammps::iterator_base {

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  iterator(ContainerLammps & c);

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  RefLammps<_Dim> & getFirst();
  RefLammps<_Dim> & getNext();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

private:
  
  UInt index_atom;
  RefLammps<Dim> atom;
};

/* -------------------------------------------------------------------------- */

template <UInt _Dim>
inline RefLammps<_Dim> & ContainerLammps<_Dim>::iterator::getNext(){

  if (!this->ghost_flags){
    if (index_atom == this->my_cont.nbElem() - 1){
      this->end_flag = true;
      return atom;
    }
  }
  else if (index_atom == (UInt)( 
				lammps_main_object->atom->nlocal
				+ lammps_main_object->atom->nghost - 1)){
    this->end_flag = true;
    return atom;
  }
  
  index_atom++;
  DUMP("index atom " << index_atom << " " << lammps_main_object->atom->nlocal << " "
       << lammps_main_object->atom->nghost << " " 
       << (UInt)(lammps_main_object->atom->nlocal + lammps_main_object->atom->nghost - 1)
       << this->ghost_flags,DBG_ALL);
  atom.getIndex() = index_atom;

  return atom;
}

/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_ITERATOR_LAMMPS_HH__ */
