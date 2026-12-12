/**
 * @file   mesh_meca1d.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
 *
 * @date   Fri Jul 11 15:47:44 2014
 *
 * @brief  The mesh data structure of MECA1D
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

/* -------------------------------------------------------------------------- */
#ifndef __LIBMULTISCALE_MESH_MECA1D_HH__
#define __LIBMULTISCALE_MESH_MECA1D_HH__
/* -------------------------------------------------------------------------- */
#include "array.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */
class Geometry;
/* -------------------------------------------------------------------------- */



class MeshMeca1D{

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
public:

  typedef Array VecMeca1D;

  struct FEMeca1D{
    //! first node index
    UInt n1;
    //! second node index
    UInt n2;
  };

  
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  
public:

  MeshMeca1D();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  void buildMesh(Real element_size,Geometry & b,Real mass_density);

  Real readMesh(const std::string & filename, Real mass_density);

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
  

  UInt nbElements();
  UInt nbNodes();
  Real elementSize();
  void setE(Real E);
  Real getE();
  Real getRho();

  void MeshMeca1DWithoutHole(UInt nx,Geometry & b,Real mass_density);

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  
  //! element array
  FEMeca1D * elt;
  //! displacement array
  VecMeca1D u;
  //! initial position array
  VecMeca1D p0;
  // velocity array
  VecMeca1D v;
  //! force array
  VecMeca1D f;
  //! mass array
  VecMeca1D m;
  //! previous step force
  //  VecMeca1D f_old;
  //! weighting function
  VecMeca1D alpha;
  //! temperature
  VecMeca1D T;
  //! temperature derivative
  VecMeca1D Tdt;
  //! external heat rate
  VecMeca1D external_heat_rate;
  //! heat rate
  VecMeca1D heat_rate;

private:

  UInt n_nodes;
  UInt n_elements;
  Real e_size;
  Real density;
  Real elastic_constant;  
};
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_MESH_MECA1D_HH__ */

