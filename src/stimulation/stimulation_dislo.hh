/**
 * @file   stimulation_dislo.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 *
 * @date   Wed Dec 04 12:14:29 2013
 *
 * @brief  This stmulation command imposes the Volterra displacement fields of strainght screw edge or mixed dislocations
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

#ifndef __LIBMULTISCALE_STIMULATION_DISLO_HH__
#define __LIBMULTISCALE_STIMULATION_DISLO_HH__
/* -------------------------------------------------------------------------- */
#include "stimulation.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

template <typename _Input>
class StimulationDislo : public Stimulation<_Input>
{
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  StimulationDislo(const std::string & name, ComponentLMInterface & d):
    Stimulation<_Input>(name,d){
    nb_replica = 0;
    this->dir_replica_char = 'X';
    this->burg_edge = this->rotation_matrix;
    this->normal = this->burg_edge+3;
    this->line_dir = this->burg_edge+6;
    for (UInt i = 0; i < 3; ++i) {
      this->pos[i] = 0.0;
      // this->burg_edge_quant[i] = 0;
      // this->normal_quant[i] = 0;
      // this->line_dir_quant[i] = 0;
      this->burg_edge_quant[i] = 0.0;
      this->normal_quant[i]    = 0.0;
      this->line_dir_quant[i]  = 0.0;
      this->dipole[i] = 0;
    }
    // this->normal_quant[1] = 1;
    // this->line_dir_quant[2] =1;

    this->normal_quant[1] = 1.0;
    this->line_dir_quant[2] =1.0;
    this->theta = 90;
    this->fix_border_tol = 0;
    this->linear = false;
    this->aniso = false;
    this->iso = false;
    for (UInt i = 0; i < 13; ++i)
      this->elastic_coefs[i] = 0.0;
    this->c11bar = 0.0;
    this->lambda = 0.0;
    this->phi = 0.0;
  };


  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  void init();
  //! most generic stimulate function
  void stimulate(_Input & cont, UInt stage);
  /** We define a coordinate system for the dislocation in which the normal n to
      the slip plane forms the y axis, the line vector l the z axis and
      Be= cross(x,l) is the x direction
  **/
  //!  displacement of a Volterra in its coordinate system's direction Be,
  // b_edge is the edge component of the burgers vector
  Real computeBeDisplacement(Real b_edge, Real * X);
  //!  displacement of a Volterra in its coordinate system's direction n,
  Real computeNDisplacement(Real b_edge, Real * X);
  //!  displacement of a Volterra in its coordinate system's direction l,
  // b_screw is the screw component of the burgers vector
  Real computeLDisplacement(Real b_screw, Real * X);

  //!  displacement of an anisotropy dislocation in its coordinate system's direction Be,
  // b_edge is the edge component of the burgers vector
  Real computeBeDisplacementAniso(Real b_edge, Real * X);
  //!  displacement of an anisotropy dislocation in its coordinate system's direction n,
  Real computeNDisplacementAniso(Real b_edge, Real * X);
  //!  displacement of an anisotropy dislocation in its coordinate system's direction l,
  // b_screw is the screw component of the burgers vector
  Real computeLDisplacementAniso(Real b_screw, Real * X);

  //!  displacement of an isotropy dislocation in its coordinate system's direction Be,
  // b_edge is the edge component of the burgers vector
  Real computeBeDisplacementIso(Real b_edge, Real * X);
  //!  displacement of an isotropy dislocation in its coordinate system's direction n,
  Real computeNDisplacementIso(Real b_edge, Real * X);
  //!  displacement of an isotropy dislocation in its coordinate system's direction l,
  // b_screw is the screw component of the burgers vector
  Real computeLDisplacementIso(Real b_screw, Real * X);

  //!  linearly distributed displacement
  Real computeLinearDisplacement(Real burg, Real * X, Real xlo, Real xhi);

  Real eval_t_coef(Real * X);
  Real eval_q_coef(Real * X);
  Real evalArctan(Real X, Real Y);

  void declareParams();
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

private:
  void fix_boundary(typename _Input::Ref & atom, 
		    const Quantity<Length,3> & xmin, 
		    const Quantity<Length,3> & xmax);
  template <bool do_the_fix>
  inline void stimulate_fix(_Input & cont, UInt stage);
  Quantity<Length>   burgers;
  Real *burg_edge, *normal, *line_dir;
  //Quantity<Length, 3> normal_quant;
  //int normal_quant[3];
  Real normal_quant[3];
  //int burg_edge_quant[3];
  Real burg_edge_quant[3];
  //  Quantity<Length, 3> line_dir_quant;
  //int line_dir_quant[3];
  Real line_dir_quant[3];
  Real rotation_matrix[9];
  //Quantity<Length, 3> pos;
  Real pos[3];
  //Quantity<Length>   width;
  int nb_replica;
  char dir_replica_char;
  UInt dir_replica;
  //int sign[2];
  Real nu;
  GeomID geom;
  Real theta;
  Quantity<Length> fix_border_tol;
  int dipole[3];
  bool linear;

  // anisotropy
  bool aniso;
  bool iso;
  Real elastic_coefs[13];// = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
			  //13];
  // this->elastic_coefs[0] = 0.0;
  // this->elastic_coefs[1] = 0.0;
  // this->elastic_coefs[2] = 0.0;
  // this->elastic_coefs[3] = 0.0;
  // this->elastic_coefs[4] = 0.0;
  // this->elastic_coefs[5] = 0.0;
  // this->elastic_coefs[6] = 0.0;
  // this->elastic_coefs[7] = 0.0;
  // this->elastic_coefs[8] = 0.0;
  // this->elastic_coefs[9] = 0.0;
  // this->elastic_coefs[10] = 0.0;
  // this->elastic_coefs[11] = 0.0;
  // this->elastic_coefs[12] = 0.0;



  Real lambda;
  Real phi;
  Real c11bar;
};

/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_STIMULATION_DISLO_HH__ */
