/**
 * @file   prism.hh
 *
 */

#ifndef __LIBMULTISCALE_PRISM_HH__
#define __LIBMULTISCALE_PRISM_HH__
/* -------------------------------------------------------------------------- */
#include "geometry.hh"
#include <iostream>
#include <stdio.h>

/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

/**
 * Class Prism
 */

class Prism : public Geometry{

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:
  Prism(UInt d, GeomID id = invalidGeom);

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  void declareParams();
  void init();
  /// function to print the contain of the class
  virtual void printself(std::ostream & stream, UInt indent = 0) const {
    Geometry::printself(stream,indent);

    std::string tabu;
    for (UInt i = 0 ; i < indent ; ++i) tabu += "\t";

    stream << tabu << "Prism geom : "
           << " Triangle coordinates: (" << this->triangle0[0]<< ", "
	   << this->triangle0[1]<<", "<< this->triangle0[2]<<"), ("
	   << this->triangle0[3]<<", " << this->triangle0[4]<< ", " << this->triangle0[5]<<") and" 
	   << "(" << this->triangle0[6]<<", " << this->triangle0[7]<< ", " << this->triangle0[8] <<")"
           << " direction: " << dir << " base: " << base
           << std::endl;
  };

  Cube & getBoundingBox();

  bool doIntersect(Geometry & geom);
  bool insideTriangle(Real A[3], Real B[3], Real C[3], Real P[3]);
  inline bool contains(Real my_x,Real my_y,Real my_z);

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */


private:
  friend class GeomTools;
  Quantity<Length> height_range;
  Quantity<Length,3> dir;
  Quantity<Length,3> base;
  Quantity<Length,9> triangle0;
};
/* -------------------------------------------------------------------------- */


inline bool Prism::contains(Real my_x,Real my_y,Real my_z){

  Real dpos0[3]= {my_x, my_y,  my_z};
  Real dpos[3] = {my_x - base[0], my_y - base[1],  my_z - base[2]};
  Real X0[3];
  if ( (this->dir[0]==1.0) && (this->dir[1]==0.0) && (this->dir[2]==0.0) ) {
    X0[0] = 0.0;
    X0[1] = 1.0;
    X0[2] = 0.0;
  } else if ( (this->dir[0]==0.0) && (this->dir[1]==1.0) && (this->dir[2]==0.0) ) {
    X0[0] = 0.0;
    X0[1] = 0.0;
    X0[2] = 1.0;
  } else if ( (this->dir[0]==0.0) && (this->dir[1]==0.0) && (this->dir[2]==1.0) ) {
    X0[0] = 1.0;
    X0[1] = 0.0;
    X0[2] = 0.0;
  } else {
    LM_FATAL("invalid extrusion direction");
  }

  Real Y0[3];
  
  Real dotp = 0.0;
  Real dotx = 0.0;
  for (UInt i = 0 ;  i < dim ; ++i){
    dotp += dpos[i]*this->dir[i];
    dotx += X0[i]*this->dir[i];
  }

  // local x-axis onto the plane 
  X0[0] = X0[0] - dotx*this->dir[0];
  X0[1] = X0[1] - dotx*this->dir[1];
  X0[2] = X0[2] - dotx*this->dir[2];

  // local y-axis onto the plane (X0 * this->dir)
  Y0[0] = ((X0[1]*this->dir[2])-(X0[2]*this->dir[1]));
  Y0[1] = ((X0[2]*this->dir[0])-(X0[0]*this->dir[2]));
  Y0[2] = ((X0[0]*this->dir[1])-(X0[1]*this->dir[0]));

  // normalizations
  Real xMag = sqrt(X0[0]*X0[0] + X0[1]*X0[1] + X0[2]*X0[2]);
  X0[0] /= (xMag+1e-20);
  X0[1] /= (xMag+1e-20);
  X0[2] /= (xMag+1e-20);

  Real yMag = sqrt(Y0[0]*Y0[0] + Y0[1]*Y0[1] + Y0[2]*Y0[2]);
  Y0[0] /= -1.0*(yMag+1e-20);
  Y0[1] /= -1.0*(yMag+1e-20);
  Y0[2] /= -1.0*(yMag+1e-20);

  if ((dotp < this->height_range) && (dotp > 0)) {

    // projection of point onto the plane normal with 'this->dir'.
    Real point[3] = {0.0, 0.0, 0.0};
    point[0] = dpos0[0] - dotp*this->dir[0];
    point[1] = dpos0[1] - dotp*this->dir[1];
    point[2] = dpos0[2] - dotp*this->dir[2];

    // 2d coordinate of point onto plane
    Real point0[2] = {0.0, 0.0};
    point0[0] = X0[0]*point[0] + X0[1]*point[1] + X0[2]*point[2];
    point0[1] = Y0[0]*point[0] + Y0[1]*point[1] + Y0[2]*point[2];

    // 2d coordinates of triangle onto plane
    Real tP1[2] = {0.0, 0.0};
    tP1[0] = X0[0]*triangle0[0] + X0[1]*triangle0[1] + X0[2]*triangle0[2];
    tP1[1] = Y0[0]*triangle0[0] + Y0[1]*triangle0[1] + Y0[2]*triangle0[2];

    Real tP2[2] = {0.0, 0.0};
    tP2[0] = X0[0]*triangle0[3] + X0[1]*triangle0[4] + X0[2]*triangle0[5];
    tP2[1] = Y0[0]*triangle0[3] + Y0[1]*triangle0[4] + Y0[2]*triangle0[5];

    Real tP3[2] = {0.0, 0.0};
    tP3[0] = X0[0]*triangle0[6] + X0[1]*triangle0[7] + X0[2]*triangle0[8];
    tP3[1] = Y0[0]*triangle0[6] + Y0[1]*triangle0[7] + Y0[2]*triangle0[8];

    // Real dpos00[2] = {dpos0[0], dpos0[1]};
    // Real dpos2[2] = {dpos[0], dpos[1]};
    // Real point2[2] ={point[0],point[1]};
    // std::cout << "pos (" << my_x << "," << my_y << "," << my_z << ") "<< insideTriangle(tP1, tP2, tP3, dpos00) <<" \n";
    // std::cout << "dpos (" << dpos[0] << "," << dpos[1] << "," << dpos[2] << ") "<< insideTriangle(tP1, tP2, tP3, dpos2) <<" \n";
    // std::cout << "point (" << point[0] << "," << point[1] << "," << point[2] << ") "<< insideTriangle(tP1, tP2, tP3, point2)<<" \n";
    // std::cout << "point0(" << point0[0] << "," << point0[1] << ") "<<insideTriangle(tP1, tP2, tP3, point0) <<"\n\n";


    if(insideTriangle(tP1, tP2, tP3, point0))      return true;
    else       return false;

  }
  return false;

}

/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__
#endif //PRISM_H
