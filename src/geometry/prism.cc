/**
 * @file   prism.cc
 */

#include "lm_common.hh"
#include "prism.hh"
#include "cube.hh"
/* -------------------------------------------------------------------------- */


__BEGIN_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */

Prism::Prism(UInt d, GeomID id) : Geometry(d,PRISM,id){
  
  for (UInt i = 0; i < 3; ++i) {
    dir[i] = 0.0;
    triangle0[i*3+0] = 0.0;
    triangle0[i*3+1] = 0.0;
    triangle0[i*3+2] = 0.0;
  }
}

/* -------------------------------------------------------------------------- */

Cube & Prism::getBoundingBox(){
  
  Cube * bbox = dynamic_cast<Cube*>(&Geometry::getBoundingBox());
  
  Real cx = this->getCenter(0);
  Real cy = this->getCenter(1);
  Real cz = this->getCenter(2);
  
  bbox->setDimensions(cx, cx, cy, cy, cz, cz);
  return *bbox;
}

/* -------------------------------------------------------------------------- */

bool Prism::doIntersect(Geometry & geom){
  LM_TOIMPLEMENT;
  return false;
}

/* -------------------------------------------------------------------------- */

bool Prism::insideTriangle(Real A[2], Real B[2], Real C[2], Real P[2]){
  // Compute vectors        
  Real v0[2] = {C[0]-A[0],C[1]-A[1]};
  Real v1[2] = {B[0]-A[0],B[1]-A[1]};
  Real v2[2] = {P[0]-A[0],P[1]-A[1]};

  // Compute dot products
  Real dot00 = v0[0]*v0[0] + v0[1]*v0[1]; 
  Real dot01 = v0[0]*v1[0] + v0[1]*v1[1]; 
  Real dot02 = v0[0]*v2[0] + v0[1]*v2[1]; 
  Real dot11 = v1[0]*v1[0] + v1[1]*v1[1]; 
  Real dot12 = v1[0]*v2[0] + v1[1]*v2[1]; 

  // Compute barycentric coordinates
  Real invDenom = 1.0 / (dot00 * dot11 - dot01 * dot01);
  Real u = (dot11 * dot02 - dot01 * dot12) * invDenom;
  Real v = (dot00 * dot12 - dot01 * dot02) * invDenom;

  // Check if point is in triangle;
  return (u >= 0) && (v >= 0) && (u + v < 1);
}

/* -------------------------------------------------------------------------- */
void Prism::init(){
  //radius_square = radius_range*radius_range;
  Real norm = 0;
  for (UInt i = 0 ;  i < dim ; ++i) {
    norm += this->dir[i]*this->dir[i];
  }
  norm = std::sqrt(norm);

  // center of triangle
  base[0] = (triangle0[0] + triangle0[3] + triangle0[6])/3.0;
  base[1] = (triangle0[1] + triangle0[4] + triangle0[7])/3.0;
  base[2] = (triangle0[2] + triangle0[5] + triangle0[8])/3.0;

  for (UInt i = 0 ;  i < dim ; ++i) {
    this->dir[i] /= norm;
  }

}

/* -------------------------------------------------------------------------- */

/* LMDESC PRISM
   This geometry is the generalized description of a prism.
*/

/* LMEXAMPLE
   GEOMETRY prism PRISM TRIANGLE 0 0 0 0 0 0 0 0 0 DIR 0 0 1\\
*/

void Prism::declareParams(){
  /* LMKEYWORD TRIANGLE
     Set the coordiantes of the three points of the base triangle. \\
  */
  this->parseVectorKeyword("TRIANGLE",9,triangle0);
  /* LMKEYWORD DIR
     Set the extruding direction based on the circle
  */
  this->parseVectorKeyword("DIR",3,dir);
  /* LMKEYWORD HEIGHT
     Set the amount of extruding of the triangle
  */
  this->parseVectorKeyword("HEIGHT",1,height_range);
}
/* -------------------------------------------------------------------------- */


__END_LIBMULTISCALE__
