/**
 * @file   domain_dd_interface.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Max Hodapp <max.hodapp@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  Common interface to all DD domains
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

#ifndef __LIBMULTISCALE_DOMAIN_DD_INTERFACE_HH__
#define __LIBMULTISCALE_DOMAIN_DD_INTERFACE_HH__
/* -------------------------------------------------------------------------- */
#include "domain_interface.hh"
#include "container_mesh.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */
class Geometry;
/* -------------------------------------------------------------------------- */

/**
 * Class DomainDD
 * domain dd
 */

class DomainDDInterface : public DomainInterface{

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  
public:

  DomainDDInterface(DomainID ID,CommGroup GID):
    DomainInterface(ID,GID){
    type = DDTYPE;
  };  
  
  virtual ~DomainDDInterface(){};

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  //! return the domain geometry
  virtual Geometry & getGeom()=0;
  //! initiation function
  virtual void  init() = 0;

  //! compute displacement field for a set of positions
  virtual void computeDisplacements(std::vector<Real> & positions, 
				    std::vector<Real> & displacements){
    LM_TOIMPLEMENT;
  }

  /*! compute the (infinite-body) DD stress at a set of points:
      positions = x0 y0 z0 x1 ..., stresses = 6 per point (xx yy zz yz xz xy),
      in the DD code's own stress unit. Every rank of the DD group must call it
      with the same points; every rank gets the full sum over all segments. */
  virtual void computeStresses(std::vector<Real> & positions,
                               std::vector<Real> & stresses){
    LM_TOIMPLEMENT;
  }

  //! uniform applied stress of the DD code (xx yy zz yz xz xy, DD stress unit)
  virtual void getAppliedStress(Real * s){ for (UInt i = 0; i < 6; ++i) s[i] = 0.; }

  //! simulated time of the DD code (its own unit; ParaDiS: seconds)
  virtual Real getDDTime(){ return 0.; }

  /*! nodes owned by this rank: tags (2 ints per node: domain, index),
      positions (3 per node) and nodal forces (3 per node, DD code units) */
  virtual void getNodalData(std::vector<int> & tags, std::vector<Real> & positions,
                            std::vector<Real> & forces){
    LM_TOIMPLEMENT;
  }

  /*! external stress at DD nodes (tags as in getNodalData, 6 stresses per
      node xx yy zz yz xz xy in the DD stress unit; NaN = none). Each segment
      then feels the PK force of the mean stress of its two nodes. */
  virtual void setNodalExternalStress(const std::vector<int> & tags,
                                      const std::vector<Real> & stresses){
    LM_TOIMPLEMENT;
  }

  /*! free surfaces of a coupled continuum: planes, 10 values each
      (outward normal n(3), offset c = n.x on the plane, extent lo(3), hi(3)).
      Dislocations crossing a plane are cut at it: the outside part is removed,
      the cut ends become surface nodes that glide on the plane, and each
      surface node is closed by a straight virtual segment of length
      virtual_length along n (included in computeStresses and in the
      external stress felt by the DD segments). */
  virtual void setFreeSurfaces(const std::vector<Real> & planes, Real virtual_length){
    LM_TOIMPLEMENT;
  }

  /*! segments owned by this rank: 10 values each (x1(3), x2(3), b(3),
      kind: 0 real, 1 real with a surface node, 2 virtual) */
  virtual void getSegmentData(std::vector<Real> & segs){
    LM_TOIMPLEMENT;
  }

  //! compute displacement field for a position with a given segment
  virtual void computeBarnett(Real *A, Real *B, Real *C, Real *burg, 
			      Real *dispPointU, Real *dispPointX, Real pois){

    LM_TOIMPLEMENT;
  }

  virtual void computeClosurePoint(Real *A, Real *B, Real *burg, Real *C){
    LM_TOIMPLEMENT;
  }

  virtual void computeProjectedPoint(Real *A, Real *C, Real *burg, Real *P){
    LM_TOIMPLEMENT;
  }

  virtual void remesh(){
    LM_TOIMPLEMENT;
  }
  virtual void padInjection(Real xrange[2], Real yrange[2], Real zrange[2]){
    LM_TOIMPLEMENT;
  }
  virtual void padIntersection(Real xrange[2], Real yrange[2], Real zrange[2], Real padth){
    LM_TOIMPLEMENT;
  }
  virtual void localPadRemesh(Real padth){
    LM_TOIMPLEMENT;
  }  

  //! add segments to the dd model
  virtual void addSegments(std::vector<RefPointData> & pos,
			   std::vector<RefGenericElem> & conn,
			   std::vector<Real> & burgers,
			   std::vector<Real> & glide_normals){LM_TOIMPLEMENT;};
  
  //! Add hybrid segments to the DD model
  virtual void addHybSegments( std::vector<RefPointData>    &positions, // DD nodes in an atomistic domain
                               std::vector<RefGenericElem>  &conn,      // connectivity between DD nodes in the atomistic domain
                               Real                         threshold ) // max. distance between two adjacent DD nodes possibly generating a hybrid segment
  { LM_TOIMPLEMENT; };
  
};

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_DOMAIN_DD_INTERFACE_HH__ */
