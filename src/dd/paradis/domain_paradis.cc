/**
 * @file   domain_paradis.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Till Junge <till.junge@epfl.ch>
 * @author Moseley Philip Arthur <philip.moseley@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 * @author Max Hodapp <max.hodapp@epfl.ch>
 *
 * @date   Fri Jul 11 15:47:44 2014
 *
 * @brief  ParaDiS domain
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

/* TODO:
 * - the function addHybSegments() is currently a rudimentary implementation
 *   for simulations containing only one dislocations
 *   ==> method has to be generalized and additional checks (e.g. if hybrid
 *       segments are actually self-consistent, etc...) have to be performed to
 *       improve robustness
 * 
 */
/* -------------------------------------------------------------------------- */
#define TIMER
/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include <iostream> 
#include <map>
#include <algorithm>
#include <vector>
#include <cmath>
#define PARALLEL
#include "domain_paradis.hh"
#include "stdio.h"
#include "communicator.hh"
#include "geometry_manager.hh"

/* -------------------------------------------------------------------------- */

//ParaDiS includes
extern "C" {
  // void TimerClearAll(Home_t *home);
#  include "Typedefs.h"
#  include "Home.h"
#  include "Param.h"
  /* -------------------------------------------------------------------------- */
  Home_t * InitHome();
  void ParadisStep(Home_t *home);
  void RemeshAfterCoupling(Home_t *home);  
  void PointDisplacements(Home_t *home);
  void SegmentDisplacementsOfAtom(real8 *A, real8 *B, real8 *C, real8 *burg, 
				  real8 *dispPointU, real8 *dispPointX, 
				  real8 pois);
  void ComputeClosurePoint(real8 *A, real8 *B, real8 *burg, real8 *C);
  void ComputeProjectedPoint(real8 *A, real8 *C, real8 *burg, real8 *P);

  void GetFieldPointStress(Home_t *home, real8 x, real8 y, real8 z, real8 totStress[3][3]);
  void StressDueToSeg(real8 px, real8 py, real8 pz,
                      real8 p1x, real8 p1y, real8 p1z,
                      real8 p2x, real8 p2y, real8 p2z,
                      real8 bx, real8 by, real8 bz,
                      real8 a, real8 MU, real8 NU, real8 *stress);
  Node_t *GetNeighborNode(Home_t *home, Node_t *node, int n);
  int OrderNodes(const void *a, const void *b);
  Node_t *GetNewNativeNode(Home_t *home);
  void FreeNodeArms(Node_t *node);
  void AssignNodeToCell(Home_t *home, Node_t *node);
  void MarkNodeForceObsolete(Home_t *home, Node_t *node);
  void RemoveNode(Home_t *home, Node_t *node, int Log);
  int ChangeConnection(Home_t *home, Node_t *node1, Tag_t *tag2, Tag_t *tag3, int Log);
  void ChangeArmBurg(Home_t *home, Node_t *node1, Tag_t *tag2,
                     real8 bx, real8 by, real8 bz, real8 nx, real8 ny, real8 nz,
                     int Log, real8 del_seg_factor);
  void InsertArm(Home_t *home, Node_t *nodeA, Tag_t *nodeBtag,
                 real8 bx, real8 by, real8 bz, real8 nx, real8 ny, real8 nz,
                 int slip, int Log);
#  ifdef FPES_ON
#    include <fpcontrol.h>
#  endif
}

#undef PARALLEL

/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

void DomainPARADIS::padInjection(Real xrange[2], Real yrange[2], Real zrange[2]){
  PadInjection(this->paradis_ptr, xrange, yrange, zrange);
}

void DomainPARADIS::padIntersection(Real xrange[2], Real yrange[2], Real zrange[2], Real padth){
  PadIntersection(this->paradis_ptr, xrange, yrange, zrange, padth);
}

void DomainPARADIS::localPadRemesh(Real padth){
  LocalPadRemesh(this->paradis_ptr,padth);
}

void DomainPARADIS::remesh(){
  RemeshAfterCoupling(this->paradis_ptr);
  
  // //ParadisStep.c from line 336 to 418
  // InitTopologyExemptions(this->paradis_ptr);
  // ClearOpList(this->paradis_ptr);
  // SortNodesForCollision(this->paradis_ptr);
  // SplitMultiNodes(this->paradis_ptr);

  // CrossSlip(this->paradis_ptr);
  // HandleCollisions(this->paradis_ptr);
  // ProximityCollisions(this->paradis_ptr);
  
  // #ifdef PARALLEL
  // #ifdef PARADIS_IN_LIBMULTISCALE
  // CommSendRemesh(this->paradis_ptr);
  // #endif
  // #endif
  
  // FixRemesh(this->paradis_ptr);
  
  // Remesh(this->paradis_ptr);
  // Migrate(this->paradis_ptr);
  
  // #ifdef PARALLEL
  // #ifdef PARADIS_IN_LIBMULTISCALE  
  // RecycleGhostNodes(this->paradis_ptr);
  // #endif
  // #endif
  
  // SortNativeNodes(this->paradis_ptr);
  
  // #ifdef PARALLEL
  // #ifdef PARADIS_IN_LIBMULTISCALE    
  // CommSendGhosts(this->paradis_ptr);
  // #endif  
  // #endif
}

/* -------------------------------------------------------------------------- */

void DomainPARADIS::computeDisplacements(std::vector<Real> & positions,
                                         std::vector<Real> & displacements){
  if(positions.empty()){ displacements.clear(); return; }
  if(!this->paradis_ptr){ return;}
  // Pass data to Paradis.
  unsigned int size = positions.size();
  LM_ASSERT(size%3==0,"paradis computeDisplacements requires 3d.");
  if(displacements.size() != size) displacements.resize(size);
  this->paradis_ptr->dispPointCount = size/3;
  this->paradis_ptr->dispPointX = &positions[0];
  this->paradis_ptr->dispPointU = &displacements[0];
  // Calculate the displacements.
  PointDisplacements(this->paradis_ptr);
}
/* -------------------------------------------------------------------------- */
/* Full infinite-body stress of all DD segments at the given points (direct sum
   of the non-singular segment field, no cell cut-off and no FMM, unlike
   GetFieldPointStress which only sums the neighbouring cells). Each segment is
   counted once over all ParaDiS domains: by the domain owning the node with the
   smaller tag. Free boundaries assumed (no periodic images). Output per point:
   xx yy zz yz xz xy in Pa (ParaDiS shearModulus unit). Collective over the DD
   group. */
/* Free surfaces of a coupled continuum (DD-FEM): planes, virtual segments and
   the topology callback home->surfaceTopology. One ParaDiS instance per
   process, so file-level state is enough. */
namespace {
  struct LMFreePlane { Real n[3], c, lo[3], hi[3]; };
  std::vector<LMFreePlane> lm_free_planes;
  Real lm_virtual_length = 1e5;
  const int LM_SURFACE_NODE = 1;   // ParaDiS Node.h SURFACE_NODE
  const int LM_PINNED_NODE = 7;    // ParaDiS Node.h PINNED_NODE
  UInt lm_n_cut = 0, lm_n_removed_seg = 0, lm_n_removed_node = 0;

  Real lm_dist(const LMFreePlane & p, const Real *x){
    return p.n[0]*x[0] + p.n[1]*x[1] + p.n[2]*x[2] - p.c;
  }
  //! is the projection of x on plane p inside its extent (tangential coordinates)
  bool lm_in_extent(const LMFreePlane & p, const Real *x, Real margin){
    for (UInt i = 0; i < 3; ++i){
      if (std::fabs(p.n[i]) > 0.5) continue;
      if (x[i] < p.lo[i]-margin || x[i] > p.hi[i]+margin) return false;
    }
    return true;
  }
  //! index of a plane that x is outside of (beyond tol), -1 if none
  int lm_outside(const Real *x, Real tol){
    for (UInt k = 0; k < lm_free_planes.size(); ++k)
      if (lm_dist(lm_free_planes[k], x) > tol && lm_in_extent(lm_free_planes[k], x, tol))
        return k;
    return -1;
  }
  //! nearest plane (within extent) of a surface node
  int lm_nearest(const Real *x){
    int best = -1; Real bd = 1e300;
    for (UInt k = 0; k < lm_free_planes.size(); ++k){
      if (!lm_in_extent(lm_free_planes[k], x, 1.)) continue;
      Real d = std::fabs(lm_dist(lm_free_planes[k], x));
      if (d < bd){ bd = d; best = k; }
    }
    return best;
  }
  void lm_pos(Node_t *n, Real *x){ x[0] = n->x; x[1] = n->y; x[2] = n->z; }

  //! virtual segments: x1 (surface node), x2 = x1 + L n, b(x1->x2)
  void lm_virtual_segments(Home_t *home, std::vector<Real> & vs){
    vs.clear();
    if (lm_free_planes.empty()) return;
    for (int i = 0; i < home->newNodeKeyPtr; ++i){
      Node_t *s = home->nodeKeys[i];
      if (s == NULL || s->constraint != LM_SURFACE_NODE || s->numNbrs == 0) continue;
      Real x[3]; lm_pos(s, x);
      int k = lm_nearest(x);
      if (k < 0) continue;
      Real b[3] = {0,0,0};
      for (int a = 0; a < s->numNbrs; ++a){
        b[0] += s->burgX[a]; b[1] += s->burgY[a]; b[2] += s->burgZ[a];
      }
      if (b[0]*b[0]+b[1]*b[1]+b[2]*b[2] < 1e-20) continue;
      const LMFreePlane & p = lm_free_planes[k];
      for (UInt c = 0; c < 3; ++c) vs.push_back(x[c]);
      for (UInt c = 0; c < 3; ++c) vs.push_back(x[c] + lm_virtual_length*p.n[c]);
      // flux conservation at the surface node: b(s->virtual) = -sum b(s->arms)
      for (UInt c = 0; c < 3; ++c) vs.push_back(-b[c]);
    }
  }
  //! stress (3x3, Pa) of the virtual segments at x
  void lm_virtual_stress(Home_t *home, const std::vector<Real> & vs, const Real *x, real8 sig[3][3]){
    Param_t *param = home->param;
    real8 st[6];
    for (UInt i = 0; i < 3; ++i) for (UInt j = 0; j < 3; ++j) sig[i][j] = 0.;
    for (UInt v = 0; v < vs.size()/9; ++v){
      const Real *q = &vs[9*v];
      StressDueToSeg(x[0], x[1], x[2], q[0], q[1], q[2], q[3], q[4], q[5],
                     q[6], q[7], q[8], param->rc, param->shearModulus, param->pois, st);
      sig[0][0] += st[0]; sig[1][1] += st[1]; sig[2][2] += st[2];
      sig[0][1] += st[3]; sig[1][2] += st[4]; sig[0][2] += st[5];
    }
    sig[1][0] = sig[0][1]; sig[2][1] = sig[1][2]; sig[2][0] = sig[0][2];
  }
  std::vector<Real> lm_vsegs_cycle;   // virtual segments of the current cycle
  int lm_vsegs_cycle_id = -1;

  void lm_delete_segment(Home_t *home, Node_t *a, Node_t *b){
    Tag_t ta = a->myTag, tb = b->myTag;
    ChangeArmBurg(home, a, &tb, 0, 0, 0, 0, 0, 0, 0, 0.);
    ChangeArmBurg(home, b, &ta, 0, 0, 0, 0, 0, 0, 0, 0.);
    MarkNodeForceObsolete(home, a); MarkNodeForceObsolete(home, b);
    ++lm_n_removed_seg;
  }

  /* cut segment m (inside) - n (outside of plane p) at the plane: new surface
     node s between m and the plane; the arm n-m is removed */
  void lm_cut_segment(Home_t *home, Node_t *m, Node_t *n, const LMFreePlane & p){
    Real xm[3], xn[3]; lm_pos(m, xm); lm_pos(n, xn);
    Real dm = lm_dist(p, xm), dn = lm_dist(p, xn);
    Real t = (dn - dm) != 0. ? -dm/(dn - dm) : 1.;
    t = std::min(1., std::max(0., t));
    int arm = -1;
    for (int a = 0; a < n->numNbrs; ++a)
      if (n->nbrTag[a].domainID == m->myTag.domainID && n->nbrTag[a].index == m->myTag.index) arm = a;
    if (arm < 0) return;
    real8 bx = n->burgX[arm], by = n->burgY[arm], bz = n->burgZ[arm];   // b(n->m)
    real8 gx = n->nx[arm], gy = n->ny[arm], gz = n->nz[arm];
    int slip = n->slip ? n->slip[arm] : 0;
    Node_t *s = GetNewNativeNode(home);
    FreeNodeArms(s);
    s->native = 1;
    s->x = xm[0] + t*(xn[0]-xm[0]);
    s->y = xm[1] + t*(xn[1]-xm[1]);
    s->z = xm[2] + t*(xn[2]-xm[2]);
    s->oldx = s->x; s->oldy = s->y; s->oldz = s->z;
    s->vX = s->vY = s->vZ = 0.;
    s->oldvX = m->oldvX; s->oldvY = m->oldvY; s->oldvZ = m->oldvZ;
    s->constraint = LM_SURFACE_NODE;
    Tag_t tn = n->myTag, ts = s->myTag, tm = m->myTag;
    ChangeConnection(home, m, &tn, &ts, 0);                 // m -> s keeps b(m->n)
    InsertArm(home, s, &tm, bx, by, bz, gx, gy, gz, slip, 0); // b(s->m) = b(n->m)
    ChangeArmBurg(home, n, &tm, 0, 0, 0, 0, 0, 0, 0, 0.);   // drop n -> m
    AssignNodeToCell(home, s);
    MarkNodeForceObsolete(home, s); MarkNodeForceObsolete(home, m);
    ++lm_n_cut;
  }

  void lm_surface_topology(Home_t *home){
    if (lm_free_planes.empty()) return;
    if (home->numDomains > 1)
      LM_FATAL("DD free surfaces: only one ParaDiS domain is supported");
    const Real tol = 1e-6;
    // 1. keep surface nodes on their plane, moving them inside their glide plane
    for (int i = 0; i < home->newNodeKeyPtr; ++i){
      Node_t *s = home->nodeKeys[i];
      if (s == NULL || s->constraint != LM_SURFACE_NODE || s->numNbrs == 0) continue;
      Real x[3]; lm_pos(s, x);
      int k = lm_nearest(x);
      if (k < 0) continue;
      const LMFreePlane & p = lm_free_planes[k];
      Real g[3] = {s->nx[0], s->ny[0], s->nz[0]};
      Real gn = std::sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);
      Real d[3] = {p.n[0], p.n[1], p.n[2]};
      if (gn > 0){
        Real ng = (p.n[0]*g[0]+p.n[1]*g[1]+p.n[2]*g[2])/(gn*gn);
        for (UInt c = 0; c < 3; ++c) d[c] -= ng*g[c];
      }
      Real nd = p.n[0]*d[0]+p.n[1]*d[1]+p.n[2]*d[2];
      if (std::fabs(nd) < 1e-6) continue;   // glide plane parallel to the surface
      Real t = -lm_dist(p, x)/nd;
      s->x += t*d[0]; s->y += t*d[1]; s->z += t*d[2];
    }
    // 2. cut dislocations at the surface, remove what is outside
    std::vector<Node_t*> dead;
    for (int i = 0; i < home->newNodeKeyPtr; ++i){
      Node_t *n = home->nodeKeys[i];
      if (n == NULL || n->constraint == LM_PINNED_NODE || n->constraint == LM_SURFACE_NODE) continue;
      Real xn[3]; lm_pos(n, xn);
      int k = lm_outside(xn, tol);
      if (k < 0) continue;
      while (n->numNbrs > 0){
        Node_t *m = GetNeighborNode(home, n, 0);
        if (m == NULL) LM_FATAL("DD free surfaces: neighbour not found");
        Real xm[3]; lm_pos(m, xm);
        if (m->constraint == LM_SURFACE_NODE || lm_outside(xm, tol) >= 0) {
          lm_delete_segment(home, n, m);
          if (m->numNbrs == 0 && m->constraint == LM_SURFACE_NODE) dead.push_back(m);
        } else
          lm_cut_segment(home, m, n, lm_free_planes[k]);
      }
      dead.push_back(n);
    }
    // 3. segments lying in the surface (both ends surface nodes on one plane) have left
    for (int i = 0; i < home->newNodeKeyPtr; ++i){
      Node_t *s = home->nodeKeys[i];
      if (s == NULL || s->constraint != LM_SURFACE_NODE) continue;
      Real xs[3]; lm_pos(s, xs);
      int k = lm_nearest(xs);
      int a = 0;
      while (a < s->numNbrs){
        Node_t *m = GetNeighborNode(home, s, a);
        if (m != NULL && m->constraint == LM_SURFACE_NODE){
          Real xm[3]; lm_pos(m, xm);
          if (lm_nearest(xm) == k){ lm_delete_segment(home, s, m);
            if (m->numNbrs == 0) dead.push_back(m); continue; }
        }
        ++a;
      }
      if (s->numNbrs == 0) dead.push_back(s);
    }
    std::sort(dead.begin(), dead.end());
    dead.erase(std::unique(dead.begin(), dead.end()), dead.end());
    for (UInt d = 0; d < dead.size(); ++d)
      if (dead[d]->numNbrs == 0){ RemoveNode(home, dead[d], 0); ++lm_n_removed_node; }
  }
}

void DomainPARADIS::computeStresses(std::vector<Real> & positions,
                                    std::vector<Real> & stresses){
  Communicator &comm = Communicator::getCommunicator();
  if(!comm.amIinGroup(this->getGroupID())) return;
  LM_ASSERT(positions.size()%3==0,"computeStresses requires 3d points");
  UInt npts = positions.size()/3;
  stresses.assign(6*npts,0.);
  if(!this->paradis_ptr) return;
  Home_t *home = this->paradis_ptr;
  Param_t *param = home->param;
  if (param->xBoundType == Periodic || param->yBoundType == Periodic ||
      param->zBoundType == Periodic)
    LM_FATAL("computeStresses: periodic ParaDiS boundaries are not supported");
  real8 a = param->rc, MU = param->shearModulus, NU = param->pois;
  real8 st[6];
  for (int i = 0; i < home->newNodeKeyPtr; ++i){
    Node_t *node1 = home->nodeKeys[i];
    if (node1 == NULL) continue;
    for (int arm = 0; arm < node1->numNbrs; ++arm){
      Node_t *node2 = GetNeighborNode(home, node1, arm);
      if (node2 == NULL) continue;
      if (OrderNodes(node1, node2) >= 0) continue;
      real8 bx = node1->burgX[arm], by = node1->burgY[arm], bz = node1->burgZ[arm];
      for (UInt p = 0; p < npts; ++p){
        StressDueToSeg(positions[3*p], positions[3*p+1], positions[3*p+2],
                       node1->x, node1->y, node1->z,
                       node2->x, node2->y, node2->z,
                       bx, by, bz, a, MU, NU, st);
        // StressDueToSeg order: xx yy zz xy yz xz -> stored as xx yy zz yz xz xy
        stresses[6*p+0] += st[0];
        stresses[6*p+1] += st[1];
        stresses[6*p+2] += st[2];
        stresses[6*p+3] += st[4];
        stresses[6*p+4] += st[5];
        stresses[6*p+5] += st[3];
      }
    }
  }
  // virtual segments closing the dislocations at free surfaces
  std::vector<Real> vs;
  lm_virtual_segments(home, vs);
  for (UInt p = 0; p < npts && !vs.empty(); ++p){
    real8 sg[3][3];
    lm_virtual_stress(home, vs, &positions[3*p], sg);
    stresses[6*p+0] += sg[0][0]; stresses[6*p+1] += sg[1][1]; stresses[6*p+2] += sg[2][2];
    stresses[6*p+3] += sg[1][2]; stresses[6*p+4] += sg[0][2]; stresses[6*p+5] += sg[0][1];
  }
  if (comm.getNBprocsOnGroup(this->getGroupID()) > 1 && npts > 0)
    MPI_Allreduce(MPI_IN_PLACE, &stresses[0], 6*npts, MPI_DOUBLE, MPI_SUM,
                  comm.getMpiGroup(this->getGroupID()));
}
/* -------------------------------------------------------------------------- */
/* External nodal stress (DD-FEM superposition): stored per node tag, handed to
   ParaDiS through the home->segExtStress hook (one ParaDiS instance per
   process, so a file-level table is enough). */
namespace {
  struct NodalStress { Real s[6]; };
  std::map<std::pair<int,int>, NodalStress> lm_nodal_ext_stress;
  UInt lm_ext_stress_missing = 0;

  void lm_seg_ext_stress(Home_t *home, Node_t *node1, Node_t *node2, real8 sig[3][3]){
    Real s[6] = {0,0,0,0,0,0};
    UInt found = 0;
    Node_t *nd[2] = {node1, node2};
    for (UInt k = 0; k < 2; ++k){
      std::map<std::pair<int,int>, NodalStress>::const_iterator it =
        lm_nodal_ext_stress.find(std::make_pair(nd[k]->myTag.domainID, nd[k]->myTag.index));
      if (it == lm_nodal_ext_stress.end()) continue;
      for (UInt c = 0; c < 6; ++c) s[c] += it->second.s[c];
      ++found;
    }
    if (found == 0) ++lm_ext_stress_missing;
    else for (UInt c = 0; c < 6; ++c) s[c] /= found;
    // stored as xx yy zz yz xz xy
    sig[0][0] = s[0]; sig[1][1] = s[1]; sig[2][2] = s[2];
    sig[1][2] = sig[2][1] = s[3];
    sig[0][2] = sig[2][0] = s[4];
    sig[0][1] = sig[1][0] = s[5];
    // stress of the virtual segments (free surfaces) at the segment midpoint
    if (!lm_free_planes.empty()){
      if (lm_vsegs_cycle_id != home->cycle){
        lm_virtual_segments(home, lm_vsegs_cycle); lm_vsegs_cycle_id = home->cycle;
      }
      if (!lm_vsegs_cycle.empty()){
        Real xm[3] = {.5*(node1->x+node2->x), .5*(node1->y+node2->y), .5*(node1->z+node2->z)};
        real8 sv[3][3];
        lm_virtual_stress(home, lm_vsegs_cycle, xm, sv);
        for (UInt i = 0; i < 3; ++i) for (UInt j = 0; j < 3; ++j) sig[i][j] += sv[i][j];
      }
    }
  }
}

void DomainPARADIS::getNodalData(std::vector<int> & tags, std::vector<Real> & positions,
                                 std::vector<Real> & forces){
  tags.clear(); positions.clear(); forces.clear();
  Communicator &comm = Communicator::getCommunicator();
  if(!comm.amIinGroup(this->getGroupID()) || !this->paradis_ptr) return;
  Home_t *home = this->paradis_ptr;
  for (int i = 0; i < home->newNodeKeyPtr; ++i){
    Node_t *node = home->nodeKeys[i];
    if (node == NULL) continue;
    tags.push_back(node->myTag.domainID); tags.push_back(node->myTag.index);
    positions.push_back(node->x); positions.push_back(node->y); positions.push_back(node->z);
    forces.push_back(node->fX); forces.push_back(node->fY); forces.push_back(node->fZ);
  }
}

void DomainPARADIS::setNodalExternalStress(const std::vector<int> & tags,
                                           const std::vector<Real> & stresses){
  Communicator &comm = Communicator::getCommunicator();
  if(!comm.amIinGroup(this->getGroupID()) || !this->paradis_ptr) return;
  LM_ASSERT(stresses.size() == 3*tags.size(), "setNodalExternalStress: 2 tags and 6 stresses per node");
  if (lm_ext_stress_missing > 0)
    DUMP("ParaDiS external nodal stress: " << lm_ext_stress_missing
         << " segment evaluations without a value since the last update (new nodes)", DBG_MESSAGE);
  lm_ext_stress_missing = 0;
  lm_nodal_ext_stress.clear();
  for (UInt n = 0; n < tags.size()/2; ++n){
    NodalStress v;
    bool ok = true;
    for (UInt c = 0; c < 6; ++c){ v.s[c] = stresses[6*n+c]; ok = ok && std::isfinite(v.s[c]); }
    if (!ok) for (UInt c = 0; c < 6; ++c) v.s[c] = 0.;   // outside the FEM body
    lm_nodal_ext_stress[std::make_pair(tags[2*n], tags[2*n+1])] = v;
  }
  this->paradis_ptr->segExtStress = &lm_seg_ext_stress;
}

void DomainPARADIS::setFreeSurfaces(const std::vector<Real> & planes, Real virtual_length){
  Communicator &comm = Communicator::getCommunicator();
  if(!comm.amIinGroup(this->getGroupID()) || !this->paradis_ptr) return;
  LM_ASSERT(planes.size()%10 == 0, "setFreeSurfaces: 10 values per plane");
  lm_free_planes.clear();
  for (UInt k = 0; k < planes.size()/10; ++k){
    LMFreePlane p;
    for (UInt c = 0; c < 3; ++c){ p.n[c] = planes[10*k+c]; p.lo[c] = planes[10*k+4+c]; p.hi[c] = planes[10*k+7+c]; }
    p.c = planes[10*k+3];
    lm_free_planes.push_back(p);
    DUMP("ParaDiS free surface " << k << ": n = (" << p.n[0] << "," << p.n[1] << "," << p.n[2]
         << "), n.x = " << p.c, DBG_MESSAGE);
  }
  lm_virtual_length = virtual_length;
  this->paradis_ptr->surfaceTopology = &lm_surface_topology;
  this->paradis_ptr->segExtStress = &lm_seg_ext_stress;
}

void DomainPARADIS::getSegmentData(std::vector<Real> & segs){
  segs.clear();
  Communicator &comm = Communicator::getCommunicator();
  if(!comm.amIinGroup(this->getGroupID()) || !this->paradis_ptr) return;
  Home_t *home = this->paradis_ptr;
  for (int i = 0; i < home->newNodeKeyPtr; ++i){
    Node_t *n1 = home->nodeKeys[i];
    if (n1 == NULL) continue;
    for (int a = 0; a < n1->numNbrs; ++a){
      Node_t *n2 = GetNeighborNode(home, n1, a);
      if (n2 == NULL || OrderNodes(n1, n2) >= 0) continue;
      segs.push_back(n1->x); segs.push_back(n1->y); segs.push_back(n1->z);
      segs.push_back(n2->x); segs.push_back(n2->y); segs.push_back(n2->z);
      segs.push_back(n1->burgX[a]); segs.push_back(n1->burgY[a]); segs.push_back(n1->burgZ[a]);
      segs.push_back((n1->constraint == LM_SURFACE_NODE || n2->constraint == LM_SURFACE_NODE) ? 1. : 0.);
    }
  }
  std::vector<Real> vs;
  lm_virtual_segments(home, vs);
  for (UInt v = 0; v < vs.size()/9; ++v){
    for (UInt c = 0; c < 9; ++c) segs.push_back(vs[9*v+c]);
    segs.push_back(2.);
  }
  if (lm_n_cut + lm_n_removed_seg + lm_n_removed_node > 0)
    DUMP("ParaDiS free surfaces: " << lm_n_cut << " segments cut, " << lm_n_removed_seg
         << " removed, " << lm_n_removed_node << " nodes removed so far", DBG_MESSAGE);
}
/* -------------------------------------------------------------------------- */

void DomainPARADIS::computeBarnett(Real *A, Real *B, Real *C, Real *burg, 
				   Real *dispPointU, Real *dispPointX, Real pois){
  SegmentDisplacementsOfAtom(A, B, C, burg, dispPointU, dispPointX, pois);
}

/* -------------------------------------------------------------------------- */
void DomainPARADIS::computeClosurePoint(Real *A, Real *B, Real *burg, Real *C){
  ComputeClosurePoint(A, B, burg, C);
}
/* -------------------------------------------------------------------------- */
void DomainPARADIS::computeProjectedPoint(Real *A, Real *C, Real *burg, Real *P){
  ComputeProjectedPoint(A, C, burg, P);
}
/* -------------------------------------------------------------------------- */

void  DomainPARADIS::init(){
  Communicator &comm = Communicator::getCommunicator();
  if(!comm.amIinGroup(this->getGroupID())) return;
  const UInt nbprocs = comm.getNBprocsOnGroup(this->getGroupID());

  // Mostly taken from ParaDiS source files Main.c and ParadisInit.c
  
  char dlb_flag[] = "-r";
  char datafile_flag[] = "-d";
  char ctrlfile_flag[] = "-c";
  char fake_argv0[] = "IGNORED";
  char datafile_name[datafilename.size()+1],
  controlfile_name[controlfilename.size()+1],
  mobilityfile_name[mobilityfilename.size()+1],
  dlb_num[64];
  strcpy(datafile_name, datafilename.c_str());
  strcpy(controlfile_name,controlfilename.c_str());
  strcpy(mobilityfile_name,mobilityfilename.c_str());
  sprintf(dlb_num, "%d", numDLBCycles);

  char* argv[8] = {fake_argv0, 
		   datafile_flag, datafile_name, dlb_flag, dlb_num, 
		   ctrlfile_flag, controlfile_name,
		   mobilityfile_name};

  unsigned int argc = 8;

  /*
   *      On some systems, the getrusage() call made by Meminfo() to get
   *      the memory resident set size does not work properly.  In those
   *      cases, the function will try to return the current heap size
   *      instead.  This initial call allows meminfo() to get a copy of
   *      the original heap pointer so subsequent calls can calculate the
   *      heap size by taking the difference of the original and current
   *      heap pointers.
   */
  Meminfo(&(this->memSize));

  /*
   *      On linux systems (e.g. MCR) if built to have floating point exceptions
   *      turned on, invoke macro to do so
   */
#ifdef FPES_ON
  unmask_std_fpes();
#endif

  this->paradis_ptr = InitHome();
  TimerInit(this->paradis_ptr);
  TimerStart(this->paradis_ptr, TOTAL_TIME);
  TimerStart(this->paradis_ptr, INITIALIZE);

  if(comm.groupRank(lm_my_proc_id,this->getGroupID())==0)
    std::cout<<"BEGIN: Initialize ParaDiS on "<<nbprocs<<" processors."<<std::endl;
  Initialize(this->paradis_ptr, argc, argv, comm.getMpiGroup(this->getGroupID()));

  if (strcmp(this->paradis_ptr->param->timestepIntegrator,
             "trapezoidtimestep") != 0) {
    LM_FATAL("The timestep integrator for ParaDiS needs to be "
             << "\"trapezoidtimestep\" in order for ParaDis to work with "
             << "LibMultiscale. You specified \"timestepIntegrator = "
             << this->paradis_ptr->param->timestepIntegrator
             << "\" in the control file \""
             << controlfilename <<"\".");
  }
  TimerStop(this->paradis_ptr, INITIALIZE);

  if(nbprocs > 1) MPI_Barrier(this->paradis_ptr->MPI_COMM_PARADIS);
  if(this->startCycle!=0){
    std::cout<<"[WARNING] ParaDiS will start at cycle="<<this->startCycle<<std::endl;
  }
  this->paradis_ptr->param->timeMax = this->timestep;
  this->paradis_ptr->cycle = this->paradis_ptr->param->cycleStart;
  
  if(load_type != -1){
    this->paradis_ptr->param->loadType = this->load_type;
    for (UInt i=0; i<6; i++)
      this->paradis_ptr->param->appliedStress[i] = this->applied_stress[i];
    printf("Set appliedStress in Libmultiscale");
  }
  
  /*
   *      Perform the needed number (if any) of load-balance-only
   *      steps before doing the main processing loop.  These steps
   *      perform only the minimal amount of stuff needed to
   *      estimate per-process load, move boundaries and migrate
   *      nodes among processsors to get a good initial balance.
   */
  time_t tp;
  int initialDLBCycles = this->paradis_ptr->param->numDLBCycles;
  TimerStart(this->paradis_ptr, INITIALIZE);
  if((this->paradis_ptr->myDomain == 0) && (initialDLBCycles != 0)){
    time(&tp);
    printf("  +++ Beginning %d load-balancing steps at %s",
           initialDLBCycles, asctime(localtime(&tp)));
  }
  while(this->paradis_ptr->param->numDLBCycles > 0){
    ParadisStep(this->paradis_ptr);
    this->paradis_ptr->cycle++;
    this->paradis_ptr->param->numDLBCycles--;
  }
  if((this->paradis_ptr->myDomain == 0) && (initialDLBCycles != 0)){
    time(&tp);
    printf("  +++ Completed load-balancing steps at %s", asctime(localtime(&tp)));
  }
  TimerStop(this->paradis_ptr, INITIALIZE);


  /*
   *      Any time spent doing the initial DLB-only steps should
   *      just be attributed to initialization time, so be sure to
   *      reset the other timers before going into the main
   *      computational loop
   */
  TimerInitDLBReset(this->paradis_ptr);
  /*
   *      The cycle number has been incremented during the initial
   *      load-balance steps, and previous steps so reset it to the
   *      proper startingvalue before entering the main processing loop.
   *      In paradis, cycle uses 1-based indexing.
   */
  this->paradis_ptr->cycle = this->paradis_ptr->param->cycleStart;
  this->paradis_ptr->cycleLMS = 1;

  this->getContainerNodes().setGrain(this->paradis_ptr);
  //  this->getContainerDisplacements().setGrain(this->paradis_ptr);

  // Debug tests.
  ContainerPARADISNode::iterator dbgNodes = this->getContainerNodes().getIterator();
#ifndef LM_OPTIMIZED
  unsigned int counter = 0;
#endif
  DUMP("Printing all initial ParaDiS nodes...",DBG_INFO);
  for(RefPARADISNode node=dbgNodes.getFirst(); !dbgNodes.end(); node=dbgNodes.getNext()){
    DUMP("Processor "<<lm_my_proc_id<<", Node "<<++counter<<"("
         << node.position(0)<<", "<<node.position(1)
         <<", "<<node.position(2)<<")", DBG_INFO);
  }
  //ContainerPARADISDisplacement displs = this->getContainerDisplacements();
  //  DUMP("Number of ParaDiS displacement fieldpoints: "<<displs.size(), DBG_INFO);
  // End debug tests.

  if(this->paradis_ptr->myDomain==0)
    std::cout<<"END: Initialize ParaDiS on "<<nbprocs<<" processors."<<std::endl;
  this->dd_container.setRelease(INITIAL_MODEL_RELEASE);
}

/* -------------------------------------------------------------------------- */


void DomainPARADIS::performStep1(){
  this->paradis_ptr->param->timeLMSCycle = 0.;
  if(this->paradis_ptr->cycleLMS >= this->startCycle){  
    while (this->paradis_ptr->param->timeLMSCycle < this->paradis_ptr->param->timeMax){
      STARTTIMER("ParadisStep");      
      ParadisStep(this->paradis_ptr);
      TimerClearAll(this->paradis_ptr);
      STOPTIMER("ParadisStep");
    }
  }
  
  this->paradis_ptr->cycleLMS++;
  this->dd_container.incRelease();

  if(this->boundary){
    Cube & c = GeometryManager::getManager().getGeometry(this->geom)->getBoundingBox();
    const Quantity<Length,3> & maxval = c.getXmax();
    const Quantity<Length,3> & minval = c.getXmin();
    
    // Geometry* dd  = GeometryManager::getManager().getGeometry(this->geom);
    // Cube & dd_cube = dynamic_cast<Cube&>(*dd);

    // to mimic strong grain boundary...
    // Real xmin = this->paradis_ptr->param->xBoundMin + 10.0;
    // Real xmax = this->paradis_ptr->param->xBoundMax - 10.0;
    // Real ymin = this->paradis_ptr->param->yBoundMin + 10.0;
    // Real ymax = this->paradis_ptr->param->yBoundMax - 10.0;
    // Real zmin = this->paradis_ptr->param->zBoundMin + 10.0;
    // Real zmax = this->paradis_ptr->param->zBoundMax - 10.0;

    // Real xmin = this->paradis_ptr->param->xBoundMin;
    // Real xmax = this->paradis_ptr->param->xBoundMax;
    // Real ymin = this->paradis_ptr->param->yBoundMin;
    // Real ymax = this->paradis_ptr->param->yBoundMax;
    // Real zmin = this->paradis_ptr->param->zBoundMin;
    // Real zmax = this->paradis_ptr->param->zBoundMax;
    Real xmin = minval[0];
    Real xmax = maxval[0];
    Real ymin = minval[1];
    Real ymax = maxval[1];
    Real zmin = minval[2];
    Real zmax = maxval[2];
    ContainerPARADISNode::iterator ddNodes = this->getContainerNodes().getIterator();    
    for(RefPARADISNode node=ddNodes.getFirst(); !ddNodes.end(); node=ddNodes.getNext()){
      if( (xmin>node.position(0)) || (node.position(0)>xmax) ||
	  (ymin>node.position(1)) || (node.position(1)>ymax) ||
	  (zmin>node.position(2)) || (node.position(2)>zmax) ){
	node.setSlave();
	//node.constrain();
      }
    }
  }
}
/* -------------------------------------------------------------------------- */

void DomainPARADIS::performStep2(){
  // this->paradis_ptr->param->timeLMSCycle = 0.;
  // while (this->paradis_ptr->param->timeLMSCycle < this->paradis_ptr->param->timeMax){
  //   ParadisStep(this->paradis_ptr);
  //   TimerClearAll(this->paradis_ptr);
  // }
  // this->paradis_ptr->cycleLMS++;
  // this->dd_container.incRelease();

}

void DomainPARADIS::performStep3(){}
void DomainPARADIS::performStep4(){}
void DomainPARADIS::performStep5(){}


/* -------------------------------------------------------------------------- */

void DomainPARADIS::addSegments(std::vector<RefPointData> & positions,
				std::vector<RefGenericElem> & conn,
				std::vector<Real> & burgers,
				std::vector<Real> & normals){

  UInt nb_points = positions.size();

  std::vector<Node_t *> created_nodes;
  std::vector<UInt> numNbrs;

  for (UInt i = 0; i < nb_points; ++i) {
    Node_t *newNode = GetNewNativeNode(this->paradis_ptr);

    newNode->x = positions[i].position(0);
    newNode->y = positions[i].position(1);
    newNode->z = positions[i].position(2);

    newNode->native = 1;
    newNode->constraint = 7; 

    newNode->oldvX = 0.0;
    newNode->oldvY = 0.0;
    newNode->oldvZ = 0.0;

    AssignNodeToCell(this->paradis_ptr, newNode); 

    created_nodes.push_back(newNode);
  }

  numNbrs.resize(created_nodes.size());

  UInt nb_elem = conn.size();
  for (UInt i = 0; i < nb_elem; ++i) {
    RefGenericElem & el = conn[i];
    LM_ASSERT(el.conn.size() == 2,
	      "we cannot add other things than segments to DD model");
    for (UInt n = 0; n < 2; ++n) {
      UInt nd = el.conn[n];
      ++numNbrs[nd];
    }
  }

  for (UInt i = 0; i < nb_points; ++i) {
    Node_t *newNode = created_nodes[i];
    AllocNodeArms(newNode, numNbrs[i]); 
    numNbrs[i] = 0;
  }

  for (UInt i = 0; i < nb_elem; ++i) {
    RefGenericElem & el = conn[i];
    UInt nd_src = el.conn[0];
    UInt nd_dst = el.conn[1];

    Node_t * srcNode = created_nodes[nd_src];
    Node_t * dstNode = created_nodes[nd_dst];

    UInt & current_arm_src = numNbrs[nd_src];
    UInt & current_arm_dst = numNbrs[nd_dst];

    srcNode->nbrTag[current_arm_src].domainID = dstNode->myTag.domainID;
    srcNode->nbrTag[current_arm_src].index    = dstNode->myTag.index;

    srcNode->burgX[current_arm_src] = burgers[3*i+0];
    srcNode->burgY[current_arm_src] = burgers[3*i+1];
    srcNode->burgZ[current_arm_src] = burgers[3*i+2];

    srcNode->nx[current_arm_src] = normals[3*i+0];
    srcNode->ny[current_arm_src] = normals[3*i+1];
    srcNode->nz[current_arm_src] = normals[3*i+2];

    dstNode->nbrTag[current_arm_dst].domainID = srcNode->myTag.domainID;
    dstNode->nbrTag[current_arm_dst].index    = srcNode->myTag.index;

    dstNode->burgX[current_arm_dst] = -1.*burgers[3*i+0];
    dstNode->burgY[current_arm_dst] = -1.*burgers[3*i+1];
    dstNode->burgZ[current_arm_dst] = -1.*burgers[3*i+2];

    dstNode->nx[current_arm_dst] = normals[3*i+0];
    dstNode->ny[current_arm_dst] = normals[3*i+1];
    dstNode->nz[current_arm_dst] = normals[3*i+2];

    ++current_arm_src;
    ++current_arm_dst;
  }

  for (UInt i = 0; i < nb_points; ++i) {
    if (numNbrs[i] == 1){
      created_nodes[i]->constraint = PINNED_NODE;
      // Add all pinned nodes to the list of (possible) hybrid nodes
      nh_l_conInt.push_back( created_nodes[i] );
    }
  }
}

/* -------------------------------------------------------------------------- */


void DomainPARADIS::imageForce(const double* position, const double* normal, double* force)
{
  /*computes the image forces on a interface given by it's normal vector and position
    needed for basic CADD
  */
  unsigned int n_dim = 3;
  double totStress[3][3];
  GetFieldPointStress(this->paradis_ptr, position[0], position[1], position[2], totStress);
  for (unsigned int i = 0; i < n_dim; ++i) {
    force[i] = 0.;
    for (unsigned int j = 0; j < n_dim; ++j) {
      force[i] += totStress[i][j]*normal[j];
    }
  }

}//CHANGE THIS?
/* -------------------------------------------------------------------------- */

/* Configure segment connecting two nodes */

void setNodeArm( Node_t     *nh_src,
                 Node_t     *nh_dst,
                 const UInt idxArmSrc,
                 const UInt idxArmDst,
                 const Real *burgersVec,
                 const Real *gpNormVec )
{
  /* Source node */
  
  nh_src->nbrTag[idxArmSrc].domainID = nh_dst->myTag.domainID;
  nh_src->nbrTag[idxArmSrc].index    = nh_dst->myTag.index;

  nh_src->burgX[idxArmSrc] = burgersVec[0];
  nh_src->burgY[idxArmSrc] = burgersVec[1];
  nh_src->burgZ[idxArmSrc] = burgersVec[2];

  nh_src->nx[idxArmSrc] = gpNormVec[0];
  nh_src->ny[idxArmSrc] = gpNormVec[1];
  nh_src->nz[idxArmSrc] = gpNormVec[2];
  
  /* Distributive node */
  
  nh_dst->nbrTag[idxArmDst].domainID = nh_src->myTag.domainID;
  nh_dst->nbrTag[idxArmDst].index    = nh_src->myTag.index;

  nh_dst->burgX[idxArmDst] = -burgersVec[0];
  nh_dst->burgY[idxArmDst] = -burgersVec[1];
  nh_dst->burgZ[idxArmDst] = -burgersVec[2];

  nh_dst->nx[idxArmDst] = gpNormVec[0];
  nh_dst->ny[idxArmDst] = gpNormVec[1];
  nh_dst->nz[idxArmDst] = gpNormVec[2];
}
/* -------------------------------------------------------------------------- */

/* Orthogonal projection of a node onto the glide plane */

inline void projectNodeOnGP( Node_t     *nh_src,    // source node
                             Node_t     *nh_dst,    // inheriting node
                             const UInt idxArmSrc ) // arm index of source node connecting to the inheriting node 
{
  Real alpha = nh_src->nx[idxArmSrc]*( nh_src->x - nh_dst->x ) + nh_src->ny[idxArmSrc]*( nh_src->y - nh_dst->y ) + nh_src->nz[idxArmSrc]*( nh_src->z - nh_dst->z );
  
  nh_dst->x += alpha*nh_src->nx[idxArmSrc];
  nh_dst->y += alpha*nh_src->ny[idxArmSrc];
  nh_dst->z += alpha*nh_src->nz[idxArmSrc];
}
/* -------------------------------------------------------------------------- */

/* Add hybrid segments to an existing DD line crossing an interface */

// NOTE: test version --> the method assumes that the mesh struct carries only 1 dislocation!!
// NOTE: it is further assumed that the node of hybrid DD line in the continuum
//       connecting to a node in the atomistic domain remains the nearest node
//       to the interface during a simulation!
// NOTE: there is no particular check performed if "continuum" DD nodes
//       previously connected to a DD node in the atomistic domain retain the
//       this connectivity!!!
// NOTE: 

void DomainPARADIS::addHybSegments( std::vector<RefPointData>      &positions,  // DD nodes in an atomistic domain
                                    std::vector<RefGenericElem>    &conn,       // connectivity between DD nodes in the atomistic domain
                                    Real                           threshold )  // max. distance between two adjacent DD nodes possibly generating a hybrid segment
{
  UInt nb_points = positions.size();
  Real dist;
  Real pos_ato[3], pos_con[3];
  Real burgersVec[3], gpNormVec[3];
  // Containers/Lists
  std::vector< UInt > numNbrs;
  // ParaDis
  Node_t *nh, *nh_conInt1 = NULL, *nh_conInt2 = NULL;
  // ParaDis - Iterators
  std::vector< Node_t * >::iterator nh_it;
  /* ------------------------------------------------------------------------ */
  // Delete all existing DD segments in the atomistic domain
  // NOTE: the FreeNode() function doesn't remove the segments associated with the node to delete
  //       --> more precisely, they are not deallocated
  //       --> this is of no particular issue since one can call ReallocNodeArms() in step 3)
  
  for (nh_it = created_nodes.begin(); nh_it != created_nodes.end(); ++nh_it)
  {
    FreeNode( paradis_ptr, (*nh_it)->myTag.index );
  }
  
  created_nodes.clear();
  /* ------------------------------------------------------------------------ */
  
  /* 1) Import new nodes in ParaDis */
  
  for (UInt i = 0; i < nb_points; ++i)
  {
    nh = GetNewNativeNode(this->paradis_ptr);
    
    nh->x = positions[i].position(0);
    nh->y = positions[i].position(1);
    nh->z = positions[i].position(2);

    nh->native = 1;
    nh->constraint = PINNED_NODE; // nodes in an atomistic domain remain always fixed

    nh->oldvX = 0.0;
    nh->oldvY = 0.0;
    nh->oldvZ = 0.0;

    AssignNodeToCell(this->paradis_ptr, nh); 

    created_nodes.push_back(nh);
  }
  
  numNbrs.resize(created_nodes.size());
  /* ------------------------------------------------------------------------ */
  
  /* 2) Find nearest neighbor(s) in the continuum */
  
  // 2.1) First node
  nh = created_nodes[0];
  
  pos_ato[0] = nh->x;
  pos_ato[1] = nh->y;
  pos_ato[2] = nh->z;
  
  for ( nh_it = this->nh_l_conInt.begin(); nh_it != this->nh_l_conInt.end(); ++nh_it ) {
    // Position of "continuum" node
    pos_con[0] = (*nh_it)->x;
    pos_con[1] = (*nh_it)->y;
    pos_con[2] = (*nh_it)->z;
    // Compute the distance between the continuum and the 
    dist = sqrt(   (pos_ato[0] - pos_con[0])*(pos_ato[0] - pos_con[0])
                 + (pos_ato[1] - pos_con[1])*(pos_ato[1] - pos_con[1])
                 + (pos_ato[2] - pos_con[2])*(pos_ato[2] - pos_con[2]) );
    // If distance is smaller than a prescribed threshold
    //   --> mark the node as a neighbor of the first "atomistic" DD node
    if ( dist < threshold ) {
      nh_conInt1 = *nh_it;
      numNbrs[0] = 1;
      break;
    }
  }
  
  // 2.2) Last node
  nh = created_nodes[nb_points-1];
  
  pos_ato[0] = nh->x;
  pos_ato[1] = nh->y;
  pos_ato[2] = nh->z;
  
  for ( nh_it = this->nh_l_conInt.begin(); nh_it != this->nh_l_conInt.end(); ++nh_it ) {
    // Position of "continuum" node
    pos_con[0] = (*nh_it)->x;
    pos_con[1] = (*nh_it)->y;
    pos_con[2] = (*nh_it)->z;
    // Compute the distance between the continuum and the 
    dist = sqrt(   (pos_ato[0] - pos_con[0])*(pos_ato[0] - pos_con[0])
                 + (pos_ato[1] - pos_con[1])*(pos_ato[1] - pos_con[1])
                 + (pos_ato[2] - pos_con[2])*(pos_ato[2] - pos_con[2]) );
    // If distance is smaller than a prescribed threshold
    //   --> mark the node as a neighbor of the last "atomistic" DD node
    if ( dist < threshold ) {
      nh_conInt2 = *nh_it;
      numNbrs[nb_points-1] = 1;
      break;
    }
  }
  /* ------------------------------------------------------------------------ */
  
  /* 3) Import connectivity and allocate memory for segment info */
  
  UInt nb_elem = conn.size();
  for (UInt i = 0; i < nb_elem; ++i) {
    RefGenericElem & el = conn[i];
    LM_ASSERT(el.conn.size() == 2,
          "we cannot add other things than segments to DD model");
    for (UInt n = 0; n < 2; ++n) {
      UInt nd = el.conn[n];
      ++numNbrs[nd];
    }
  }

  for (UInt i = 0; i < nb_points; ++i)
  {
    ReallocNodeArms( created_nodes[i], numNbrs[i] ); 
//     AllocNodeArms(newNode, numNbrs[i]); 
    numNbrs[i] = 0;
  }
  /* ------------------------------------------------------------------------ */
  
  /* 4) Connect atomistic and continuum DD line */
  
  // 4.1) First interface node in the continuum connects to the atomistic DD line
  if ( ( nh_conInt1 != NULL ) && ( nh_conInt2 == NULL ) ) {
    // Get the Burgers vector of the dislocation
    burgersVec[0] = nh_conInt1->burgX[0];
    burgersVec[1] = nh_conInt1->burgY[0];
    burgersVec[2] = nh_conInt1->burgZ[0];
    // Get the normal vector of the glide plane
    gpNormVec[0] = nh_conInt1->nx[0];
    gpNormVec[1] = nh_conInt1->ny[0];
    gpNormVec[2] = nh_conInt1->nz[0];
    // Re-allocate memory for the hybrid segment if necessary (--> should only be done once before the first iteration)
    if ( nh_conInt1->numNbrs < 2 ) {
      ReallocNodeArms( nh_conInt1, 2 );
      nh_conInt1->constraint = UNCONSTRAINED;
    }
    // Establish connectivity between nodes in the continuum and the atomistic domain ...
    setNodeArm( nh_conInt1, created_nodes[0], 1, 0, burgersVec, gpNormVec );
//     // ... and set homogeneous Dirichlet conditions on the other node (--> u=0 <=> pinned node)
//     created_nodes[nb_points-1]->constraint = PINNED_NODE; 
    // Project atomistic DD node on the glide plane
    projectNodeOnGP( nh_conInt1, created_nodes[0], 1 );
    
    ++numNbrs[0];
  }
  // 4.2) Last interface node in the continuum connects to the atomistic DD line
  else if ( ( nh_conInt1 == NULL ) && ( nh_conInt2 != NULL ) ) {
    // Get the Burgers vector of the dislocation
    burgersVec[0] = nh_conInt2->burgX[0];
    burgersVec[1] = nh_conInt2->burgY[0];
    burgersVec[2] = nh_conInt2->burgZ[0];
    // Get the normal vector of the glide plane
    gpNormVec[0] = nh_conInt2->nx[0];
    gpNormVec[1] = nh_conInt2->ny[0];
    gpNormVec[2] = nh_conInt2->nz[0];
    // Re-allocate memory for the hybrid segment if necessary (--> should only be done once before the first iteration)
    if ( nh_conInt2->numNbrs < 2 ) {
      ReallocNodeArms( nh_conInt2, 2 );
      nh_conInt2->constraint = UNCONSTRAINED;
    }
    // Establish connectivity between nodes in the continuum and the atomistic domain ...
    setNodeArm( nh_conInt2, created_nodes[nb_points-1], 1, 0, burgersVec, gpNormVec );
//     // ... and set homogeneous Dirichlet conditions on the other node (--> u=0 <=> pinned node)
//     created_nodes[0]->constraint = PINNED_NODE;
    // Project atomistic DD node on the glide plane
    projectNodeOnGP( nh_conInt2, created_nodes[nb_points-1], 1 );
    
    ++numNbrs[nb_points-1];
  }
  // 4.3) Both interfaces nodes in the continuum connects to the atomistic DD line
  else if ( ( nh_conInt1 != NULL ) && ( nh_conInt2 != NULL ) ) {
    // Get the Burgers vector of the dislocation
    burgersVec[0] = nh_conInt1->burgX[0];
    burgersVec[1] = nh_conInt1->burgY[0];
    burgersVec[2] = nh_conInt1->burgZ[0];
    // Get the normal vector of the glide plane
    gpNormVec[0] = nh_conInt1->nx[0];
    gpNormVec[1] = nh_conInt1->ny[0];
    gpNormVec[2] = nh_conInt1->nz[0];
    // Re-allocate memory for the hybrid segment if necessary (--> should only be done once before the first iteration)
    if ( nh_conInt1->numNbrs < 2 )  { ReallocNodeArms( nh_conInt1, 2 );     nh_conInt1->constraint = UNCONSTRAINED; }
    if ( nh_conInt2->numNbrs < 2 )  { ReallocNodeArms( nh_conInt2, 2 );     nh_conInt2->constraint = UNCONSTRAINED; }
    // Establish connectivity between nodes in the continuum and the atomistic domain
    setNodeArm( nh_conInt1, created_nodes[0]          , 1, 0, burgersVec, gpNormVec );
    setNodeArm( nh_conInt2, created_nodes[nb_points-1], 1, 0, burgersVec, gpNormVec );
    // Project atomistic DD nodes on the glide plane
    projectNodeOnGP( nh_conInt1, created_nodes[0]          , 1 );
    projectNodeOnGP( nh_conInt1, created_nodes[nb_points-1], 1 );
    
    ++numNbrs[0];
    ++numNbrs[nb_points-1];
  }
  else {
    LM_FATAL(                                             std::endl <<
              "Hybrid dislocation failed to connect!!" << std::endl );
  }
  /* ------------------------------------------------------------------------ */
  
  /* 5) Now connect the remainder of the hybrid dislocation line in the atomistic domain */
  
  for (UInt i=0; i<nb_elem; ++i ) {
    // Get connectivity
    RefGenericElem &el = conn[i];
    UInt idxNhSrc = el.conn[0];
    UInt idxNhDst = el.conn[1];
    UInt &idxArmSrc = numNbrs[idxNhSrc];
    UInt &idxArmDst = numNbrs[idxNhDst];
    // Update arm information for each node of segment i
    setNodeArm( created_nodes[idxNhSrc], created_nodes[idxNhDst], idxArmSrc, idxArmDst, burgersVec, gpNormVec );
    // Project atomistic DD node on the glide plane
    projectNodeOnGP( created_nodes[idxNhSrc], created_nodes[idxNhDst], idxArmSrc );
    
    ++idxArmSrc;
    ++idxArmDst;
  }
}

/* -------------------------------------------------------------------------- */
UInt DomainPARADIS::getNBNodes()
{
  ContainerPARADISNode::iterator dbgNodes = this->getContainerNodes().getIterator();
  UInt counter = 0;
  for(RefPARADISNode node=dbgNodes.getFirst(); !dbgNodes.end(); node=dbgNodes.getNext()){
    ++counter;
  }
  //  return this->paradis_ptr->param->nodeCount;
  return counter;
}
/* -------------------------------------------------------------------------- */
Real DomainPARADIS::getShearModulus()
{
  return this->paradis_ptr->param->shearModulus;
}
/* -------------------------------------------------------------------------- */
Real DomainPARADIS::getXmin(UInt dim)
{
  if(dim == 0)
    return this->paradis_ptr->param->xBoundMin;    
  else if (dim == 1)
    return this->paradis_ptr->param->yBoundMin;    
  else if (dim == 2)
    return this->paradis_ptr->param->zBoundMin;    
  else 
    LM_FATAL("Unknown dimension");
}
/* -------------------------------------------------------------------------- */
Real DomainPARADIS::getXmax(UInt dim)
{
  if(dim == 0)
    return this->paradis_ptr->param->xBoundMax;    
  else if (dim == 1)
    return this->paradis_ptr->param->yBoundMax;    
  else if (dim == 2)
    return this->paradis_ptr->param->zBoundMax;    
  else 
    LM_FATAL("Unknown dimension");
}
/* -------------------------------------------------------------------------- */
void DomainPARADIS::freenodearm(UInt index)
{
  Node_t node = *paradis_ptr->nodeKeys[index];
  FreeNodeArms(&node);
}
/* -------------------------------------------------------------------------- */
void DomainPARADIS::freenode(UInt index)
{
  Node_t node = *paradis_ptr->nodeKeys[index];
  FreeNodeArms(&node);
}

/* -------------------------------------------------------------------------- */
bool DomainPARADIS::is_it_bound()
{
  // ContainerPARADISNode::iterator dbgNodes = this->getContainerNodes().getIterator();
  // UInt counter = 0;
  // for(RefPARADISNode node=dbgNodes.getFirst(); !dbgNodes.end(); node=dbgNodes.getNext()){
  //   ++counter;
  // }
  return this->boundary;
}//CHANGE THIS?
/* -------------------------------------------------------------------------- */

  /* LMDESC PARADIS
     This section is used to configure the ParaDiS plugin
  */

  /* LMEXAMPLE 

   Section MultiScale AtomsUnits\\
   ...\\
   GEOMETRY 1 CUBE BBOX -10 10 -10 10 -10 10
   MODEL PARADIS dislomodel \\
   ...\\
   endSection\\ \\

   Section PARADIS:dislomodel RealUnits \\
   NUMDLBSTEPS 0 			\\
   CONTROLFILE frank_read_src.ctrl 	\\
   DATAFILE frank_read_src.data		\\
   TIMESTEP 1e-10			\\
   DOMAIN_GEOMETRY 1			\\
   endSection                           
  */

  /* LMHERITATE domain_dd */

void DomainPARADIS::declareParams(){

  DomainDD<ContainerPARADISNode,DummySource,DummyObstacle,3>::declareParams();

  /* LMKEYWORD TIMESTEP
     Set the maximum time step used for ParaDiS
  */
  this->parseKeyword("TIMESTEP",timestep);
  /* LMKEYWORD STARTCYCLE
     Cycle when paradis starts
  */
  this->parseKeyword("STARTCYCLE",startCycle,0u);
  /* LMKEYWORD NUMDLBSTEPS
     Number of dynamic load balancing steps
  */
  this->parseKeyword("NUMDLBSTEPS",numDLBCycles);
  /* LMKEYWORD CONTROLFILE
     Path to the ParaDiS control file
  */
  this->parseKeyword("CONTROLFILE",controlfilename);
  /* LMKEYWORD DATAFILE
     Path to the ParaDis data file
  */
  this->parseKeyword("DATAFILE",datafilename);
  /* LMKEYWORD MOBILITYFILE
     Mobility input acquired from MD
  */
  this->parseKeyword("MOBILITYFILE",mobilityfilename);
  /* LMKEYWORD LOAD_TYPE
  */
  this->parseKeyword("LOAD_TYPE",load_type, -1);  
  /* LMKEYWORD APPLIED_STRESS
  */
  this->parseVectorKeyword("APPLIED_STRESS", 6, this->applied_stress,
			   VEC_DEFAULTS(0.0, 0.0, 0.0, 0.0, 0.0, 0.0));
  /* LMKEYWORD BOUNDARY
     Constraint boundary to mimic grain boundary
  */
  this->parseTag("BOUNDARY",this->boundary,false);
}

/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__
