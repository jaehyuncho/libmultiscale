/**
 * @file   md_fem_pad.cc
 *
 * @brief  MD-FEM-DD with free surfaces: adds the FEM correction displacement
 *         of the DD-FEM superposition (DDFEM coupler) to the MD pad atoms
 *
 * @section LICENSE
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

#include "lm_common.hh"
#include "md_fem_pad.hh"
#include "lib_bridging.hh"
#include "communicator.hh"
#include "geometry_manager.hh"
/* -------------------------------------------------------------------------- */
#include <solid_mechanics_model.hh>
/* -------------------------------------------------------------------------- */
#include <cmath>
#include <limits>
#include <algorithm>
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

namespace {
  const int TAG_PAD_N = 7401, TAG_PAD_X = 7402, TAG_PAD_U = 7403;
}

/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC, UInt Dim>
MDFEMPadCorrection<DomainA,DomainC,Dim>::MDFEMPadCorrection(const std::string & name,
                                                          DomainInterface & domA,
                                                          DomainInterface & domC)
  : CouplingAtomicContinuum<DomainA,DomainC,Dim>(name, domA, domC),
    freq(1), md_root_world(0), fe_root_world(0), last_applied(0), n_outside(0),
    init_interior(1), interior_done(false), max_disp(10.) {}

template <typename DomainA, typename DomainC, UInt Dim>
MDFEMPadCorrection<DomainA,DomainC,Dim>::~MDFEMPadCorrection(){}

/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC, UInt Dim>
void MDFEMPadCorrection<DomainA,DomainC,Dim>::buildLocator(){
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  const akantu::Array<Real> & nodes = mesh.getNodes();
  const UInt dim = 3;
  Real lo[3], hi[3];
  for (UInt i = 0; i < dim; ++i){
    lo[i] = mesh.getLowerBounds()(i); hi[i] = mesh.getUpperBounds()(i);
  }
  akantu::Mesh::type_iterator it  = mesh.firstType(dim, akantu::_not_ghost);
  akantu::Mesh::type_iterator end = mesh.lastType (dim, akantu::_not_ghost);
  for (; it != end; ++it){
    akantu::ElementType type = *it;
    const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
    for (UInt e = 0; e < conn.getSize(); ++e){
      Real b[6] = { std::numeric_limits<Real>::max(), -std::numeric_limits<Real>::max(),
                    std::numeric_limits<Real>::max(), -std::numeric_limits<Real>::max(),
                    std::numeric_limits<Real>::max(), -std::numeric_limits<Real>::max()};
      for (UInt a = 0; a < conn.getNbComponent(); ++a)
        for (UInt i = 0; i < dim; ++i){
          Real c = nodes(conn(e,a), i);
          b[2*i] = std::min(b[2*i], c); b[2*i+1] = std::max(b[2*i+1], c);
        }
      loc_type.push_back((UInt)type); loc_elem.push_back(e);
      for (UInt k = 0; k < 6; ++k) loc_bbox.push_back(b[k]);
    }
  }
  UInt nel = loc_type.size();
  UInt nb = std::max<UInt>(1, (UInt)std::ceil(std::pow((Real)nel, 1./3.)));
  for (UInt i = 0; i < dim; ++i){
    bin_lo[i] = lo[i]; bin_n[i] = nb;
    bin_h[i] = std::max(hi[i]-lo[i], 1e-12)/nb;
  }
  bins.assign(nb*nb*nb, std::vector<UInt>());
  for (UInt k = 0; k < nel; ++k){
    UInt i0[3], i1[3];
    for (UInt i = 0; i < dim; ++i){
      int a = (int)std::floor((loc_bbox[6*k+2*i]  -bin_lo[i])/bin_h[i]);
      int b = (int)std::floor((loc_bbox[6*k+2*i+1]-bin_lo[i])/bin_h[i]);
      i0[i] = std::min<int>(std::max(a,0), bin_n[i]-1);
      i1[i] = std::min<int>(std::max(b,0), bin_n[i]-1);
    }
    for (UInt a = i0[0]; a <= i1[0]; ++a)
      for (UInt b = i0[1]; b <= i1[1]; ++b)
        for (UInt c = i0[2]; c <= i1[2]; ++c)
          bins[(a*bin_n[1]+b)*bin_n[2]+c].push_back(k);
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC, UInt Dim>
bool MDFEMPadCorrection<DomainA,DomainC,Dim>::locate(const Real * x, UInt & type, UInt & elem){
  akantu::FEEngine & fem = this->domC.getAkantuModel().getFEEngine();
  const UInt dim = 3;
  UInt idx[3];
  for (UInt i = 0; i < dim; ++i){
    int a = (int)std::floor((x[i]-bin_lo[i])/bin_h[i]);
    if (a < -1 || a > (int)bin_n[i]) return false;
    idx[i] = std::min<int>(std::max(a,0), bin_n[i]-1);
  }
  const std::vector<UInt> & cand = bins[(idx[0]*bin_n[1]+idx[1])*bin_n[2]+idx[2]];
  Real tol = 1e-8*std::max(bin_h[0], std::max(bin_h[1], bin_h[2]));
  akantu::Vector<Real> X(dim);
  for (UInt i = 0; i < dim; ++i) X(i) = x[i];
  for (UInt c = 0; c < cand.size(); ++c){
    UInt k = cand[c];
    bool in = true;
    for (UInt i = 0; i < dim && in; ++i)
      in = (x[i] >= loc_bbox[6*k+2*i]-tol) && (x[i] <= loc_bbox[6*k+2*i+1]+tol);
    if (!in) continue;
    akantu::ElementType t = (akantu::ElementType)loc_type[k];
    UInt nn = this->domC.getAkantuMesh().getNbNodesPerElement(t);
    akantu::Vector<Real> N(nn);
    fem.computeShapes(X, loc_elem[k], t, N, akantu::_not_ghost);
    Real nmin = std::numeric_limits<Real>::max();
    for (UInt a = 0; a < nn; ++a) nmin = std::min(nmin, N(a));
    if (nmin >= -1e-6){ type = loc_type[k]; elem = loc_elem[k]; return true; }
  }
  return false;
}

/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC, UInt Dim>
bool MDFEMPadCorrection<DomainA,DomainC,Dim>::displacementAt(const Real * x, Real * u){
  UInt t, el;
  if (!locate(x, t, el)){
    for (UInt i = 0; i < 3; ++i) u[i] = std::numeric_limits<Real>::quiet_NaN();
    return false;
  }
  akantu::SolidMechanicsModel & model = this->domC.getAkantuModel();
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  akantu::ElementType type = (akantu::ElementType)t;
  UInt nn = mesh.getNbNodesPerElement(type);
  akantu::Vector<Real> X(3), N(nn);
  for (UInt i = 0; i < 3; ++i) X(i) = x[i];
  model.getFEEngine().computeShapes(X, el, type, N, akantu::_not_ghost);
  const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
  const akantu::Array<Real> & disp = model.getDisplacement();
  for (UInt i = 0; i < 3; ++i) u[i] = 0.;
  for (UInt a = 0; a < nn; ++a)
    for (UInt i = 0; i < 3; ++i) u[i] += N(a)*disp(conn(el, a), i);
  return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC, UInt Dim>
void MDFEMPadCorrection<DomainA,DomainC,Dim>::init(){
  Communicator & comm = Communicator::getCommunicator();
  if (this->is_in_atomic && this->is_in_continuum)
    LM_FATAL("MDFEMPAD: the MD and FEM domains must be on different processors");
  if (comm.getNBprocsOnGroup(this->comm_group_continuum) != 1)
    LM_FATAL("MDFEMPAD: one FEM processor only");
  if (Dim != 3) LM_FATAL("MDFEMPAD: 3D only");
  md_root_world = comm.realRank(0, this->comm_group_atomic);
  fe_root_world = comm.realRank(0, this->comm_group_continuum);
  if (this->is_in_continuum) buildLocator();
  if (this->is_in_atomic && !GeometryManager::getManager().getGeometry(pad_geom))
    LM_FATAL("MDFEMPAD: unknown PAD_GEOMETRY " << pad_geom);
}

/* -------------------------------------------------------------------------- */
template <typename DomainA, typename DomainC, UInt Dim>
void MDFEMPadCorrection<DomainA,DomainC,Dim>::coupling(CouplingStage stage){
  if (stage != COUPLING_STEP3) return;
  if (freq == 0 || current_step % freq != 0) return;
  Communicator & comm = Communicator::getCommunicator();

  if (this->is_in_atomic){
    // reference positions of this rank's pad atoms, in iteration order; on the first
    // application with INIT_INTERIOR 1, of all MD atoms (the interior atoms then start in
    // the corrected field instead of meeting a jump at the pad)
    Geometry * pad = GeometryManager::getManager().getGeometry(pad_geom);
    const bool all_atoms = init_interior && !interior_done;
    std::vector<Real> x0;
    typename DomainA::IteratorAtoms it = this->domA.getContainer().getIterator();
    for (typename DomainA::RefAtom at = it.getFirst(); !it.end(); at = it.getNext()){
      Real p[3] = {at.position0(0), at.position0(1), at.position0(2)};
      if (!all_atoms && !pad->contains(p[0], p[1], p[2])) continue;
      x0.insert(x0.end(), p, p+3);
    }
    MPI_Comm c = comm.getMpiGroup(this->comm_group_atomic);
    int np = comm.getNBprocsOnGroup(this->comm_group_atomic);
    int me = comm.groupRank(lm_my_proc_id, this->comm_group_atomic);
    int n = x0.size();
    std::vector<int> cnt(np, 0), dsp(np, 0);
    MPI_Gather(&n, 1, MPI_INT, &cnt[0], 1, MPI_INT, 0, c);
    int tot = 0;
    if (me == 0) for (int p = 0; p < np; ++p){ dsp[p] = tot; tot += cnt[p]; }
    std::vector<Real> all(me == 0 ? tot : 0), uall;
    MPI_Gatherv(x0.empty() ? NULL : &x0[0], n, MPI_DOUBLE,
                all.empty() ? NULL : &all[0], &cnt[0], &dsp[0], MPI_DOUBLE, 0, c);
    if (me == 0){
      MPI_Send(&tot, 1, MPI_INT, fe_root_world, TAG_PAD_N, MPI_COMM_WORLD);
      if (tot) MPI_Send(&all[0], tot, MPI_DOUBLE, fe_root_world, TAG_PAD_X, MPI_COMM_WORLD);
      uall.resize(tot);
      if (tot) MPI_Recv(&uall[0], tot, MPI_DOUBLE, fe_root_world, TAG_PAD_U, MPI_COMM_WORLD,
                        MPI_STATUS_IGNORE);
    }
    std::vector<Real> u(n);
    MPI_Scatterv(uall.empty() ? NULL : &uall[0], &cnt[0], &dsp[0], MPI_DOUBLE,
                 u.empty() ? NULL : &u[0], n, MPI_DOUBLE, 0, c);
    // add the correction displacement to the pad atoms (same iteration order)
    UInt k = 0;
    typename DomainA::IteratorAtoms it2 = this->domA.getContainer().getIterator();
    for (typename DomainA::RefAtom at = it2.getFirst(); !it2.end(); at = it2.getNext()){
      Real p[3] = {at.position0(0), at.position0(1), at.position0(2)};
      if (!all_atoms && !pad->contains(p[0], p[1], p[2])) continue;
      for (UInt i = 0; i < 3; ++i)
        if (std::isfinite(u[3*k+i])) at.position(i) += u[3*k+i];
      ++k;
    }
    last_applied = n/3;
    interior_done = true;
  }

  if (this->is_in_continuum){
    int tot = 0;
    const bool first_fe = init_interior && !interior_done;
    interior_done = true;
    MPI_Recv(&tot, 1, MPI_INT, md_root_world, TAG_PAD_N, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    if (tot){
      std::vector<Real> x(tot), u(tot);
      MPI_Recv(&x[0], tot, MPI_DOUBLE, md_root_world, TAG_PAD_X, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      UInt nout = 0; Real umax = 0.;
      for (int p = 0; p < tot/3; ++p){
        if (!displacementAt(&x[3*p], &u[3*p])) ++nout;
        else for (UInt i = 0; i < 3; ++i) umax = std::max(umax, std::fabs(u[3*p+i]));
      }
      if (max_disp > 0 && umax > max_disp)
        LM_FATAL("MDFEMPAD step " << current_step << ": FEM correction displacement " << umax
                 << " exceeds MAX_DISPLACEMENT " << max_disp << " (a large rigid-body part, e.g. from"
                 " DDFEM APPLIED_STRESS 1 with a load the free surface cannot carry, would tear the MD"
                 " box from the DD region); check the FEM boundary conditions or raise MAX_DISPLACEMENT");
      MPI_Send(&u[0], tot, MPI_DOUBLE, md_root_world, TAG_PAD_U, MPI_COMM_WORLD);
      DUMP("MDFEMPAD step " << current_step << ": FEM correction displacement on " << tot/3
           << (first_fe ? " MD atoms (all, INIT_INTERIOR)," : " pad atoms,") << " max |u^_i| " << umax << ", " << nout << " outside the FEM mesh",
           DBG_MESSAGE);
    }
  }
}

/* -------------------------------------------------------------------------- */
/* LMDESC MDFEMPAD
   MD-FEM-DD with free surfaces. Adds the FEM correction displacement of the
   DD-FEM superposition (computed by the DDFEM coupler on the same FEM domain)
   to the MD pad atoms, so that the MD box feels the free surfaces through its
   boundary. Declare it after the CADD coupler, with FREQ equal to the CADD
   detection frequency: the CADD coupler resets the pad positions (reference +
   DD displacement) on those steps, and this coupler then adds u^.
*/
/* LMEXAMPLE
   COUPLING_CODE mdfe md fe MDFEMPAD PAD_GEOMETRY pad FREQ 10
*/
template <typename DomainA, typename DomainC, UInt Dim>
void MDFEMPadCorrection<DomainA,DomainC,Dim>::declareParams(){
  /* LMKEYWORD PAD_GEOMETRY
     Geometry containing the pad atoms (tested on their reference positions)
  */
  this->parseKeyword("PAD_GEOMETRY", pad_geom);
  /* LMKEYWORD FREQ
     Apply the correction every FREQ steps (default 1; use the CADD detection frequency)
  */
  this->parseKeyword("FREQ", freq, 1u);
  /* LMKEYWORD INIT_INTERIOR
     1 (default): on the first application the correction displacement is added to
     all MD atoms, not only to the pad, so that the MD box starts in the corrected
     field (with a large correction, e.g. DDFEM APPLIED_STRESS 1, the pad would
     otherwise jump with respect to the interior); 0: pad atoms only
  */
  this->parseKeyword("INIT_INTERIOR", init_interior, 1u);
  /* LMKEYWORD MAX_DISPLACEMENT
     Stop with an error if a component of the correction displacement exceeds this
     value (length unit, default 10; 0 = no check)
  */
  this->parseKeyword("MAX_DISPLACEMENT", max_disp, 10.);
}

/* -------------------------------------------------------------------------- */
DECLARE_ATOMIC_CONTINUUM_TEMPLATE(MDFEMPadCorrection)

__END_LIBMULTISCALE__
