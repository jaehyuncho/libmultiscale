/**
 * @file   dd_fem_superposition.cc
 *
 * @brief  DD-FEM coupling by superposition (Van der Giessen & Needleman 1995).
 *         See dd_fem_superposition.hh.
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
#include "dd_fem_superposition.hh"
#include "lib_bridging.hh"
#include "communicator.hh"
/* -------------------------------------------------------------------------- */
#include <solid_mechanics_model.hh>
#include <material.hh>
#include <boundary_condition_functor.hh>
#include <element_group.hh>
/* -------------------------------------------------------------------------- */
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <limits>
#include <algorithm>
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

namespace {
  const int TAG_NPTS = 7301, TAG_PTS = 7302, TAG_STRESS = 7303,
    TAG_NNODES = 7304, TAG_NODES = 7305, TAG_TAGS = 7306, TAG_FORCES = 7307,
    TAG_FEEDBACK = 7308, TAG_TIME = 7309, TAG_NPLANES = 7310, TAG_PLANES = 7311;

  /// Neumann functor returning a precomputed traction per facet quadrature point
  class DDFEMTractionFunctor : public akantu::BC::Neumann::NeumannFunctor {
  public:
    DDFEMTractionFunctor(const std::vector<std::vector<Real> > & tr,
                         const std::vector<UInt> & nq)
      : traction(tr), nq_by_type(nq) {}
    virtual ~DDFEMTractionFunctor(){}
    inline void operator()(const akantu::IntegrationPoint & quad_point,
                           akantu::Vector<Real> & dual,
                           __attribute__((unused)) const akantu::Vector<Real> & coord,
                           __attribute__((unused)) const akantu::Vector<Real> & normals) const {
      UInt t = (UInt)quad_point.type;
      const std::vector<Real> & v = traction[t];
      UInt idx = (quad_point.element*nq_by_type[t] + quad_point.num_point)*3;
      for (UInt i = 0; i < dual.size(); ++i)
        dual(i) = (idx + i < v.size()) ? v[idx+i] : 0.;
    }
  private:
    const std::vector<std::vector<Real> > & traction;
    const std::vector<UInt> & nq_by_type;
  };

  /// sigma . n with sigma stored as xx yy zz yz xz xy
  inline void sigmaDotN(const Real * s, const Real * n, Real * t){
    t[0] = s[0]*n[0] + s[5]*n[1] + s[4]*n[2];
    t[1] = s[5]*n[0] + s[1]*n[1] + s[3]*n[2];
    t[2] = s[4]*n[0] + s[3]*n[1] + s[2]*n[2];
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
DDFEMSuperposition<DomainDD,DomainC,Dim>::
DDFEMSuperposition(const std::string & name,
                   DomainInterface & domA, DomainInterface & domC)
  : CouplingDDContinuum<DomainDD,DomainC,Dim>(name,domA,domC),
    stress_unit(1.602176634e11), output_prefix("./ddfem"), output_freq(1), feedback(1), stress_recovery("nodal"),
    surface_exit(1), virtual_length(1e5), coupling_freq(1), include_applied(0),
    is_in_dd(false), is_in_fe(false), dd_root_world(0), fe_root_world(0),
    n_surf(0), n_probe(0), dd_time(0.), lambda(0.), mu(0.) {}

template <typename DomainDD, typename DomainC, UInt Dim>
DDFEMSuperposition<DomainDD,DomainC,Dim>::~DDFEMSuperposition(){}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::readProbes(){
  if (probe_file == "") return;
  std::ifstream f(probe_file.c_str());
  if (!f.good()) LM_FATAL("DDFEM: cannot open PROBE_FILE " << probe_file);
  std::string line;
  while (std::getline(f,line)){
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    Real x, y, z;
    if (is >> x >> y >> z){ points.push_back(x); points.push_back(y); points.push_back(z); ++n_probe; }
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::buildSurfacePoints(){
  akantu::SolidMechanicsModel & model = this->domC.getAkantuModel();
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  const UInt dim = 3;

  akantu::ElementGroup * group = NULL;
  try { group = &mesh.getElementGroup(free_surface); }
  catch (...) {
    try { mesh.createGroupsFromMeshData<std::string>("physical_names"); }
    catch (...) {}
    try { group = &mesh.getElementGroup(free_surface); }
    catch (...) { LM_FATAL("DDFEM: no element group '" << free_surface
                           << "' in the mesh (physical name of the free-surface facets)"); }
  }

  mesh.computeBoundingBox();
  Real centre[3];
  for (UInt i = 0; i < dim; ++i)
    centre[i] = .5*(mesh.getLowerBounds()(i) + mesh.getUpperBounds()(i));

  akantu::FEEngine & fem_b = model.getFEEngineBoundary();
  fem_b.computeNormalsOnIntegrationPoints(akantu::_not_ghost);
  const akantu::Array<Real> & nodes = mesh.getNodes();

  UInt n_flipped = 0;
  akantu::ElementGroup::type_iterator it  = group->firstType(dim-1, akantu::_not_ghost);
  akantu::ElementGroup::type_iterator end = group->lastType (dim-1, akantu::_not_ghost);
  for (; it != end; ++it){
    akantu::ElementType type = *it;
    const akantu::Array<UInt> & ids = group->getElements(type, akantu::_not_ghost);
    UInt nq = fem_b.getNbIntegrationPoints(type, akantu::_not_ghost);
    UInt t = (UInt)type;
    if (traction_by_type.size() <= t){ traction_by_type.resize(t+1); nq_by_type.resize(t+1,0); }
    nq_by_type[t] = nq;
    traction_by_type[t].assign(mesh.getNbElement(type, akantu::_not_ghost)*nq*3, 0.);

    akantu::Array<Real> qcoords(ids.getSize()*nq, dim);
    fem_b.interpolateOnIntegrationPoints(nodes, qcoords, dim, type, akantu::_not_ghost, ids);
    const akantu::Array<Real> & nrm = fem_b.getNormalsOnIntegrationPoints(type, akantu::_not_ghost);

    for (UInt e = 0; e < ids.getSize(); ++e){
      UInt el = ids(e);
      for (UInt q = 0; q < nq; ++q){
        Real x[3], n[3], dot = 0., len = 0.;
        for (UInt i = 0; i < dim; ++i){
          x[i] = qcoords(e*nq+q, i);
          n[i] = nrm(el*nq+q, i);
          dot += n[i]*(x[i]-centre[i]);
          len += n[i]*n[i];
        }
        len = std::sqrt(len);
        Real sgn = (dot < 0.) ? -1. : 1.;
        if (dot < 0. && q == 0) ++n_flipped;
        for (UInt i = 0; i < dim; ++i){ points.push_back(x[i]); normals.push_back(sgn*n[i]/len); }
        surf_type.push_back(t); surf_elem.push_back(el); surf_q.push_back(q);
      }
    }
  }
  n_surf = surf_type.size();
  if (n_surf == 0) LM_FATAL("DDFEM: free surface '" << free_surface << "' has no facets");
  DUMP("DDFEM: free surface '" << free_surface << "': " << n_surf
       << " quadrature points (" << n_flipped << " facets had inward normals, flipped)",
       DBG_MESSAGE);
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::buildLocator(){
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
  DUMP("DDFEM: point locator over " << nel << " elements, " << nb << "^3 bins", DBG_MESSAGE);
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
bool DDFEMSuperposition<DomainDD,DomainC,Dim>::locate(const Real * x, UInt & type, UInt & elem){
  akantu::SolidMechanicsModel & model = this->domC.getAkantuModel();
  akantu::FEEngine & fem = model.getFEEngine();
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
template <typename DomainDD, typename DomainC, UInt Dim>
bool DDFEMSuperposition<DomainDD,DomainC,Dim>::correctionStress(const Real * x, Real * sig){
  UInt t, el;
  if (!locate(x, t, el)){
    for (UInt k = 0; k < 6; ++k) sig[k] = std::numeric_limits<Real>::quiet_NaN();
    return false;
  }
  if (stress_recovery == "element"){ elementStress(t, el, x, sig); return true; }
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  akantu::ElementType type = (akantu::ElementType)t;
  const UInt dim = 3;
  UInt nn = mesh.getNbNodesPerElement(type);
  akantu::Vector<Real> X(dim), N(nn);
  for (UInt i = 0; i < dim; ++i) X(i) = x[i];
  this->domC.getAkantuModel().getFEEngine().computeShapes(X, el, type, N, akantu::_not_ghost);
  const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
  for (UInt k = 0; k < 6; ++k) sig[k] = 0.;
  for (UInt a = 0; a < nn; ++a){
    const Real *sn = nodalStress(conn(el, a));
    for (UInt k = 0; k < 6; ++k) sig[k] += N(a)*sn[k];
  }
  return true;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::elementStress(UInt t, UInt el, const Real * x, Real * sig){
  akantu::SolidMechanicsModel & model = this->domC.getAkantuModel();
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  akantu::ElementType type = (akantu::ElementType)t;
  const UInt dim = 3;
  UInt nn = mesh.getNbNodesPerElement(type);
  akantu::Vector<Real> X(dim);
  for (UInt i = 0; i < dim; ++i) X(i) = x[i];
  akantu::Matrix<Real> dN(dim, nn);
  model.getFEEngine().computeShapeDerivatives(X, el, type, dN, akantu::_not_ghost);
  const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
  const akantu::Array<Real> & u = model.getDisplacement();
  Real G[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
  for (UInt a = 0; a < nn; ++a){
    UInt node = conn(el, a);
    for (UInt i = 0; i < dim; ++i)
      for (UInt j = 0; j < dim; ++j)
        G[i][j] += u(node, i)*dN(j, a);
  }
  Real e[3][3];
  for (UInt i = 0; i < dim; ++i)
    for (UInt j = 0; j < dim; ++j) e[i][j] = .5*(G[i][j]+G[j][i]);
  Real tr = e[0][0]+e[1][1]+e[2][2];
  sig[0] = (lambda*tr + 2*mu*e[0][0])*stress_unit;
  sig[1] = (lambda*tr + 2*mu*e[1][1])*stress_unit;
  sig[2] = (lambda*tr + 2*mu*e[2][2])*stress_unit;
  sig[3] = 2*mu*e[1][2]*stress_unit;
  sig[4] = 2*mu*e[0][2]*stress_unit;
  sig[5] = 2*mu*e[0][1]*stress_unit;
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::recoverNodalStress(){
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  UInt nnod = mesh.getNodes().getSize();
  UInt nel = loc_type.size();
  if (n2e_start.size() != nnod+1){
    // adjacency and weights, built once
    std::vector<UInt> cnt(nnod+1, 0);
    for (UInt k = 0; k < nel; ++k){
      akantu::ElementType type = (akantu::ElementType)loc_type[k];
      const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
      for (UInt a = 0; a < mesh.getNbNodesPerElement(type); ++a) ++cnt[conn(loc_elem[k], a)+1];
    }
    for (UInt n = 0; n < nnod; ++n) cnt[n+1] += cnt[n];
    n2e_start = cnt;
    n2e.assign(cnt[nnod], 0);
    std::vector<UInt> fill(cnt.begin(), cnt.end()-1);
    for (UInt k = 0; k < nel; ++k){
      akantu::ElementType type = (akantu::ElementType)loc_type[k];
      const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
      for (UInt a = 0; a < mesh.getNbNodesPerElement(type); ++a) n2e[fill[conn(loc_elem[k], a)]++] = k;
    }
    centre_weight.assign(nel, 1.);
    for (UInt k = 0; k < nel; ++k)
      for (UInt i = 0; i < 3; ++i)
        centre_weight[k] *= std::max(loc_bbox[6*k+2*i+1]-loc_bbox[6*k+2*i], 1e-12);
    nodal_stress.assign(6*nnod, 0.);
    centre_stress.assign(6*nel, 0.);
  }
  nodal_done.assign(nnod, 0);
  centre_done.assign(nel, 0);
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
const Real * DDFEMSuperposition<DomainDD,DomainC,Dim>::centreStress(UInt k){
  if (!centre_done[k]){
    akantu::Mesh & mesh = this->domC.getAkantuMesh();
    const akantu::Array<Real> & nodes = mesh.getNodes();
    akantu::ElementType type = (akantu::ElementType)loc_type[k];
    const akantu::Array<UInt> & conn = mesh.getConnectivity(type, akantu::_not_ghost);
    UInt nn = mesh.getNbNodesPerElement(type);
    Real xc[3] = {0., 0., 0.};
    for (UInt a = 0; a < nn; ++a)
      for (UInt i = 0; i < 3; ++i) xc[i] += nodes(conn(loc_elem[k], a), i)/nn;
    elementStress(loc_type[k], loc_elem[k], xc, &centre_stress[6*k]);
    centre_done[k] = 1;
  }
  return &centre_stress[6*k];
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
const Real * DDFEMSuperposition<DomainDD,DomainC,Dim>::nodalStress(UInt n){
  if (!nodal_done[n]){
    Real *s = &nodal_stress[6*n], w = 0.;
    for (UInt j = 0; j < 6; ++j) s[j] = 0.;
    for (UInt q = n2e_start[n]; q < n2e_start[n+1]; ++q){
      UInt k = n2e[q];
      const Real *c = centreStress(k);
      for (UInt j = 0; j < 6; ++j) s[j] += centre_weight[k]*c[j];
      w += centre_weight[k];
    }
    if (w > 0.) for (UInt j = 0; j < 6; ++j) s[j] /= w;
    nodal_done[n] = 1;
  }
  return &nodal_stress[6*n];
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::gatherDDNodes(std::vector<int> & tags,
                                                            std::vector<Real> & pos,
                                                            std::vector<Real> & force){
  Communicator & comm = Communicator::getCommunicator();
  std::vector<int> mtags;
  std::vector<Real> mpos, mforce;
  this->domA.getNodalData(mtags, mpos, mforce);
  UInt np = comm.getNBprocsOnGroup(this->group_id_A);
  if (np == 1){ tags = mtags; pos = mpos; force = mforce; return; }
  MPI_Comm c = comm.getMpiGroup(this->group_id_A);
  int n = mtags.size()/2;
  std::vector<int> cnt(np), dsp(np, 0);
  MPI_Gather(&n, 1, MPI_INT, &cnt[0], 1, MPI_INT, 0, c);
  int tot = 0;
  for (UInt p = 0; p < np; ++p){ dsp[p] = tot; tot += cnt[p]; }
  std::vector<int> c2(np), d2(np), c3(np), d3(np);
  for (UInt p = 0; p < np; ++p){ c2[p] = 2*cnt[p]; d2[p] = 2*dsp[p]; c3[p] = 3*cnt[p]; d3[p] = 3*dsp[p]; }
  tags.resize(2*tot); pos.resize(3*tot); force.resize(3*tot);
  MPI_Gatherv(mtags.empty() ? NULL : &mtags[0], 2*n, MPI_INT,
              tags.empty() ? NULL : &tags[0], &c2[0], &d2[0], MPI_INT, 0, c);
  MPI_Gatherv(mpos.empty() ? NULL : &mpos[0], 3*n, MPI_DOUBLE,
              pos.empty() ? NULL : &pos[0], &c3[0], &d3[0], MPI_DOUBLE, 0, c);
  MPI_Gatherv(mforce.empty() ? NULL : &mforce[0], 3*n, MPI_DOUBLE,
              force.empty() ? NULL : &force[0], &c3[0], &d3[0], MPI_DOUBLE, 0, c);
}

/* -------------------------------------------------------------------------- */
/* FEM side: the free surface as planes (n, c = n.x, extent), grouping the
   surface quadrature points by normal and offset. Curved surfaces are not
   supported (each facet would become its own plane): fatal beyond 64 planes. */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::buildPlanes(){
  planes.clear();
  Real lo[3] = {1e300,1e300,1e300}, hi[3] = {-1e300,-1e300,-1e300};
  for (UInt p = 0; p < n_surf; ++p)
    for (UInt i = 0; i < 3; ++i){ lo[i] = std::min(lo[i], points[3*p+i]); hi[i] = std::max(hi[i], points[3*p+i]); }
  Real L = 0.;
  for (UInt i = 0; i < 3; ++i) L = std::max(L, hi[i]-lo[i]);
  for (UInt p = 0; p < n_surf; ++p){
    const Real *n = &normals[3*p], *x = &points[3*p];
    Real c = n[0]*x[0]+n[1]*x[1]+n[2]*x[2];
    UInt k = 0;
    for (; k < planes.size()/10; ++k){
      Real *q = &planes[10*k];
      if (q[0]*n[0]+q[1]*n[1]+q[2]*n[2] > 1.-1e-6 && std::fabs(q[3]-c) < 1e-6*L) break;
    }
    if (k == planes.size()/10){
      if (k >= 64) LM_FATAL("DDFEM: free surface has more than 64 planes (curved surfaces are not supported by SURFACE_EXIT)");
      Real q[10] = {n[0], n[1], n[2], c, x[0], x[1], x[2], x[0], x[1], x[2]};
      planes.insert(planes.end(), q, q+10);
    }
    Real *q = &planes[10*k];
    for (UInt i = 0; i < 3; ++i){ q[4+i] = std::min(q[4+i], x[i]); q[7+i] = std::max(q[7+i], x[i]); }
  }
  // quadrature points sit inside the facets: widen the extents to the facet edges
  // (half the largest quadrature-point spacing is not known here: use the mesh bounding box
  // in the tangential directions, which is exact for the faces of a box)
  akantu::Mesh & mesh = this->domC.getAkantuMesh();
  const akantu::Array<Real> & nodes = mesh.getNodes();
  Real mlo[3] = {1e300,1e300,1e300}, mhi[3] = {-1e300,-1e300,-1e300};
  for (UInt n = 0; n < nodes.getSize(); ++n)
    for (UInt i = 0; i < 3; ++i){ mlo[i] = std::min(mlo[i], nodes(n,i)); mhi[i] = std::max(mhi[i], nodes(n,i)); }
  for (UInt k = 0; k < planes.size()/10; ++k){
    Real *q = &planes[10*k];
    for (UInt i = 0; i < 3; ++i){
      if (std::fabs(q[i]) > 0.5) continue;
      if (std::fabs(q[4+i]-mlo[i]) < 0.1*(mhi[i]-mlo[i])) q[4+i] = mlo[i];
      if (std::fabs(q[7+i]-mhi[i]) < 0.1*(mhi[i]-mlo[i])) q[7+i] = mhi[i];
    }
    DUMP("DDFEM: free-surface plane " << k << ": n = (" << q[0] << "," << q[1] << "," << q[2]
         << "), n.x = " << q[3], DBG_MESSAGE);
  }
}

/* -------------------------------------------------------------------------- */
/* DD side: write the DD segments (real and virtual) of this step */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::dumpDDSegments(){
  Communicator & comm = Communicator::getCommunicator();
  std::vector<Real> segs;
  this->domA.getSegmentData(segs);
  UInt np = comm.getNBprocsOnGroup(this->group_id_A);
  std::vector<Real> all;
  if (np == 1) all = segs;
  else {
    MPI_Comm c = comm.getMpiGroup(this->group_id_A);
    int n = segs.size();
    std::vector<int> cnt(np), dsp(np, 0);
    MPI_Gather(&n, 1, MPI_INT, &cnt[0], 1, MPI_INT, 0, c);
    int tot = 0;
    for (UInt p = 0; p < np; ++p){ dsp[p] = tot; tot += cnt[p]; }
    all.resize(tot);
    MPI_Gatherv(segs.empty() ? NULL : &segs[0], n, MPI_DOUBLE,
                all.empty() ? NULL : &all[0], &cnt[0], &dsp[0], MPI_DOUBLE, 0, c);
  }
  if ((int)lm_my_proc_id != dd_root_world) return;
  std::stringstream fn;
  fn << output_prefix << "_ddsegs_" << std::setw(6) << std::setfill('0') << current_step << ".txt";
  std::ofstream f(fn.str().c_str());
  f << "# time " << std::setprecision(12) << this->domA.getDDTime() << "\n";
  f << "# x1 y1 z1 x2 y2 z2 bx by bz kind(0 real, 1 real with surface node, 2 virtual)\n";
  f << std::setprecision(10);
  for (UInt s = 0; s < all.size()/10; ++s){
    for (UInt k = 0; k < 10; ++k) f << (k ? " " : "") << all[10*s+k];
    f << "\n";
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::init(){
  Communicator & comm = Communicator::getCommunicator();
  is_in_dd = comm.amIinGroup(this->group_id_A);
  is_in_fe = comm.amIinGroup(this->group_id_B);
  if (is_in_dd && is_in_fe)
    LM_FATAL("DDFEM: the DD and FEM domains must be on different processors");
  dd_root_world = comm.realRank(0, this->group_id_A);
  fe_root_world = comm.realRank(0, this->group_id_B);
  if (comm.getNBprocsOnGroup(this->group_id_B) != 1)
    LM_FATAL("DDFEM: stage 2a supports one FEM processor only");

  UInt npts = 0;
  if (is_in_fe){
    akantu::SolidMechanicsModel & model = this->domC.getAkantuModel();
    akantu::Material & mat = model.getMaterial(0);
    Real E  = mat.getParam<Real>("E");
    Real nu = mat.getParam<Real>("nu");
    lambda = E*nu/((1.+nu)*(1.-2.*nu));
    mu = E/(2.*(1.+nu));
    DUMP("DDFEM: FEM material E = " << E << ", nu = " << nu << " -> mu = "
         << mu*stress_unit << " Pa (STRESS_UNIT " << stress_unit << " Pa)", DBG_MESSAGE);
    buildSurfacePoints();
    readProbes();
    buildLocator();
    f_prev.assign(model.getForce().getSize()*model.getForce().getNbComponent(), 0.);
    npts = points.size()/3;
    UInt hdr[2] = {npts, n_surf};
    MPI_Send(hdr, 2, MPI_UNSIGNED, dd_root_world, TAG_NPTS, MPI_COMM_WORLD);
    MPI_Send(&points[0], 3*npts, MPI_DOUBLE, dd_root_world, TAG_PTS, MPI_COMM_WORLD);
    if (surface_exit) buildPlanes();
    UInt np = planes.size()/10;
    MPI_Send(&np, 1, MPI_UNSIGNED, dd_root_world, TAG_NPLANES, MPI_COMM_WORLD);
    if (np) MPI_Send(&planes[0], 10*np, MPI_DOUBLE, dd_root_world, TAG_PLANES, MPI_COMM_WORLD);
  }
  if (is_in_dd){
    UInt hdr[2] = {0, 0};
    MPI_Comm c = comm.getMpiGroup(this->group_id_A);
    if ((int)lm_my_proc_id == dd_root_world)
      MPI_Recv(hdr, 2, MPI_UNSIGNED, fe_root_world, TAG_NPTS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Bcast(hdr, 2, MPI_UNSIGNED, 0, c);
    npts = hdr[0]; n_surf = hdr[1]; n_probe = npts - n_surf;
    points.resize(3*npts);
    if ((int)lm_my_proc_id == dd_root_world)
      MPI_Recv(&points[0], 3*npts, MPI_DOUBLE, fe_root_world, TAG_PTS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Bcast(&points[0], 3*npts, MPI_DOUBLE, 0, c);
    UInt np = 0;
    if ((int)lm_my_proc_id == dd_root_world)
      MPI_Recv(&np, 1, MPI_UNSIGNED, fe_root_world, TAG_NPLANES, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Bcast(&np, 1, MPI_UNSIGNED, 0, c);
    planes.resize(10*np);
    if (np){
      if ((int)lm_my_proc_id == dd_root_world)
        MPI_Recv(&planes[0], 10*np, MPI_DOUBLE, fe_root_world, TAG_PLANES, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      MPI_Bcast(&planes[0], 10*np, MPI_DOUBLE, 0, c);
      this->domA.setFreeSurfaces(planes, virtual_length);
    }
    DUMP("DDFEM: DD side got " << npts << " points (" << n_surf << " surface, "
         << n_probe << " probes)", DBG_MESSAGE);
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::applyTraction(){
  akantu::SolidMechanicsModel & model = this->domC.getAkantuModel();
  for (UInt p = 0; p < n_surf; ++p){
    Real t[3];
    sigmaDotN(&dd_stress[6*p], &normals[3*p], t);
    std::vector<Real> & v = traction_by_type[surf_type[p]];
    UInt idx = (surf_elem[p]*nq_by_type[surf_type[p]] + surf_q[p])*3;
    for (UInt i = 0; i < 3; ++i) v[idx+i] = -t[i]/stress_unit;
  }
  akantu::Array<Real> & force = model.getForce();
  Real * f = force.storage();
  UInt n = f_prev.size();
  std::vector<Real> base(n);
  for (UInt k = 0; k < n; ++k){ base[k] = f[k] - f_prev[k]; f[k] = base[k]; }
  DDFEMTractionFunctor functor(traction_by_type, nq_by_type);
  model.applyBC(functor, free_surface);
  for (UInt k = 0; k < n; ++k) f_prev[k] = f[k] - base[k];
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::evaluateAndDump(){
  bool dump = (output_freq > 0) && (current_step % output_freq == 0);
  if (stress_recovery == "nodal") recoverNodalStress();
  else if (stress_recovery != "element")
    LM_FATAL("DDFEM: STRESS_RECOVERY must be nodal or element, not " << stress_recovery);
  // traction-free check on the surface: (sigma~ + sigma^) . n
  Real max_t = 0., max_r = 0., ss_t = 0., ss_r = 0.;
  UInt n_out = 0;
  for (UInt p = 0; p < n_surf; ++p){
    Real sh[6], tt[3], th[3];
    if (!correctionStress(&points[3*p], sh)){ ++n_out; continue; }
    sigmaDotN(&dd_stress[6*p], &normals[3*p], tt);
    sigmaDotN(sh, &normals[3*p], th);
    Real nt = 0., nr = 0.;
    for (UInt i = 0; i < 3; ++i){ nt += tt[i]*tt[i]; nr += (tt[i]+th[i])*(tt[i]+th[i]); }
    max_t = std::max(max_t, std::sqrt(nt)); max_r = std::max(max_r, std::sqrt(nr));
    ss_t += nt; ss_r += nr;
  }
  Real rms_ratio = (ss_t > 0.) ? std::sqrt(ss_r/ss_t) : 0.;
  DUMP("DDFEM step " << current_step << ": surface |t_DD| max " << max_t
       << " Pa, |t_DD + t_FEM| max " << max_r << " Pa, rms ratio " << rms_ratio
       << " (" << n_out << " points not located)", DBG_MESSAGE);
  // correction stress at the DD nodes (also the feedback to the DD code)
  UInt nn = dd_nodes.size()/3;
  dd_node_stress.assign(6*nn, 0.);
  for (UInt p = 0; p < nn; ++p) correctionStress(&dd_nodes[3*p], &dd_node_stress[6*p]);
  if (!dump) return;

  {
    std::ofstream f((output_prefix + "_surface.txt").c_str(), std::ios::app);
    if (current_step == 0 || f.tellp() == 0)
      f << "# step n_surf max|t_DD|(Pa) max|t_DD+t_FEM|(Pa) rms_ratio n_not_located\n";
    f << current_step << " " << n_surf << " " << std::setprecision(10) << max_t << " "
      << max_r << " " << rms_ratio << " " << n_out << "\n";
  }
  if (n_probe > 0){
    std::stringstream fn;
    fn << output_prefix << "_probe_" << std::setw(6) << std::setfill('0') << current_step << ".txt";
    std::ofstream f(fn.str().c_str());
    f << "# x y z  sDD_xx sDD_yy sDD_zz sDD_yz sDD_xz sDD_xy  sFEM_xx sFEM_yy sFEM_zz sFEM_yz sFEM_xz sFEM_xy  (Pa)\n";
    f << std::setprecision(10);
    for (UInt p = n_surf; p < n_surf + n_probe; ++p){
      Real sh[6];
      correctionStress(&points[3*p], sh);
      f << points[3*p] << " " << points[3*p+1] << " " << points[3*p+2];
      for (UInt k = 0; k < 6; ++k) f << " " << dd_stress[6*p+k];
      for (UInt k = 0; k < 6; ++k) f << " " << sh[k];
      f << "\n";
    }
  }
  {
    std::stringstream fn;
    fn << output_prefix << "_ddnodes_" << std::setw(6) << std::setfill('0') << current_step << ".txt";
    std::ofstream f(fn.str().c_str());
    f << "# time " << std::setprecision(12) << dd_time << "\n";
    f << "# dom index x y z  fx fy fz (DD force of this step)  sFEM_xx sFEM_yy sFEM_zz sFEM_yz sFEM_xz sFEM_xy  (Pa; NaN = outside the FEM mesh)\n";
    f << std::setprecision(10);
    for (UInt p = 0; p < nn; ++p){
      f << dd_tags[2*p] << " " << dd_tags[2*p+1] << " "
        << dd_nodes[3*p] << " " << dd_nodes[3*p+1] << " " << dd_nodes[3*p+2];
      for (UInt k = 0; k < 3; ++k) f << " " << dd_forces[3*p+k];
      for (UInt k = 0; k < 6; ++k) f << " " << dd_node_stress[6*p+k];
      f << "\n";
    }
  }
}

/* -------------------------------------------------------------------------- */
template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::coupling(CouplingStage stage){
  Communicator & comm = Communicator::getCommunicator();
  UInt npts = points.size()/3;
  bool dd_root = is_in_dd && ((int)lm_my_proc_id == dd_root_world);
  if (coupling_freq > 1 && current_step % coupling_freq != 0) return;

  if (stage == COUPLING_STEP1){
    // DD stress at all points, DD nodes (tags, positions, forces) -> FEM
    if (is_in_dd){
      std::vector<Real> st;
      this->domA.computeStresses(points, st);
      if (include_applied){
        // the free surfaces must also be free of the DD code's uniform applied stress
        Real sa[6];
        this->domA.getAppliedStress(sa);
        for (UInt p = 0; p < n_surf; ++p)
          for (UInt k = 0; k < 6; ++k) st[6*p+k] += sa[k];
      }
      gatherDDNodes(dd_tags, dd_nodes, dd_forces);
      if (output_freq > 0 && current_step % output_freq == 0) dumpDDSegments();
      if (dd_root){
        MPI_Send(&st[0], 6*npts, MPI_DOUBLE, fe_root_world, TAG_STRESS, MPI_COMM_WORLD);
        UInt nn = dd_tags.size()/2;
        Real t = this->domA.getDDTime();
        MPI_Send(&t, 1, MPI_DOUBLE, fe_root_world, TAG_TIME, MPI_COMM_WORLD);
        MPI_Send(&nn, 1, MPI_UNSIGNED, fe_root_world, TAG_NNODES, MPI_COMM_WORLD);
        if (nn){
          MPI_Send(&dd_tags[0], 2*nn, MPI_INT, fe_root_world, TAG_TAGS, MPI_COMM_WORLD);
          MPI_Send(&dd_nodes[0], 3*nn, MPI_DOUBLE, fe_root_world, TAG_NODES, MPI_COMM_WORLD);
          MPI_Send(&dd_forces[0], 3*nn, MPI_DOUBLE, fe_root_world, TAG_FORCES, MPI_COMM_WORLD);
        }
      }
    }
    if (is_in_fe){
      dd_stress.resize(6*npts);
      MPI_Recv(&dd_stress[0], 6*npts, MPI_DOUBLE, dd_root_world, TAG_STRESS,
               MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      UInt nn = 0;
      MPI_Recv(&dd_time, 1, MPI_DOUBLE, dd_root_world, TAG_TIME, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      MPI_Recv(&nn, 1, MPI_UNSIGNED, dd_root_world, TAG_NNODES, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      dd_tags.resize(2*nn); dd_nodes.resize(3*nn); dd_forces.resize(3*nn);
      if (nn){
        MPI_Recv(&dd_tags[0], 2*nn, MPI_INT, dd_root_world, TAG_TAGS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(&dd_nodes[0], 3*nn, MPI_DOUBLE, dd_root_world, TAG_NODES, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(&dd_forces[0], 3*nn, MPI_DOUBLE, dd_root_world, TAG_FORCES, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      }
      applyTraction();
    }
  }
  else if (stage == COUPLING_STEP2){
    if (is_in_fe){
      evaluateAndDump();
      if (feedback){
        UInt nn = dd_tags.size()/2;
        if (nn) MPI_Send(&dd_node_stress[0], 6*nn, MPI_DOUBLE, dd_root_world, TAG_FEEDBACK, MPI_COMM_WORLD);
      }
    }
    if (is_in_dd && feedback){
      // the root knows the gathered tags; broadcast tags + stresses to the DD group
      UInt nn = dd_root ? dd_tags.size()/2 : 0;
      std::vector<Real> sh(6*nn);
      if (dd_root && nn)
        MPI_Recv(&sh[0], 6*nn, MPI_DOUBLE, fe_root_world, TAG_FEEDBACK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      if (comm.getNBprocsOnGroup(this->group_id_A) > 1){
        MPI_Comm c = comm.getMpiGroup(this->group_id_A);
        MPI_Bcast(&nn, 1, MPI_UNSIGNED, 0, c);
        if (!dd_root){ dd_tags.resize(2*nn); sh.resize(6*nn); }
        if (nn){
          MPI_Bcast(&dd_tags[0], 2*nn, MPI_INT, 0, c);
          MPI_Bcast(&sh[0], 6*nn, MPI_DOUBLE, 0, c);
        }
      }
      this->domA.setNodalExternalStress(dd_tags, sh);
    }
  }
}

/* -------------------------------------------------------------------------- */
/* LMDESC DDFEM
   Superposition coupling between a DD domain (ParaDiS) and a static Akantu
   domain (Van der Giessen & Needleman 1995): the DD traction on the free
   surface is cancelled by an FEM correction field. Stage 2a: the correction
   stress is computed and written out (probe points, DD nodes, surface check),
   not yet fed back to the DD forces.
*/

/* LMEXAMPLE
   COUPLING_CODE sup dd fe DDFEM FREE_SURFACE top PROBE_FILE probes.txt OUTPUT_PREFIX out/ddfem OUTPUT_FREQ 1
*/

template <typename DomainDD, typename DomainC, UInt Dim>
void DDFEMSuperposition<DomainDD,DomainC,Dim>::declareParams(){
  /* LMKEYWORD FREE_SURFACE
     Physical name (mesh element group) of the free-surface facets
  */
  this->parseKeyword("FREE_SURFACE", free_surface);
  /* LMKEYWORD STRESS_UNIT
     Value in Pa of one FEM stress unit (default 1.602176634e11, eV/A^3)
  */
  this->parseKeyword("STRESS_UNIT", stress_unit, 1.602176634e11);
  /* LMKEYWORD PROBE_FILE
     Text file with probe points (x y z per line) where the DD and FEM
     stresses are written
  */
  this->parseKeyword("PROBE_FILE", probe_file, "");
  /* LMKEYWORD OUTPUT_PREFIX
     Prefix of the output files (default ./ddfem)
  */
  this->parseKeyword("OUTPUT_PREFIX", output_prefix, "./ddfem");
  /* LMKEYWORD OUTPUT_FREQ
     Output frequency in steps (default 1)
  */
  this->parseKeyword("OUTPUT_FREQ", output_freq, 1u);
  /* LMKEYWORD FEEDBACK
     1 (default): the correction stress at the DD nodes is added to the DD
     forces from the next DD step on; 0: only computed and written out
  */
  this->parseKeyword("FEEDBACK", feedback, 1u);
  /* LMKEYWORD STRESS_RECOVERY
     How the correction stress is read from the FEM solution.
     nodal (default): element-centre stresses averaged to the nodes (weighted by
     element bounding-box volume) and interpolated with the shape functions,
     continuous across elements.
     element: displacement gradient of the element containing the point
     (discontinuous, first order for linear elements).
  */
  this->parseKeyword("STRESS_RECOVERY", stress_recovery, "nodal");
  /* LMKEYWORD SURFACE_EXIT
     1 (default): dislocations crossing the free surface (taken as the planes
     of its facets) are cut there; the outside part is removed and the cut
     ends glide on the surface, closed by virtual segments along the outward
     normal. 0: the DD code does not know about the surface.
  */
  this->parseKeyword("SURFACE_EXIT", surface_exit, 1u);
  /* LMKEYWORD VIRTUAL_LENGTH
     Length of the virtual segments closing dislocations at the free surface
     (DD length unit, default 1e5)
  */
  this->parseKeyword("VIRTUAL_LENGTH", virtual_length, 1e5);
  /* LMKEYWORD FREQ
     Couple every FREQ steps (default 1): DD stress -> FEM tractions, FEM
     solution -> DD forces; the DD forces keep the last correction stress in
     between. Give the Akantu static domain the same SOLVE_FREQ.
  */
  this->parseKeyword("FREQ", coupling_freq, 1u);
  /* LMKEYWORD APPLIED_STRESS
     0 (default): only the dislocation stress is corrected (the FEM gives the
     image forces; the free surfaces carry the traction of the DD code's uniform
     applied stress). 1: the applied stress (ParaDiS appliedStress) is included
     in the traction cancelled on the free surfaces, so that they are free of
     the applied load too; only meaningful for a load the surfaces can be free
     of, and it makes the correction field (and displacement) large otherwise.
  */
  this->parseKeyword("APPLIED_STRESS", include_applied, 0u);
}

/* -------------------------------------------------------------------------- */
DECLARE_DD_CONTINUUM_TEMPLATE(DDFEMSuperposition)

__END_LIBMULTISCALE__
