/**
 * @file   dd_fem_superposition.hh
 *
 * @brief  DD-FEM coupling by superposition (Van der Giessen & Needleman 1995):
 *         the DD stress of the infinite body is corrected by an FEM field that
 *         cancels the DD traction on the free surfaces of a finite body.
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

#ifndef __LIBMULTISCALE_DD_FEM_SUPERPOSITION_HH__
#define __LIBMULTISCALE_DD_FEM_SUPERPOSITION_HH__
/* -------------------------------------------------------------------------- */
#include <vector>
#include <string>
#include "lib_continuum.hh"
#include "lib_dd.hh"
#include "coupling_dd_continuum.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

/**
 * Superposition coupler between a DD domain (ParaDiS) and a static Akantu
 * domain. Each time step:
 *  - COUPLING_STEP1 (after the DD step): DD stress sigma~ at the quadrature
 *    points of the free-surface facets -> traction t^ = -sigma~ . n applied to
 *    the FEM model (replacing the previous coupler contribution);
 *  - Akantu static solve (performStep2 of the FEM domain);
 *  - COUPLING_STEP2: correction stress sigma^ evaluated at probe points, at
 *    the DD nodes and at the surface points (traction-free check), written to
 *    text files.
 *  - FEEDBACK 1: sigma^ at the DD nodes is sent back to the DD code, where each
 *    segment feels the PK force of the mean of its two nodal values from the
 *    next DD step on (ParaDiS home->segExtStress hook).
 * Restrictions: one FEM processor, DD on any number of processors, linear
 * isotropic elastic material, convex body (normals oriented away from the mesh
 * centre), DD with free (non-periodic) boundaries.
 */
template <typename DomainDD, typename DomainC, UInt Dim>
class DDFEMSuperposition : public CouplingDDContinuum<DomainDD,DomainC,Dim> {

public:
  DDFEMSuperposition(const std::string & name,
                     DomainInterface & domA, DomainInterface & domC);
  virtual ~DDFEMSuperposition();

  void coupling(CouplingStage stage);
  void declareParams();
  void init();
  virtual void clearAll(){}

protected:
  //! FEM side: quadrature points and outward normals of the free surface
  void buildSurfacePoints();
  //! FEM side: bins of volume elements for point location
  void buildLocator();
  //! FEM side: element containing x (returns false if outside the mesh)
  bool locate(const Real * x, UInt & type, UInt & elem);
  //! FEM side: correction stress at x (Pa, order xx yy zz yz xz xy)
  bool correctionStress(const Real * x, Real * sig);
  //! FEM side: stress (Pa) from the displacement gradient of element el at x
  void elementStress(UInt type, UInt el, const Real * x, Real * sig);
  //! FEM side: start a new step of nodal stress recovery (clears the caches)
  void recoverNodalStress();
  //! FEM side: recovered stress at mesh node n (volume-weighted mean of the
  //! centre stresses of the elements around it), computed on demand, cached per step
  const Real * nodalStress(UInt n);
  //! FEM side: centre stress of locator element k, cached per step
  const Real * centreStress(UInt k);
  //! FEM side: apply t^ = -sigma~ . n on the free surface
  void applyTraction();
  //! FEM side: evaluate sigma^ and write the output files
  void evaluateAndDump();
  //! DD side: gather DD node tags, positions and forces on the DD root
  void gatherDDNodes(std::vector<int> & tags, std::vector<Real> & pos,
                     std::vector<Real> & force);
  //! FEM side: free surface as planes (10 values: n, c, lo, hi)
  void buildPlanes();
  //! DD side: write the DD segments of the current step (DD root)
  void dumpDDSegments();
  //! read probe points file (x y z per line)
  void readProbes();

  // --- parameters
  std::string free_surface;     // FREE_SURFACE
  Real stress_unit;             // STRESS_UNIT (Pa per FEM stress unit)
  std::string probe_file;       // PROBE_FILE
  std::string output_prefix;    // OUTPUT_PREFIX
  UInt output_freq;             // OUTPUT_FREQ
  UInt feedback;                // FEEDBACK
  std::string stress_recovery;  // STRESS_RECOVERY: nodal (default) or element
  UInt surface_exit;            // SURFACE_EXIT
  Real virtual_length;          // VIRTUAL_LENGTH
  UInt coupling_freq;           // FREQ
  UInt include_applied;         // APPLIED_STRESS
  //! free-surface planes, 10 values each
  std::vector<Real> planes;

  // --- state
  bool is_in_dd, is_in_fe;
  int dd_root_world, fe_root_world;
  UInt n_surf, n_probe;
  //! points sent to DD once: surface quadrature points then probe points
  std::vector<Real> points;
  //! outward unit normals at the surface points
  std::vector<Real> normals;
  //! (facet type, facet element, quadrature index) of each surface point
  std::vector<UInt> surf_type, surf_elem, surf_q;
  //! DD stress (Pa) at the points, received each step
  std::vector<Real> dd_stress;
  //! traction t^ (FEM unit) per facet type: index (elem*nq + q)*3
  std::vector<std::vector<Real> > traction_by_type;
  std::vector<UInt> nq_by_type;
  //! previous coupler contribution to the FEM force vector
  std::vector<Real> f_prev;
  //! DD node tags, positions and forces received from DD root at the current step
  std::vector<int> dd_tags;
  std::vector<Real> dd_nodes, dd_forces;
  //! DD simulated time of the current step
  Real dd_time;
  //! correction stress (Pa) at the DD nodes
  std::vector<Real> dd_node_stress;
  //! recovered stress (Pa) at the FEM nodes, 6 per node, and its per-step cache flags
  std::vector<Real> nodal_stress;
  std::vector<char> nodal_done;
  //! centre stress (Pa) of locator elements, cache flags, weights (bbox volume)
  std::vector<Real> centre_stress, centre_weight;
  std::vector<char> centre_done;
  //! node -> locator elements (CSR)
  std::vector<UInt> n2e_start, n2e;
  //! elastic constants of the FEM material (FEM unit)
  Real lambda, mu;
  //! locator: uniform bins over the mesh bounding box
  Real bin_lo[3], bin_h[3];
  UInt bin_n[3];
  std::vector<std::vector<UInt> > bins;       // entries: index into loc_*
  std::vector<UInt> loc_type, loc_elem;
  std::vector<Real> loc_bbox;                 // 6 per element
};

__END_LIBMULTISCALE__
#endif /* __LIBMULTISCALE_DD_FEM_SUPERPOSITION_HH__ */
