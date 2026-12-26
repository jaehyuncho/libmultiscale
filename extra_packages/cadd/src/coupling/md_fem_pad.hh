/**
 * @file   md_fem_pad.hh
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

#ifndef __LIBMULTISCALE_MD_FEM_PAD_HH__
#define __LIBMULTISCALE_MD_FEM_PAD_HH__
/* -------------------------------------------------------------------------- */
#include <vector>
#include "lib_continuum.hh"
#include "lib_md.hh"
#include "coupling_atomic_continuum.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__

/**
 * In CADD3D the MD box is driven through its pad atoms, whose positions the
 * CADD coupler sets to (reference + DD displacement). With free surfaces the
 * DD field is the infinite-body field; the DDFEM coupler solves for the
 * correction field u^ on a FEM model of the whole body. This coupler adds
 * u^ (interpolated at the pad atoms' reference positions) to the pad atoms,
 * so that the MD box sees the free surface through its boundary.
 *
 * Declare it after the CADD coupler, with FREQ equal to the CADD detection
 * frequency (the CADD coupler resets the pad positions on those steps).
 */
template <typename DomainA, typename DomainC, UInt Dim>
class MDFEMPadCorrection : public CouplingAtomicContinuum<DomainA,DomainC,Dim> {

public:
  MDFEMPadCorrection(const std::string & name,
                     DomainInterface & domA, DomainInterface & domC);
  virtual ~MDFEMPadCorrection();

  void coupling(CouplingStage stage);
  void declareParams();
  void init();
  virtual void clearAll(){}

protected:
  //! FEM side: bins of volume elements for point location
  void buildLocator();
  //! FEM side: element containing x
  bool locate(const Real * x, UInt & type, UInt & elem);
  //! FEM side: FEM displacement at x (NaN outside the mesh)
  bool displacementAt(const Real * x, Real * u);

  // --- parameters
  GeomID pad_geom;        // PAD_GEOMETRY
  UInt freq;              // FREQ

  int md_root_world, fe_root_world;
  UInt last_applied, n_outside;
  UInt init_interior;     // INIT_INTERIOR
  bool interior_done;
  Real max_disp;          // MAX_DISPLACEMENT
  //! locator
  Real bin_lo[3], bin_h[3];
  UInt bin_n[3];
  std::vector<std::vector<UInt> > bins;
  std::vector<UInt> loc_type, loc_elem;
  std::vector<Real> loc_bbox;
};

__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_MD_FEM_PAD_HH__ */
