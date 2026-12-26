# DXA dislocation detection for CADD3D

These scripts let CADD3D find the dislocations in the MD region with OVITO's
Dislocation Extraction Algorithm (DXA) instead of the centro-symmetry filter.
They need the `ovito` Python module (`pip install ovito`) where AMEL runs.
Set `OVITO_THREAD_COUNT=1` when running under MPI.

## Files

- `dxa_detection.py`, called from the PYTHON compute of a case:
  - `dxa_line_points(pos)` returns points sampled along every DXA line. In Al
    or other FCC metals these are mostly the two Shockley partials.
  - `dxa_centreline_rows(pos, box)` returns full-dislocation centrelines.
    Each pair of partials whose Burgers vectors add up to a full ½<110> is
    replaced by the line midway between them. Constricted full segments are
    kept as they are. The result is an (N,10) array of rows
    `x y z bx by bz nx ny nz piece_id`: the Burgers vector is in the box frame
    (Å), n is the glide-plane normal, and consecutive rows with the same
    `piece_id` form one polyline. Pieces are cut at the box (the MD region
    without the pad).
  Partials up to `pair_dist` apart (default 30 Å) are paired, and each
  midpoint is refined to the point midway between both partials.
- `make_dxa_case.py SRC OUT [--lines] [--centro] [--md N] [--amel PATH]`
  copies an expanding-loop case (for example the sf410 case) and switches its
  detection to DXA. With `--lines` the compute returns the 10-column
  centreline rows.
- `make_dxa_fr_case.py SRC OUT [--amel PATH] [--pair-dist A]` does the same
  for the double Frank-Read case (test2), with slabs around both slip planes
  and line mode.

## Line mode in C++

When the detection compute (`DETECT_COMPUTE`) returns 10 values per row,
`applyDetection` in `src/coupling/template_cadd.cc` switches to line mode:

- Each slaved DD node moves to the closest point on a centreline whose
  Burgers vector is parallel to the node's own Burgers vector.
- Nodes with no line within `DETECT_LINE_REACH` Å (default 30) are left in
  place.
- Open piece ends (where a line is cut by the MD region) are extended
  straight by `DETECT_LINE_EXTEND` Å (default 6).
- `DETECT_LINE_RELEASE` (default 1): a slaved node with no line in reach, or
  whose snap would land on another node (two DD lines snapping onto one MD
  line, as at a Frank-Read pinch-off), is released so DD moves it; a free
  node inside the MD region is slaved again once a line is in reach.
- The strip-centroid rule and the boundary margin do not apply.
- Each detection writes one `DXA_LINES:` log line with the number of nodes
  snapped, the nodes with no line in reach, the nodes matched to a line of
  another Burgers vector, and the nodes whose line is not in their glide plane.

The glide-plane normal is only checked and logged so far. Nodes stay in their
own glide plane, so cross-slip is not followed yet.

A compute that returns 3 values per row (point clouds) keeps the old
nearest-point detection.

## Pad safeguards (all detection modes)

- `MAX_PAD_DISPLACEMENT` (default 20 Å): a pad atom whose computed
  dislocation displacement is non-finite or larger keeps its position for that
  step; the count is logged.
- A DD segment whose pad line cannot be built (a node with three or more arms)
  is skipped for that step instead of stopping the run.

# Free surfaces: DD-FEM superposition and MD-FEM-DD

Needs a build with `LIBMULTISCALE_USE_AKANTU=ON` and `AKANTU_PLUGIN=ON` (Akantu
implicit solver with MUMPS). Method: superposition (Van der Giessen and
Needleman). The DD field is that of an infinite body. An elastic FEM model of
the real body carries the correction field, with traction -sigma_DD.n on its
free surfaces.

## Couplers

- `DDFEM` (`dd fe`): DD stress at the surface quadrature points -> FEM
  tractions; the FEM correction stress is fed back to the DD segment forces
  (`FEEDBACK 1`). `SURFACE_EXIT 1` cuts dislocations at the free surface: cut
  ends glide on the surface and are closed by virtual segments along the
  outward normal. `APPLIED_STRESS 1` also cancels the DD applied stress on
  the surface (default 0: the FEM corrects the dislocation fields only, i.e.
  gives the image forces). `FREQ N` couples every N steps (give the Akantu
  domain `SOLVE_FREQ N`). The Akantu static domain needs `TOLERANCE 1e-12`;
  with the default 1e-3 most solves are silently skipped.
- `MDFEMPAD` (`md fe`, optional; `make_mdfemdd_case.py --md-pad`): adds the
  FEM correction displacement to the MD pad atoms after the CADD coupler.
  Without it the FEM is coupled to DD only and dislocations in the MD box do
  not feel the surface (fine while the surface is well outside the box). Declare it after `CADDTEMPLATE` and give it
  `FREQ` equal to the CADD `UPDATE_FREQUENCY`.
- ParaDiS needs `fmEnabled = 1` with free boundaries. It also needs the
  `segExtStress` and `surfaceTopology` hooks, which are in the private
  ParaDiS tree, not in this repository.

## Test cases and checks

- `make_ddfem_screw_case.py OUT --depth D [...]`: screw dislocation parallel
  to the free surface z = 0. `--lx` and `--ly` are half widths.
  - Static image stress: `check_ddfem_screw.py` (vs mu b/(4 pi d)).
  - Glide: `--free --mobility-linear M`, checked with `check_ddfem_glide.py`
    against the exact antiplane solution for the finite block (Fourier
    series).
  - Exit: `--free --xdd X` (ends pinned inside the block), checked with
    `check_ddfem_exit.py` (topology, virtual segments, Burgers conservation).
- `make_mdfemdd_case.py BASE OUT --zs Z`: MD-FEM-DD case from a finished
  CADD3D case, with an FEM block whose face z = Z is free. Compare with the
  base run using `check_mdfemdd.py`.
