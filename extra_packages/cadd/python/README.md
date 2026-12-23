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
