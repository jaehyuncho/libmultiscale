"""Dislocation detection with OVITO's DXA for CADD3D.

dxa_line_points(pos) runs the Dislocation Extraction Algorithm on the atoms of the slab
around a slip plane (current positions, e.g. from the Fslip filter) and returns points
sampled every `spacing` A along all dislocation lines it finds (for a dissociated core:
both Shockley partials), plus the per-point Burgers vector and line direction.

If DXA finds no line, the atoms DXA classifies as non-crystalline ("OTHER") inside the
slab are returned instead, i.e. the same kind of point cloud the centro filter gives.
"""
import warnings
warnings.filterwarnings('ignore', message='.*OVITO.*PyPI')
import numpy as np

def _run_dxa(pos):
    from ovito.data import DataCollection, SimulationCell, Particles
    from ovito.pipeline import Pipeline, StaticSource
    from ovito.modifiers import DislocationAnalysisModifier as DXA
    lo = pos.min(0) - 5.0
    hi = pos.max(0) + 5.0
    dc = DataCollection()
    cell = SimulationCell(pbc=(False, False, False))
    M = np.zeros((3, 4))
    M[:, :3] = np.diag(hi - lo)
    M[:, 3] = lo
    cell[...] = M
    dc.objects.append(cell)
    p = Particles()
    p.create_property('Position', data=pos)
    dc.objects.append(p)
    # a new pipeline every call: with OVITO 3.15 replacing the data of a kept
    # StaticSource did not trigger a recompute, so DXA returned the first frame forever
    pl = Pipeline(source=StaticSource(data=dc))
    pl.modifiers.append(DXA(input_crystal_structure=DXA.Lattice.FCC))
    return pl.compute()


def _resample(points, spacing):
    seg = np.linalg.norm(np.diff(points, axis=0), axis=1)
    s = np.r_[0.0, np.cumsum(seg)]
    if s[-1] < 1e-9:
        return points[:1], np.zeros((1, 3))
    n = max(int(s[-1] / spacing), 1) + 1
    t = np.linspace(0.0, s[-1], n)
    out = np.column_stack([np.interp(t, s, points[:, k]) for k in range(3)])
    d = np.gradient(out, axis=0) if len(out) > 1 else np.zeros_like(out)
    nd = np.linalg.norm(d, axis=1)
    nd[nd < 1e-12] = 1.0
    return out, d / nd[:, None]


def dxa_line_points(pos, spacing=2.0, min_line_length=5.0):
    """Return (points[N,3], burgers[N,3], tangent[N,3], n_lines, used_dxa)."""
    pos = np.asarray(pos, dtype=float).reshape(-1, 3)
    out = _run_dxa(pos)
    P, B, T = [], [], []
    nlines = 0
    for ln in out.dislocations.lines:
        if ln.length < min_line_length:
            continue
        q, t = _resample(np.asarray(ln.points), spacing)
        P.append(q)
        T.append(t)
        B.append(np.tile(np.asarray(ln.true_burgers_vector, dtype=float), (len(q), 1)))
        nlines += 1
    if nlines:
        return np.concatenate(P), np.concatenate(B), np.concatenate(T), nlines, True
    # fallback: non-crystalline atoms (structure type OTHER = 0), away from the slab's
    # own free surfaces (which DXA also marks as OTHER)
    st = np.asarray(out.particles['Structure Type'])
    y = pos[:, 1]
    inner = (y > y.min() + 6.0) & (y < y.max() - 6.0)
    q = pos[(st == 0) & inner]
    z = np.zeros_like(q)
    return q, z, z, 0, False


# ---------------------------------------------------------------------------------------
# Full-dislocation centrelines for CADD3D (DXA_LINES): the DD side uses full dislocations,
# DXA returns Shockley partials wherever the core is dissociated.

def _closest_on_polyline(p, Q):
    """closest point to p on polyline Q[k,3]; returns (point, distance)."""
    if len(Q) == 1:
        return Q[0], np.linalg.norm(p - Q[0])
    a, b = Q[:-1], Q[1:]
    ab = b - a
    l2 = (ab * ab).sum(1)
    l2[l2 < 1e-12] = 1e-12
    t = np.clip(((p - a) * ab).sum(1) / l2, 0.0, 1.0)
    c = a + t[:, None] * ab
    d = np.linalg.norm(c - p, axis=1)
    k = d.argmin()
    return c[k], d[k]


def _pieces(mask):
    """index runs where mask is True."""
    runs, start = [], None
    for i, m in enumerate(mask):
        if m and start is None:
            start = i
        if not m and start is not None:
            runs.append((start, i)); start = None
    if start is not None:
        runs.append((start, len(mask)))
    return runs


def full_centrelines(out, spacing=2.0, pair_dist=30.0, min_line_length=3.0):
    """Turn a DXA result into full-dislocation centrelines.

    Partials whose (lattice) Burgers vectors add up to a full 1/2<110> are paired; for every
    point of one partial the midpoint to the nearest point of its partner(s) closer than
    pair_dist is taken. Both partials of a pair are sampled, so the centreline covers the
    union of their extents. Constricted full segments are used as they are.

    Returns a list of pieces (points[k,3], b_spatial[3], plane_normal[3]); plane_normal is
    the {111} plane of the two partials (bA x bB), or t x b for a full segment (zero for a
    screw segment), and a list of unpaired partial lengths (diagnostics).
    """
    lines = []
    for ln in out.dislocations.lines:
        if ln.length < min_line_length:
            continue
        tb = np.asarray(ln.true_burgers_vector, float)
        sb = np.asarray(ln.spatial_burgers_vector, float)
        q, _ = _resample(np.asarray(ln.points, float), spacing)
        lines.append((q, tb, sb, np.linalg.norm(tb)))
    FULL, PART = np.sqrt(0.5), np.sqrt(1.0 / 6.0)
    pieces, unpaired = [], []
    for i, (q, tb, sb, nb) in enumerate(lines):
        if abs(nb - FULL) < 0.05:
            if len(q) < 2:
                continue
            t = q[-1] - q[0]
            n = np.cross(t, sb)
            nn = np.linalg.norm(n)
            # near-screw (< 30 deg from b): t x b does not define the plane -> zero = unknown
            n = n / nn if nn > 0.5 * np.linalg.norm(t) * np.linalg.norm(sb) else np.zeros(3)
            pieces.append((q, sb, n))
            continue
        if abs(nb - PART) > 0.05:
            continue                      # stair-rod, Hirth, ... : not handled
        partners = []
        for j, (q2, tb2, sb2, nb2) in enumerate(lines):
            if j == i or abs(nb2 - PART) > 0.05:
                continue
            for s in (1.0, -1.0):
                if abs(np.linalg.norm(tb + s * tb2) - FULL) < 0.05:
                    partners.append((q2, s * sb2))
        if not partners:
            unpaired.append(len(q) * spacing)
            continue
        mid = np.zeros_like(q); ok = np.zeros(len(q), bool); bfull = np.zeros((len(q), 3)); nrm = np.zeros((len(q), 3))
        for k, p in enumerate(q):
            best = None
            for q2, sb2 in partners:
                c, d = _closest_on_polyline(p, q2)
                if d < pair_dist and (best is None or d < best[1]):
                    best = (c, d, sb2, q2)
            if best is not None:
                # the midpoint to the nearest partner point depends on which partial it is
                # sampled from when the two bow differently; a few fixed-point steps move it
                # to the point midway between both partials (the same curve from either side)
                m = 0.5 * (p + best[0])
                for _ in range(3):
                    cA, _d = _closest_on_polyline(m, q)
                    cB, _d = _closest_on_polyline(m, best[3])
                    m = 0.5 * (cA + cB)
                mid[k] = m; ok[k] = True
                bfull[k] = sb + best[2]
                n = np.cross(sb, best[2]); nrm[k] = n / np.linalg.norm(n)
        if not ok.any():
            unpaired.append(len(q) * spacing)
        for a, b in _pieces(ok):
            sg = np.sign(nrm[a:b] @ nrm[a]); sg[sg == 0] = 1.0   # normals of one piece: same sign
            n = (nrm[a:b] * sg[:, None]).mean(0)
            pieces.append((mid[a:b], bfull[a:b].mean(0), n / np.linalg.norm(n)))
    return pieces, unpaired


def dxa_centreline_rows(pos, box=None, spacing=2.0, pair_dist=30.0):
    """DXA -> rows [x y z bx by bz nx ny nz piece_id] for DETECT_COMPUTE (10 columns).

    box = (xlo, xhi, zlo, zhi): keep only points inside; a piece is split where it leaves.
    Returns (rows, info dict)."""
    pos = np.asarray(pos, dtype=float).reshape(-1, 3)
    out = _run_dxa(pos)
    pieces, unpaired = full_centrelines(out, spacing, pair_dist)
    rows, pid = [], 0
    for q, b, n in pieces:
        keep = np.ones(len(q), bool)
        if box is not None:
            keep = (box[0] < q[:, 0]) & (q[:, 0] < box[1]) & (box[2] < q[:, 2]) & (q[:, 2] < box[3])
        for a, e in _pieces(keep):
            for p in q[a:e]:
                rows.append(np.r_[p, b, n, pid])
            pid += 1
    rows = np.array(rows) if rows else np.zeros((0, 10))
    info = dict(lines=len(out.dislocations.lines), pieces=pid, points=len(rows),
                unpaired_partial_length=float(sum(unpaired)))
    return rows, info
