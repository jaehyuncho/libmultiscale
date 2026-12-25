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


def _is_full(tb, tol=0.1):
    """lattice Burgers vector (units of a) is a full 1/2<110>."""
    a = np.sort(np.abs(2.0 * np.asarray(tb)))
    return np.allclose(a, [0.0, 1.0, 1.0], atol=tol)


def circuit_centrelines(out, spacing=2.0, rmax=20.0, min_line_length=3.0, rres=0.0):
    """Full-dislocation centrelines from Burgers circuits.

    At every sample point p (tangent t) of a DXA line, the plane through p normal to t is
    cut by all DXA lines; the crossings closer than rmax are taken in order of distance and
    their Burgers vectors (signed by the line sense relative to t) are summed until the sum
    is a full 1/2<110>: the smallest circuit around p that encloses a full dislocation. The
    centreline point is the mean of those crossings. This treats a constricted full line
    (one crossing), a Shockley pair (two) and a locked core (e.g. Shockley + stair-rod +
    Shockley on two planes) the same way, and never pairs partials of different cores
    unless they are needed to close the circuit.

    Lines are processed longest first; crossings already used by a centreline point are
    not used as start points again, so one core gives one piece.

    rres > 0: residual pieces. Line samples in no full circuit (a sessile or faulted core whose
    Burgers vector is not a full 1/2<110> within rmax, e.g. stair-rod + Shockley bounding a fault
    swept by the other partial) give centrelines too: the mean of the unused crossings within
    rres, with b = their summed spatial Burgers vector (not parallel to a full b in general).
    They come after the full pieces; DETECT_LINE_ANY_B lets a slaved node with no full line in
    reach follow them instead of being released.

    Returns (pieces, unused_length, residual_pieces_count): pieces as in full_centrelines;
    unused_length = length of DXA line samples in no full circuit (diagnostics).
    """
    L = []
    for ln in out.dislocations.lines:
        if ln.length < min_line_length:
            continue
        q, t = _resample(np.asarray(ln.points, float), spacing)
        if len(q) < 2:
            continue
        L.append(dict(q=q, t=t, tb=np.asarray(ln.true_burgers_vector, float),
                      sb=np.asarray(ln.spatial_burgers_vector, float)))
    order = sorted(range(len(L)), key=lambda i: -len(L[i]['q']))
    used = [np.zeros(len(l['q']), bool) for l in L]
    pieces = []

    def crossings(p, t, rlim):
        """crossings of all lines with the plane (p, normal t) closer than rlim, sorted by
        distance, duplicates of a shared vertex dropped: (dist, point, sign, line, seg, frac)"""
        cr = []
        for j, l in enumerate(L):
            Q = l['q']
            s = (Q - p) @ t
            a = np.nonzero((s[:-1] * s[1:] <= 0.0) & ((s[:-1] != 0.0) | (s[1:] != 0.0)))[0]
            if len(a) == 0:
                continue
            f = s[a] / (s[a] - s[a + 1])
            X = Q[a] + f[:, None] * (Q[a + 1] - Q[a])
            d = np.linalg.norm(X - p, axis=1)
            for m in np.nonzero(d < rlim)[0]:
                seg = Q[a[m] + 1] - Q[a[m]]
                cr.append((d[m], X[m], 1.0 if seg @ t >= 0.0 else -1.0, j, a[m], f[m]))
        cr.sort(key=lambda c: c[0])
        ded = []
        for c in cr:
            if not any(c[3] == e[3] and np.linalg.norm(c[1] - e[1]) < 0.5 for e in ded):
                ded.append(c)
        return ded

    def sample_of(c):
        return c[4] + (1 if c[5] > 0.5 else 0)
    for i in order:
        q, tt = L[i]['q'], L[i]['t']
        acc = np.zeros(len(q), bool)
        cen = np.zeros_like(q); bsum = np.zeros_like(q); nrm = np.zeros_like(q)
        for k in range(len(q)):
            if used[i][k]:
                continue
            p, t = q[k], tt[k]
            ded = crossings(p, t, rmax)     # the line itself crosses at p (distance 0)
            tb = np.zeros(3); sb = np.zeros(3); n_take = 0
            for n_take, c in enumerate(ded, 1):
                tb += c[2] * L[c[3]]['tb']; sb += c[2] * L[c[3]]['sb']
                if _is_full(tb):
                    break
            else:
                continue
            take = ded[:n_take]
            acc[k] = True
            # Burgers-weighted centre: w_i = (b_i . B)/|B|^2 (sum 1), i.e. the first moment
            # of the Burgers vector content; plain mean if a line opposes the total strongly
            tbs = np.array([c[2] * L[c[3]]['tb'] for c in take])
            w = tbs @ tb / (tb @ tb)
            X = np.array([c[1] for c in take])
            cen[k] = (w[:, None] * X).sum(0) if w.min() > -0.2 else X.mean(0)
            bsum[k] = sb
            n = np.cross(t, sb)
            if np.linalg.norm(n) > 0.5 * np.linalg.norm(sb):
                nrm[k] = n / np.linalg.norm(n)
            else:
                # near-screw: the common glide plane of the Shockley partials, if any
                ns = []
                for c in take:
                    l = L[c[3]]
                    if abs(np.linalg.norm(l['tb']) - np.sqrt(1.0 / 6.0)) < 0.05:
                        m = np.cross(t, l['sb'])
                        if np.linalg.norm(m) > 0.3 * np.linalg.norm(l['sb']):
                            ns.append(m / np.linalg.norm(m))
                if ns and all(abs(v @ ns[0]) > 0.95 for v in ns):
                    nrm[k] = ns[0]
            for c in take:            # these samples belong to this core now
                used[c[3]][sample_of(c)] = True
            used[i][k] = True
        _runs_to_pieces(acc, cen, bsum, nrm, spacing, pieces)
    unused = float(sum((~u).sum() for u in used) * spacing)
    nfull = len(pieces)
    if rres > 0.0:
        for i in order:
            q, tt = L[i]['q'], L[i]['t']
            acc = np.zeros(len(q), bool)
            cen = np.zeros_like(q); bsum = np.zeros_like(q); nrm = np.zeros_like(q)
            for k in range(len(q)):
                if used[i][k]:
                    continue
                p, t = q[k], tt[k]
                take = [c for c in crossings(p, t, rres) if not used[c[3]][sample_of(c)]]
                if not take:
                    continue
                tb = sum(c[2] * L[c[3]]['tb'] for c in take)
                sb = sum(c[2] * L[c[3]]['sb'] for c in take)
                for c in take:
                    used[c[3]][sample_of(c)] = True
                used[i][k] = True
                if np.linalg.norm(tb) < 0.2:          # a dipole or closed circuit: no content
                    continue
                acc[k] = True
                cen[k] = np.mean([c[1] for c in take], axis=0)
                bsum[k] = sb
                n = np.cross(t, sb)
                if np.linalg.norm(n) > 0.5 * np.linalg.norm(sb):
                    nrm[k] = n / np.linalg.norm(n)
            _runs_to_pieces(acc, cen, bsum, nrm, spacing, pieces)
    return pieces, unused, len(pieces) - nfull


def _runs_to_pieces(acc, cen, bsum, nrm, spacing, pieces):
    """pieces from runs of accepted samples, cut where the centreline jumps."""
    for a, b in _pieces(acc):
        st = a
        for m in range(a + 1, b + 1):
            if m == b or np.linalg.norm(cen[m] - cen[m - 1]) > 3.0 * spacing:
                if m - st >= 2:
                    nn = nrm[st:m]
                    ok = np.linalg.norm(nn, axis=1) > 0.5
                    if ok.any():
                        ref = nn[ok][0]
                        sg = np.sign(nn[ok] @ ref); sg[sg == 0] = 1.0
                        nv = (nn[ok] * sg[:, None]).mean(0); nv /= np.linalg.norm(nv)
                    else:
                        nv = np.zeros(3)
                    # one Burgers sense per piece (sb depends on the sign convention of t)
                    bb = bsum[st:m]
                    sg = np.sign(bb @ bb[0]); sg[sg == 0] = 1.0
                    pieces.append((cen[st:m], (bb * sg[:, None]).mean(0), nv))
                st = m


def dxa_centreline_rows(pos, box=None, spacing=2.0, pair_dist=30.0, method='pair', rmax=20.0,
                        rres=0.0):
    """DXA -> rows [x y z bx by bz nx ny nz piece_id] for DETECT_COMPUTE (10 columns).

    box = (xlo, xhi, zlo, zhi): keep only points inside; a piece is split where it leaves.
    method 'pair': Shockley pairs (full_centrelines); 'circuit': Burgers circuits
    (circuit_centrelines, also locked cores). Returns (rows, info dict)."""
    pos = np.asarray(pos, dtype=float).reshape(-1, 3)
    out = _run_dxa(pos)
    if method == 'circuit':
        pieces, unused, nres = circuit_centrelines(out, spacing, rmax, rres=rres)
        unpaired = [unused]
    else:
        nres = 0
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
                unpaired_partial_length=float(sum(unpaired)), residual_pieces=nres)
    return rows, info
