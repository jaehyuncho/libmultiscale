#!/usr/bin/env python3
"""Check a dislocation leaving through the free surface (DD-FEM superposition,
SURFACE_EXIT 1; case from make_ddfem_screw_case.py --free --pin-x X with the
free surface at z = 0).

  python3 check_ddfem_exit.py RUN [--png out.png] [--ztol 1e-3]

Reads RUN/out/ddfem_ddsegs_*.txt (x1 y1 z1 x2 y2 z2 bx by bz kind;
kind 0 real, 1 real with a surface node, 2 virtual) and RUN/out/ddfem_surface.txt.
Checks:
  - no real DD node above the surface (z > ztol),
  - the dislocation reached the surface (surface nodes / virtual segments appear),
  - the real line length dropped (the middle has left),
  - every virtual segment starts on the surface and points along +z,
  - Burgers vector conservation at the surface: sum of b over real segments
    ending at a surface node = - b of its virtual segment.
Prints PASS/FAIL; with --png draws x-z snapshots of the line.
"""
import argparse
import glob
import os
import sys

import numpy as np


def load(fn):
    t = None
    with open(fn) as f:
        first = f.readline()
        if first.startswith("# time"):
            t = float(first.split()[2])
    D = np.loadtxt(fn, ndmin=2, comments="#")
    if D.size == 0:
        D = np.zeros((0, 10))
    return t, D


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--png", default=None)
    ap.add_argument("--ztol", type=float, default=1e-3)
    ap.add_argument("--allow-growth", action="store_true",
                    help="do not require the line length to drop (e.g. a loop whose other side keeps "
                         "expanding away from the surface under the applied stress)")
    a = ap.parse_args()

    # free surface: z = 0 with outward +z (make_ddfem_screw_case.py), or z = zs with outward -z when
    # case_info.txt has "zs" (make_mdfemdd_case.py / blocks above the surface)
    zs, sgn = 0.0, 1.0
    ci = os.path.join(a.run, "case_info.txt")
    if os.path.exists(ci):
        for line in open(ci):
            kv = line.split()
            if len(kv) == 2 and kv[0] == "zs":
                zs, sgn = float(kv[1]), -1.0
    files = sorted(glob.glob(os.path.join(a.run, "out", "ddfem_ddsegs_*.txt")))
    if not files:
        print("FAIL no ddsegs files"); sys.exit(1)
    steps, ts, Ls, zmax, nsurf, nvirt = [], [], [], [], [], []
    bad_virtual, bad_burgers = 0, 0
    snaps = []
    for fn in files:
        t, D = load(fn)
        st = int(os.path.basename(fn).split("_")[-1].split(".")[0])
        real = D[D[:, 9] < 1.5]
        virt = D[D[:, 9] > 1.5]
        L = np.linalg.norm(real[:, 3:6] - real[:, 0:3], axis=1).sum() if len(real) else 0.
        z = sgn * (np.concatenate([real[:, 2], real[:, 5]]) - zs) if len(real) else np.array([-1e9])
        steps.append(st); ts.append(t if t is not None else np.nan); Ls.append(L)
        zmax.append(z.max()); nvirt.append(len(virt))
        nsurf.append(int((real[:, 9] > 0.5).sum()))
        for v in virt:
            d = v[3:6] - v[0:3]
            if abs(v[2] - zs) > 1e-3 or sgn * d[2] <= 0 or np.hypot(d[0], d[1]) > 1e-6 * abs(d[2]):
                bad_virtual += 1
            # segments touching this surface node
            p = v[0:3]
            bsum = np.zeros(3)
            for r in real:
                if np.linalg.norm(r[0:3] - p) < 1e-6:
                    bsum += r[6:9]
                elif np.linalg.norm(r[3:6] - p) < 1e-6:
                    bsum -= r[6:9]
            if np.linalg.norm(bsum + v[6:9]) > 1e-6:
                bad_burgers += 1
        snaps.append((st, t, real, virt))
    steps, Ls, zmax, nsurf, nvirt = map(np.array, (steps, Ls, zmax, nsurf, nvirt))
    o = np.argsort(steps)
    steps, Ls, zmax, nsurf, nvirt = steps[o], Ls[o], zmax[o], nsurf[o], nvirt[o]
    snaps = [snaps[i] for i in o]

    first_exit = steps[np.argmax(nvirt > 0)] if (nvirt > 0).any() else None
    print("case %s: %d snapshots, steps %d..%d" % (a.run, len(steps), steps[0], steps[-1]))
    print("real line length: %.1f -> %.1f (%.1f %% left)" % (Ls[0], Ls[-1], 100 * Ls[-1] / max(Ls[0], 1e-30)))
    print("free surface z = %g (outward %s z); real node furthest out: %.3g beyond the surface (tolerance %g)"
          % (zs, "+" if sgn > 0 else "-", zmax.max(), a.ztol))
    print("first step with surface nodes: %s; final surface segments %d, virtual segments %d"
          % (first_exit, nsurf[-1], nvirt[-1]))
    print("virtual segments not on the surface or not along +z: %d; Burgers mismatches at surface nodes: %d"
          % (bad_virtual, bad_burgers))
    sfile = os.path.join(a.run, "out", "ddfem_surface.txt")
    if os.path.exists(sfile):
        S = np.loadtxt(sfile, ndmin=2)
        print("surface traction left after correction (rms ratio): median %.3g, max %.3g, last %.3g"
              % (np.median(S[:, 4]), S[:, 4].max(), S[-1, 4]))
    ok = (zmax.max() <= a.ztol) and first_exit is not None and (a.allow_growth or Ls[-1] < 0.9 * Ls[0]) \
        and bad_virtual == 0 and bad_burgers == 0
    print("RESULT: %s" % ("PASS" if ok else "FAIL"))

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [2.2, 1]})
        A = ax[0]
        pick = np.unique(np.linspace(0, len(snaps) - 1, 7).astype(int))
        cm = plt.get_cmap("viridis")
        for j, i in enumerate(pick):
            st, t, real, virt = snaps[i]
            c = cm(j / max(1, len(pick) - 1))
            dt = None if (t is None or snaps[0][1] is None) else t - snaps[0][1]
            lab = "step %d" % st + ("" if dt is None or dt > 1e-6 else " (%.1f ps)" % (1e12 * dt))
            for k, r in enumerate(real):
                A.plot([r[0], r[3]], [r[2], r[5]], "-", c=c, lw=1.8, label=lab if k == 0 else None)
            sn = real[real[:, 9] > 0.5]
            for r in virt:
                A.plot([r[0], r[0]], [zs, zs + 6 * sgn], ":", c=c, lw=1.2)
                A.plot(r[0], zs, "o", c=c, ms=5)
        A.axhline(zs, c="tab:red", lw=2)
        A.text(A.get_xlim()[0], zs + 0.6 * sgn, " free surface (virtual segments dotted, going out)", color="tab:red", fontsize=8)
        A.set_xlabel("x (Å)"); A.set_ylabel("z (Å)")
        A.set_title("Dislocation leaving through the free surface (side view)")
        A.legend(fontsize=7, loc="lower center", ncol=4)
        A = ax[1]
        A.plot(steps, Ls / Ls[0], "-o", ms=3, label="real line length / initial")
        A.plot(steps, nvirt / max(1, nvirt.max()), "-s", ms=3, label="virtual segments (scaled)")
        A.set_xlabel("step"); A.legend(fontsize=8)
        A.set_title("Topology", fontsize=10)
        plt.tight_layout(); plt.savefig(a.png, dpi=110)
        print("wrote", a.png)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
