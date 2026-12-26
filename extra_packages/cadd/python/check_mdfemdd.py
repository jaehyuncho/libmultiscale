#!/usr/bin/env python3
"""Compare an MD-FEM-DD run (make_mdfemdd_case.py) with its CADD3D base run without free surface.

  python3 check_mdfemdd.py RUN [--base BASE] [--png out.png]

RUN/out/ddfem_ddsegs_*.txt: DD segments (x1 y1 z1 x2 y2 z2 b kind) every OUTPUT_FREQ steps.
BASE/paraview/total_dd-VTUs/total_dd_pvf*.proc0000.vtu: DD nodes of the base run every dfreq steps
(dfreq read from BASE/lib_file.config, "LET cfreq" / "LET dfreq = cfreq").
Reports the lowest DD z versus step for both, when the DD structure reaches the free surface
z = ZS (case_info.txt), how many virtual segments (surface intersections) exist at the end, and
whether any real DD node is beyond the surface. Draws z_min(step) and x-z side views.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np


def segs(fn):
    D = np.loadtxt(fn, ndmin=2, comments="#")
    return D if D.size else np.zeros((0, 10))


def vtu_points(fn):
    s = open(fn).read()
    m = re.search(r"<Points>.*?<DataArray[^>]*>(.*?)</DataArray>", s, re.S)
    return np.array(m.group(1).split(), float).reshape(-1, 3) if m else np.zeros((0, 3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--base", default=None)
    ap.add_argument("--png", default=None)
    a = ap.parse_args()
    info = dict(l.split(None, 1) for l in open(os.path.join(a.run, "case_info.txt")))
    zs = float(info["zs"])
    base = a.base or info["base"].strip()

    st, zmin, nv, beyond, snaps = [], [], [], 0, []
    for fn in sorted(glob.glob(os.path.join(a.run, "out", "ddfem_ddsegs_*.txt"))):
        D = segs(fn)
        k = int(os.path.basename(fn).split("_")[-1].split(".")[0])
        real, virt = D[D[:, 9] < 1.5], D[D[:, 9] > 1.5]
        z = np.concatenate([real[:, 2], real[:, 5]]) if len(real) else np.array([np.nan])
        st.append(k); zmin.append(np.nanmin(z)); nv.append(len(virt))
        beyond += int((z < zs - 1e-3).sum())
        snaps.append((k, real, virt))
    st, zmin, nv = map(np.array, (st, zmin, nv))

    lib = open(os.path.join(base, "lib_file.config")).read()
    cf = float(re.search(r"^LET cfreq\s*=\s*([0-9.]+)", lib, re.M).group(1))
    bst, bz = [], []
    for fn in sorted(glob.glob(os.path.join(base, "paraview", "total_dd-VTUs", "total_dd_pvf*.proc0000.vtu"))):
        i = int(re.search(r"pvf(\d+)", fn).group(1))
        P = vtu_points(fn)
        if len(P):
            bst.append(i * cf); bz.append(P[:, 2].min())
    bst, bz = np.array(bst), np.array(bz)

    first = st[np.argmax(nv > 0)] if (nv > 0).any() else None
    print("MD-FEM-DD run %s: free surface z = %g, %d snapshots up to step %d" % (a.run, zs, len(st), st[-1]))
    for s in (1000, 2000, 3000, 4000, 5000):
        if s <= st[-1]:
            zb = np.interp(s, bst, bz) if len(bst) else np.nan
            print("  step %5d: DD z_min with surface %8.1f, base run (no surface) %8.1f"
                  % (s, np.interp(s, st, zmin), zb))
    print("first step with surface intersections: %s; virtual segments at the end: %d; real DD node"
          " samples beyond the surface: %d" % (first, nv[-1], beyond))
    ok = beyond == 0
    fin = os.path.join(a.run, "finished.txt")
    status = open(fin).read().split()[0] if os.path.exists(fin) else "not finished"
    if status != "exit=0":
        print("run status: %s -> FAIL" % status)
        ok = False
    print("RESULT: %s" % ("PASS" if ok else "FAIL"))

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
        A = ax[0]
        A.plot(bst, bz, "-", c="gray", label="CADD3D, no free surface")
        A.plot(st, zmin, "-o", ms=2.5, c="tab:blue", label="MD-FEM-DD, free surface")
        A.axhline(zs, c="tab:red", lw=2); A.text(st[0], zs + 3, "free surface", color="tab:red")
        if first is not None:
            A.axvline(first, c="tab:red", ls=":", lw=1)
        A.set_xlabel("step"); A.set_ylabel("lowest DD node z (Å)"); A.legend(fontsize=8)
        A.set_title("Prismatic loop leaving the MD box toward the surface", fontsize=10)
        A = ax[1]
        pick = np.unique(np.linspace(0, len(snaps) - 1, 6).astype(int))
        cm = plt.get_cmap("viridis")
        for j, i in enumerate(pick):
            k, real, virt = snaps[i]
            c = cm(j / max(1, len(pick) - 1))
            for q, r in enumerate(real):
                A.plot([r[0], r[3]], [r[2], r[5]], "-", c=c, lw=1.3, label=("step %d" % k) if q == 0 else None)
            for r in virt:
                A.plot([r[0], r[0]], [zs, zs - 8], ":", c=c)
        A.axhline(zs, c="tab:red", lw=2)
        A.set_xlabel("x (Å)"); A.set_ylabel("z (Å)"); A.legend(fontsize=7, ncol=2)
        A.set_title("DD lines, side view (virtual segments dotted)", fontsize=10)
        plt.tight_layout(); plt.savefig(a.png, dpi=110)
        print("wrote", a.png)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
