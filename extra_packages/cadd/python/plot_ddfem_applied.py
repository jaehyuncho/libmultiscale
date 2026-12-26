#!/usr/bin/env python
"""Compare a DD-FEM run with APPLIED_STRESS 1 against one with APPLIED_STRESS 0.

  plot_ddfem_applied.py RUN_APP1 RUN_APP0 --sapp SIGMA_PA [--comp yz] [--png out.png]
                        [--mdbox xlo xhi ylo yhi zlo zhi]

Panel 1: total sigma_comp = applied + FEM correction along the block centre column (x, y ~ 0),
         first and last FEM dump of RUN_APP1 (element averages, LM PARAVIEW dumper STRESS).
Panel 2: lowest DD point vs step for both runs (out/ddfem_ddsegs_*.txt).
Panel 3: side view (x-z) of the DD lines of both runs at the last common output step.
Prints the FEM correction displacement inside the MD box (if given).
"""
import argparse, glob, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_lm_vtu import read_vtu

EV_A3 = 1.602176634e11  # Pa per eV/A^3
COMP = {"xx": 0, "yy": 1, "zz": 2, "xy": 3, "yz": 4, "xz": 5}   # LM paraview mesh dumper order


def segs(run):
    out = {}
    for f in sorted(glob.glob(os.path.join(run, "out", "ddfem_ddsegs_*.txt"))):
        st = int(re.search(r"(\d+)\.txt$", f).group(1))
        a = np.loadtxt(f, comments="#", ndmin=2)
        out[st] = a
    return out


def zmin(a):
    real = a[a[:, 9] < 1.5] if len(a) else a
    return min(real[:, 2].min(), real[:, 5].min()) if len(real) else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("app1"); ap.add_argument("app0")
    ap.add_argument("--sapp", type=float, required=True, help="applied stress component (Pa, ParaDiS sign)")
    ap.add_argument("--comp", default="yz")
    ap.add_argument("--mdbox", type=float, nargs=6)
    ap.add_argument("--png", default=None)
    a = ap.parse_args()
    k = COMP[a.comp]
    vt = sorted(glob.glob(os.path.join(a.app1, "paraview", "fepara-VTUs", "*.vtu")))
    prof = []
    for f in [vt[1] if len(vt) > 1 else vt[0], vt[-1]]:
        d = read_vtu(f)
        P = d["points"]; C = d["connectivity"].reshape(-1, 8); c = P[C].mean(1)
        s = d["stress"][:, k] * EV_A3
        m = (np.abs(c[:, 0]) < 60) & (np.abs(c[:, 1]) < 60)
        zs = np.unique(np.round(c[m, 2], 3))
        prof.append((os.path.basename(f), zs, np.array([s[m][np.round(c[m, 2], 3) == z].mean() for z in zs])))
        if a.mdbox and f == vt[-1]:
            b = a.mdbox; u = d["displacements"]
            mm = (P[:, 0] >= b[0]) & (P[:, 0] <= b[1]) & (P[:, 1] >= b[2]) & (P[:, 1] <= b[3]) & \
                 (P[:, 2] >= b[4]) & (P[:, 2] <= b[5])
            un = np.linalg.norm(u[mm], axis=1)
            print("FEM correction displacement on the %d FEM nodes inside the MD box: |u| %.2f .. %.2f A, "
                  "spread of u_y %.2f A, u_z %.2f A" % (mm.sum(), un.min(), un.max(),
                  np.ptp(u[mm, 1]), np.ptp(u[mm, 2])))
    S1, S0 = segs(a.app1), segs(a.app0)
    common = sorted(set(S1) & set(S0))
    z1 = np.array([zmin(S1[s]) for s in common]); z0 = np.array([zmin(S0[s]) for s in common])
    for s, p, q in zip(common, z1, z0):
        if s % 1000 == 0:
            print("step %5d  lowest DD z: APPLIED_STRESS 1 %8.1f   APPLIED_STRESS 0 %8.1f" % (s, p, q))
    zc = prof[-1][1]
    for zq in [-105, -50, 0, 100, 300, 600, 1000]:
        i = np.argmin(np.abs(zc - zq))
        print("total sigma_%s at z = %6.0f: %8.1f MPa (applied %.1f)" % (a.comp, zc[i], (a.sapp + prof[-1][2][i]) / 1e6, a.sapp / 1e6))
    if a.png:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, A = plt.subplots(1, 3, figsize=(16, 5))
        for (nm, zs, sv), ls in zip(prof, ["--", "-"]):
            A[0].plot((a.sapp + sv) / 1e6, zs, ls, label="APPLIED_STRESS 1, " + nm.split(".")[0])
        A[0].axvline(a.sapp / 1e6, c="gray", ls=":", label="APPLIED_STRESS 0 (applied only)")
        A[0].axhline(zc.min(), c="tab:red", lw=2); A[0].axvline(0, c="k", lw=0.5)
        if a.mdbox: A[0].axhspan(a.mdbox[4], a.mdbox[5], color="tab:green", alpha=0.15, label="MD box")
        A[0].set_xlabel("total sigma_%s (MPa), block centre column" % a.comp); A[0].set_ylabel("z (A)")
        A[0].set_title("Applied stress inside the FEM block"); A[0].legend(fontsize=7)
        A[1].plot(common, z1, label="APPLIED_STRESS 1 (face free of the load)")
        A[1].plot(common, z0, label="APPLIED_STRESS 0 (face keeps the load)")
        A[1].axhline(zc.min(), c="tab:red", lw=2, label="free surface")
        A[1].set_xlabel("step"); A[1].set_ylabel("lowest DD point z (A)"); A[1].legend(fontsize=8)
        A[1].set_title("Loop bottom vs step")
        last = common[-1]
        for S, c, lab in [(S1, "tab:blue", "APPLIED_STRESS 1"), (S0, "tab:orange", "APPLIED_STRESS 0")]:
            for r in S[last]:
                if r[9] < 1.5:   # real segments only (virtual ones are VIRTUAL_LENGTH long)
                    A[2].plot([r[0], r[3]], [r[2], r[5]], "-", c=c, lw=1.5)
            A[2].plot([], [], c=c, label=lab)
        A[2].axhline(zc.min(), c="tab:red", lw=2)
        A[2].set_ylim(zc.min() - 20, None); A[2].set_xlabel("x (A)"); A[2].set_ylabel("z (A)")
        A[2].set_title("DD lines at step %d (side view)" % last); A[2].legend(fontsize=8)
        fig.tight_layout(); fig.savefig(a.png, dpi=110); print("wrote", a.png)


if __name__ == "__main__":
    main()
