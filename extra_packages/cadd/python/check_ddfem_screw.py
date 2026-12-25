#!/usr/bin/env python3
"""Check a DD-FEM superposition screw case (make_ddfem_screw_case.py) against
the analytic image solution and plot it.

  python3 check_ddfem_screw.py RUN [--png out.png] [--tol 0.05]

Reads RUN/case_info.txt, the last RUN/out/ddfem_probe_*.txt and
RUN/out/ddfem_surface.txt. Stress columns are xx yy zz yz xz xy (Pa).

Analytic (screw along x through (0, z0), Burgers b along x, infinite body):
  sigma_xy = -s mu b/(2 pi) (z - z0)/r^2,  sigma_xz = s mu b/(2 pi) y/r^2,
  r^2 = y^2 + (z - z0)^2; the sign s (ParaDiS line-sense convention) is taken
  from the DD stress at the probes. Half-space z < 0: the correction field is
  the image screw (-b) at z0 = +d, so at the dislocation |sigma^_xy| = mu b/(4 pi d).
"""
import argparse
import glob
import math
import os
import sys

import numpy as np

YZ, XZ, XY = 3, 4, 5


def screw(y, z, z0, b, mu, s):
    r2 = y ** 2 + (z - z0) ** 2
    return -s * mu * b / (2 * math.pi) * (z - z0) / r2, s * mu * b / (2 * math.pi) * y / r2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--png", default=None)
    ap.add_argument("--tol", type=float, default=0.05, help="max relative error at the dislocation")
    a = ap.parse_args()

    info = {}
    for line in open(os.path.join(a.run, "case_info.txt")):
        k, v = line.split()
        info[k] = float(v)
    d, b, mu = info["depth"], info["b"], info["mu"]

    files = sorted(glob.glob(os.path.join(a.run, "out", "ddfem_probe_*.txt")))
    if not files:
        print("FAIL no probe output"); sys.exit(1)
    P = np.loadtxt(files[-1])
    x, y, z = P[:, 0], P[:, 1], P[:, 2]
    sdd, sfe = P[:, 3:9], P[:, 9:15]
    n = len(P) // 3
    vert, hor, surf = slice(0, n), slice(n, 2 * n), slice(2 * n, 3 * n)

    # sign of the DD field from the horizontal line at the dislocation depth (away from the core)
    far = np.abs(y[hor]) > 3
    axy, axz = screw(y[hor][far], z[hor][far], -d, b, mu, 1.0)
    s = np.sign(np.sum(sdd[hor][far, XZ] * axz) + np.sum(sdd[hor][far, XY] * axy))
    ddxy, ddxz = screw(y[hor][far], z[hor][far], -d, b, mu, s)
    err_dd = np.max(np.abs(np.r_[sdd[hor][far, XY] - ddxy, sdd[hor][far, XZ] - ddxz])) / (mu * b / (2 * math.pi * d))

    def image(yy, zz):
        return screw(yy, zz, +d, -b, mu, s)

    ixy_v, ixz_v = image(y[vert], z[vert])
    ixy_h, ixz_h = image(y[hor], z[hor])
    ixy_s, ixz_s = image(y[surf], z[surf])

    i0 = n + n // 2   # y = 0 on the horizontal line = the dislocation
    fem0, ana0 = sfe[i0, XY], ixy_h[n // 2]
    rel0 = abs(fem0 - ana0) / abs(ana0)
    expected = mu * b / (4 * math.pi * d)
    ok_h = np.isfinite(sfe[hor, XY])
    rel_h = np.max(np.abs(sfe[hor, XY][ok_h] - ixy_h[ok_h])) / expected
    ok_v = np.isfinite(sfe[vert, XY]) & (z[vert] < -0.25 * d)
    rel_v = np.max(np.abs(sfe[vert, XY][ok_v] - ixy_v[ok_v])) / expected

    S = np.loadtxt(os.path.join(a.run, "out", "ddfem_surface.txt"), ndmin=2)
    rms_ratio = S[-1, 4]

    print("case %s: d = %g, b = %g, mu = %g Pa, mesh h0 = %g" % (a.run, d, b, mu, info.get("h0", 0)))
    print("DD field vs analytic screw (|y| > 3, z = -d): max error %.2e of mu b/(2 pi d)  (line-sense sign %+d)" % (err_dd, s))
    print("correction sigma_xy at the dislocation: FEM %.5g Pa, analytic image %.5g Pa, |mu b/(4 pi d)| = %.5g Pa"
          % (fem0, ana0, expected))
    print("  relative error %.3f %%" % (100 * rel0))
    print("  max error along z = -d line (|y| <= 6d): %.2f %% of mu b/(4 pi d)" % (100 * rel_h))
    print("  max error along x = y = 0 line (z < -d/4): %.2f %% of mu b/(4 pi d)" % (100 * rel_v))
    print("surface traction left after correction: rms |t_DD + t_FEM| / rms |t_DD| = %.3e" % rms_ratio)
    print("image force per length mu b^2/(4 pi d) = %.5g (Pa x b);  FEM: %.5g" % (expected * b, abs(fem0) * b))
    ok = rel0 < a.tol
    print("RESULT: %s (tolerance %.1f %% at the dislocation)" % ("PASS" if ok else "FAIL", 100 * a.tol))

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        G = 1e6
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
        A = ax[0]
        A.plot(z[vert], sfe[vert, XY] / G, "o", ms=3, label="FEM correction σ̂_xy")
        A.plot(z[vert], ixy_v / G, "-", c="k", label="analytic image")
        A.axvline(-d, c="tab:blue", ls=":", label="dislocation z = -d")
        A.set_xlabel("z (Å), x = y = 0   (surface at z = 0)"); A.set_ylabel("MPa")
        A.set_title("Above and below the dislocation"); A.legend(fontsize=8)
        A = ax[1]
        A.plot(y[hor], sfe[hor, XY] / G, "o", ms=3, label="FEM σ̂_xy")
        A.plot(y[hor], ixy_h / G, "-", c="k", label="analytic σ_xy")
        A.plot(y[hor], sfe[hor, XZ] / G, "s", ms=3, label="FEM σ̂_xz")
        A.plot(y[hor], ixz_h / G, "--", c="0.4", label="analytic σ_xz")
        A.axvline(0, c="tab:blue", ls=":")
        A.set_xlabel("y (Å), at depth z = -d"); A.set_ylabel("MPa")
        A.set_title("Along the dislocation depth\nFEM %.4g vs analytic %.4g MPa at y=0 (%.2f %%)"
                    % (fem0 / G, ana0 / G, 100 * rel0), fontsize=10); A.legend(fontsize=8)
        A = ax[2]
        A.plot(y[surf], sdd[surf, XZ] / G, "-", c="tab:red", label="DD σ̃_xz (infinite body)")
        A.plot(y[surf], sfe[surf, XZ] / G, "o", ms=3, c="tab:green", label="FEM σ̂_xz")
        A.plot(y[surf], (sdd[surf, XZ] + sfe[surf, XZ]) / G, "-", c="k", label="sum (should be 0)")
        A.set_xlabel("y (Å), just below the surface (z = -0.5)"); A.set_ylabel("MPa")
        A.set_title("Free surface: shear traction cancels\nrms leftover %.1e of DD traction" % rms_ratio, fontsize=10)
        A.legend(fontsize=8)
        fig.suptitle("DD–FEM superposition, screw dislocation at depth d = %g Å below a free surface" % d)
        plt.tight_layout(); plt.savefig(a.png, dpi=110)
        print("wrote", a.png)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
