#!/usr/bin/env python3
"""Check the glide of a screw dislocation toward a free surface (DD-FEM
superposition with feedback, make_ddfem_screw_case.py --free --mobility-linear M).

  python3 check_ddfem_glide.py RUN [--png out.png] [--xmid 1000] [--dmin 8] [--tol 0.05]

With a linear mobility v = M f/L and the image force per length
f/L = mu b^2/(4 pi d), the depth follows  d^2(t) = d0^2 - (M mu b^2 / (2 pi)) t.
The depth is the mean -z of the DD nodes with |x| < xmid (middle of the line);
the time is the ParaDiS time written in RUN/out/ddfem_ddnodes_*.txt.
The fit of d^2 vs t uses the samples with d >= dmin.

The FEM body is a finite block (width W = ly, height H, free sides, fixed bottom), not a
half-space, so the default reference (--reference block) is the exact 2D (long block)
antiplane correction for that cross-section, as a Fourier series:
  u^ = sum_n a_n sin(k_n y) sinh(k_n (z + H)),  k_n = (2n+1) pi / W  (free sides, u^ = 0 at z = -H),
  mu du^/dz(z=0) = -sigma~_xz(y, 0) = -mu b y / (2 pi (y^2 + d^2)),
  sigma^_xy(0, -d) = -(mu b / 2 pi) sum_n c_n sinh(k_n (H - d)) / cosh(k_n H),
  c_n = (2/W) int_{-W/2}^{W/2} y sin(k_n y) / (y^2 + d^2) dy.
For W, H -> infinity this tends to the half-space image value mu b / (4 pi d).
The reference trajectory integrates dd/dt = -M b |sigma^_xy(d)|.
"""
import argparse
import glob
import math
import os
import sys

import numpy as np


def sigma_block(d, W, H, mu=1.0, b=1.0, nmax=None):
    """|sigma^_xy| at the dislocation, screw at depth d in a W x H antiplane block (see doc)."""
    if nmax is None:
        nmax = int(30 * W / (math.pi * d)) + 50
    y = np.linspace(0.0, W / 2, int(40 * W / d) + 2001)  # integrand even in y: 2 x half range
    tot = 0.0
    g = y / (y ** 2 + d ** 2)
    for n in range(nmax):
        k = (2 * n + 1) * math.pi / W
        c = (4.0 / W) * np.trapezoid(g * np.sin(k * y), y)
        r = math.exp(-k * d) * (1 - math.exp(-2 * k * (H - d))) / (1 + math.exp(-2 * k * H))
        tot += c * r
        if k * d > 40:
            break
    return mu * b / (2 * math.pi) * tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--png", default=None)
    ap.add_argument("--xmid", type=float, default=1000.0)
    ap.add_argument("--dmin", type=float, default=8.0)
    ap.add_argument("--tol", type=float, default=0.02,
                    help="block reference: max mean |v_DD/v_ref - 1|; halfspace: max error of the d^2 slope")
    ap.add_argument("--reference", choices=["block", "halfspace"], default="block")
    a = ap.parse_args()

    info = {}
    for line in open(os.path.join(a.run, "case_info.txt")):
        k, v = line.split()
        info[k] = float(v)
    d0, b, mu, M = info["depth"], info["b"], info["mu"], info["mobility_linear"]
    tau = info.get("applied_tau", 0.0)   # applied resolved shear stress, > 0 toward the surface
    if M <= 0:
        print("FAIL case has no linear mobility"); sys.exit(1)

    steps, ts, ds, dspread = [], [], [], []
    for fn in sorted(glob.glob(os.path.join(a.run, "out", "ddfem_ddnodes_*.txt"))):
        t = None
        with open(fn) as f:
            first = f.readline()
            if first.startswith("# time"):
                t = float(first.split()[2])
        D = np.loadtxt(fn, ndmin=2)
        if t is None or len(D) == 0:
            continue
        x, z = D[:, 2], D[:, 4]
        m = np.abs(x) < a.xmid
        if not m.any():
            continue
        steps.append(int(os.path.basename(fn).split("_")[-1].split(".")[0]))
        ts.append(t); ds.append(-z[m].mean()); dspread.append(z[m].max() - z[m].min())
    steps, ts, ds, dspread = map(np.array, (steps, ts, ds, dspread))
    o = np.argsort(steps)
    steps, ts, ds, dspread = steps[o], ts[o], ds[o], dspread[o]
    t0 = ts[0]
    tt = ts - t0

    slope_th = M * mu * b ** 2 / (2 * math.pi)
    use = ds >= a.dmin
    if use.sum() < 3:
        print("FAIL too few samples with d >= %g" % a.dmin); sys.exit(1)
    p = np.polyfit(tt[use], ds[use] ** 2, 1)
    slope = -p[0]
    rel = slope / slope_th - 1
    lin = np.max(np.abs(np.polyval(p, tt[use]) - ds[use] ** 2)) / (ds[use][0] ** 2)

    print("case %s: d0 = %g, M = %g 1/(Pa s), mu = %g Pa, b = %g" % (a.run, d0, M, mu, b))
    print("samples %d (steps %d..%d), time 0 .. %.4g s, depth %.2f -> %.2f, middle-line straightness max %.2f"
          % (len(ts), steps[0], steps[-1], tt[-1], ds[0], ds[-1], dspread.max()))
    print("d^2(t) slope: fitted %.5g, analytic M mu b^2/(2 pi) = %.5g  (%+.2f %%), max deviation from a line %.2e of d0^2"
          % (slope, slope_th, 100 * rel, lin))
    ok = abs(rel) < a.tol
    if tau != 0:
        print("applied resolved shear stress %.4g Pa toward the surface: the d^2 slope test does not apply; "
              "references are v = M b (sigma_image(d) + tau)" % tau)

    # exact finite-block (2D antiplane) reference
    # make_ddfem_screw_case.py: the mesh spans y in [-ly, ly] (ly is a half width), z in [-height, 0]
    W, H = 2 * info["ly"], info["height"]
    dg = np.linspace(max(1.0, 0.5 * ds.min()), d0 * 1.05, 120)
    sg = np.array([sigma_block(x, W, H, mu, b) for x in dg])
    ratio0 = np.interp(d0, dg, sg) / (mu * b / (4 * math.pi * d0))
    sref = lambda x: np.interp(x, dg, sg)
    # reference trajectory, RK4 from (t=0, d0) on the DD sample times
    tref = np.linspace(0, tt[-1], 4000); dref = np.empty_like(tref); dref[0] = ds[0]
    vf = lambda x: -M * b * (sref(x) + tau)
    for i in range(1, len(tref)):
        h = tref[i] - tref[i - 1]; x = dref[i - 1]
        k1 = vf(x); k2 = vf(x + .5 * h * k1); k3 = vf(x + .5 * h * k2); k4 = vf(x + h * k3)
        dref[i] = x + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    # velocity ratio sample by sample (midpoints)
    vdd = -np.diff(ds) / np.diff(tt); dm = 0.5 * (ds[1:] + ds[:-1])
    vr = vdd / (M * b * (sref(dm) + tau)) - 1
    um = dm >= a.dmin
    print("finite block %g x %g (free sides, fixed bottom): sigma^ at d0 = %.4f x half-space image"
          % (W, H, ratio0))
    print("DD speed vs block reference: mean %+.2f %%, min %+.2f %%, max %+.2f %%; final depth DD %.2f, reference %.2f"
          % (100 * vr[um].mean(), 100 * vr[um].min(), 100 * vr[um].max(), ds[-1], np.interp(tt[-1], tref, dref)))
    if a.reference == "block":
        ok = abs(vr[um].mean()) < a.tol
        print("RESULT: %s (block reference, tolerance %.1f %% on the mean speed, d >= %g)"
              % ("PASS" if ok else "FAIL", 100 * a.tol, a.dmin))
    else:
        print("RESULT: %s (half-space reference, tolerance %.1f %% on the slope, d >= %g)"
              % ("PASS" if ok else "FAIL", 100 * a.tol, a.dmin))

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
        tps = tt * 1e12
        tl = np.linspace(0, tt[-1], 200)
        A = ax[0]
        A.plot(tps, ds, "o", ms=3, label="DD (middle of the line)")
        if tau == 0:
            dth = np.sqrt(np.clip(ds[0] ** 2 - slope_th * tl, 0, None))
            A.plot(tl * 1e12, dth, "--", c="gray", label="half-space formula μb²/(4πd)")
        A.plot(tref * 1e12, dref, "-", c="k", label="exact for this %g×%g Å block" % (W, H))
        A.axhline(0, c="tab:red", lw=2); A.text(tps[0], 0.8, "free surface", color="tab:red")
        A.set_xlabel("time (ps)"); A.set_ylabel("depth d (Å)"); A.legend(fontsize=9)
        A.set_title("Screw dislocation pulled to the surface")
        A = ax[1]
        A.plot(dm, 100 * vr, "o", ms=3, label="vs exact block reference")
        A.plot(dm, 100 * (vdd / (M * b * (mu * b / (4 * math.pi * dm) + tau)) - 1), "s", ms=2.5, c="gray",
               label="vs half-space formula")
        A.axhline(0, c="k", lw=1)
        A.invert_xaxis(); A.set_xlabel("depth d (Å)  (time runs to the right)")
        A.set_ylabel("DD speed error (%)")
        A.set_title("Speed error: mean %+.2f %% vs block reference" % (100 * vr[um].mean()), fontsize=10)
        A.legend(fontsize=9)
        fig.suptitle("DD–FEM superposition with feedback, linear mobility M = %g 1/(Pa·s)" % M
                     + ("" if tau == 0 else ", applied τ = %g MPa toward the surface" % (tau / 1e6)))
        plt.tight_layout(); plt.savefig(a.png, dpi=110)
        print("wrote", a.png)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
