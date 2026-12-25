#!/usr/bin/env python3
"""PASS/FAIL checker for the CADD3D prismatic-loop regression case (line mode, circuit DXA).

  python3 check_prism_regression.py RUN_DIR [--front Z] [--gap A] [--skip STEPS]

The case: make_prismatic_case.py --z-layers -28 (loop near the MD/DD boundary, z0 ~ -40 A),
circuit DXA with residual pieces, DETECT_LINE_ORDERED 1, DETECT_LINE_ANY_B 1,
DETECT_LINE_LEFTOVER_SNAP 1, run for 3000 steps. Checks:
  1. the run finished (finished.txt exit=0) and its log has no error / abort / segfault;
  2. every detection cycle: kept free 0, released (left over) 0, held free 0,
     i.e. every DD node inside MD with a DXA line in reach is slaved;
  3. slaved DD nodes follow MD: max distance to the DXA centreline < --gap (default 15 A; a lost line gives ~30 A),
     frames after --skip steps (default 100). The DD dump of step N is written before
     the snap of step N, so it is compared with the DXA points of step N - dfreq;
  4. the loop side reached DD: lowest DD node z < --front (default -85 A) at the last frame.
Needs RUN/run_*.log, RUN/finished.txt, RUN/paraview/total_dd-VTUs (ASCII) and RUN/dxa_points.
"""
import argparse, glob, os, re, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("run")
ap.add_argument("--front", type=float, default=-85.0)
ap.add_argument("--gap", type=float, default=15.0)
ap.add_argument("--skip", type=int, default=100)
ap.add_argument("--dfreq", type=int, default=50)
a = ap.parse_args()

ok = True
def report(name, passed, msg):
    global ok
    ok &= passed
    print("%-4s %-28s %s" % ("PASS" if passed else "FAIL", name, msg))

# 1. finished, no errors
fin = os.path.join(a.run, "finished.txt")
txt = open(fin).read() if os.path.exists(fin) else ""
logs = sorted(glob.glob(os.path.join(a.run, "run_*.log")))
log = open(logs[-1], errors="replace").read() if logs else ""
bad = len(re.findall(r"\berror\b|abort|segmentation fault|signal 11", log, re.I))
report("finished", "exit=0" in txt and bad == 0,
       "%s, %d error lines in %s" % (txt.strip() or "no finished.txt", bad,
                                   os.path.basename(logs[-1]) if logs else "no log"))

# 2. detection counters
# lines of other ranks can split a log line: match the counters, take the step if present
pat = re.compile(r"(?:\((\d+):PRE_STEP3\)[^\n]*?)?DXA_LINES:[^\n]*?kept free (\d+)[^\n]*?released \(left over\) (\d+), held free (\d+)")
cyc = [tuple(int(x) if x else -1 for x in m.groups()) for m in pat.finditer(log)]
worst = [c for c in cyc if c[1] or c[2] or c[3]]
report("all nodes in MD slaved", len(cyc) > 0 and not worst,
       "%d cycles, %d with kept free / left over / held free > 0%s" %
       (len(cyc), len(worst), " (first at step %d)" % worst[0][0] if worst else ""))

# 3. gap of slaved nodes to DXA, 4. DD front
def read_vtu(fn):
    s = open(fn).read()
    P = np.array(re.search(r"<Points><DataArray[^>]*>(.*?)</DataArray>", s, re.S).group(1).split(), float).reshape(-1, 3)
    m = re.search(r'Name="slave"[^>]*>(.*?)</DataArray>', s, re.S)
    return P, (np.array(m.group(1).split(), float) if m else np.zeros(len(P)))

vtus = sorted(glob.glob(os.path.join(a.run, "paraview", "total_dd-VTUs", "total_dd_pvf*.proc0000.vtu")))
gmax, gstep, gall = 0.0, -1, []
for fv in vtus:
    i = int(re.search(r"pvf(\d+)", fv).group(1)); step = a.dfreq * i
    fd = os.path.join(a.run, "dxa_points", "step%06d.txt" % (step - a.dfreq))
    if step < a.skip or not os.path.exists(fd):
        continue
    P, sl = read_vtu(fv)
    S = P[sl > 0.5]
    D = np.loadtxt(fd, comments="#", ndmin=2)[:, :3]
    if len(S) and len(D):
        g = np.sqrt(((S[:, None, :] - D[None]) ** 2).sum(-1)).min(1).max()
        gall.append(g)
        if g > gmax:
            gmax, gstep = g, step
report("slaved DD follows MD", len(vtus) > 0 and gmax < a.gap,
       "max gap %.1f A (step %d), limit %.1f A; median of frame maxima %.1f A" %
       (gmax, gstep, a.gap, np.median(gall) if gall else -1))
if vtus:
    P, _ = read_vtu(vtus[-1])
    zmin = P[:, 2].min()
    report("hand-off to DD", zmin < a.front, "DD zmin %.1f A at step %d, limit %.1f A" %
           (zmin, a.dfreq * int(re.search(r"pvf(\d+)", vtus[-1]).group(1)), a.front))
else:
    report("hand-off to DD", False, "no DD VTUs")

print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
