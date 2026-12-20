#!/usr/bin/env python3
"""Make a CADD3D loop case that detects dislocations with DXA instead of the centro filter.

usage: python3 make_dxa_case.py SRC_CASE_DIR OUT_DIR [--md N] [--lines] [--centro] [--amel PATH]

Changes against SRC (an sf410 / zero-stress loop case):
  * lib_file.config: COMPUTE slipatoms (positions of the Fslip slab) and COMPUTE dxa1
    (PYTHON, gathered on rank 0); DETECT_COMPUTE centro1 -> dxa1. The centro chain and its
    dislo_md dump stay, for comparison. --md N sets PROCESSORS md N.
  * impose_shearstrain.py: branch for "slipatoms": DXA lines (python_functions/dxa_detection.py)
    sampled every 2 A, cut to the MD region without the pad, sector-averaged exactly like the
    centro detection (so both partials average to the middle of the core), put on the DD plane.
    Every call appends a line to dxa_log.txt and writes the returned points to dxa_points/.
  * --lines: the compute returns full-dislocation centrelines instead (10 columns:
    x y z bx by bz nx ny nz piece_id, dxa_detection.dxa_centreline_rows): partials paired
    and averaged, cut to the same region; the C++ side snaps every slaved DD node to the
    closest centreline point (DETECT_LINE_REACH). Rows are saved to dxa_points/.
  * --centro: no DXA at all, only copy the case (baseline with the same build/defaults).
  * --amel PATH: AMEL executable used in run_T.pbs.
  * output folders dumps/paradis_output and paraview/ are created.
"""
import os, re, shutil, sys

src, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
md = None
lines = "--lines" in sys.argv
centro = "--centro" in sys.argv
amel = sys.argv[sys.argv.index("--amel") + 1] if "--amel" in sys.argv else None
if "--md" in sys.argv:
    md = int(sys.argv[sys.argv.index("--md") + 1])

os.makedirs(out, exist_ok=True)
for fn in os.listdir(src):
    p = os.path.join(src, fn)
    if os.path.islink(p):
        dst = os.path.join(out, fn)
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(os.readlink(p), dst)
    elif os.path.isfile(p) and fn in ("fmm.table", "lammps.config", "lib_file.config", "nodes.data",
                                      "paradis.ctrl", "impose_shearstrain.py", "run_T.pbs",
                                      "restart_restart-0000.xml.gz"):
        shutil.copy2(p, os.path.join(out, fn))
for d in ("dumps/paradis_output", "paraview", "dxa_points"):
    os.makedirs(os.path.join(out, d), exist_ok=True)

# --- lib_file.config
f = os.path.join(out, "lib_file.config")
s = open(f).read()
if centro:
    add = None
anchor = re.search(r"^COMPUTE centro1 .*$", s, re.M)
assert anchor, "no 'COMPUTE centro1' line"
add = None if centro else ("\n#DXA detection (dxa/make_dxa_case.py): positions of the slip slab -> OVITO DXA on rank 0\n"
       "COMPUTE slipatoms EXTRACT INPUT Fslip FIELD position\n"
       "COMPUTE dxa1 PYTHON INPUT slipatoms FILENAME impose_shearstrain GATHER GATHER_ROOT 0")
if add:
    s = s[:anchor.end()] + add + s[anchor.end():]
    assert s.count("DETECT_COMPUTE centro1") == 1
    s = s.replace("DETECT_COMPUTE centro1", "DETECT_COMPUTE dxa1")
if md is not None:
    s = re.sub(r"^(PROCESSORS\s+md\s+)\S+", r"\g<1>%d" % md, s, flags=re.M)
open(f, "w").write(s)

# --- impose_shearstrain.py
f = os.path.join(out, "impose_shearstrain.py")
s = open(f).read()
branch = '''  elif("slipatoms" in kwargs):
  # DXA detection (dxa/make_dxa_case.py)
    import time
    from dxa_detection import dxa_line_points
    t0 = time.time()
    pos = np.asarray(kwargs["slipatoms"], dtype=float).reshape(-1, 3)
    q, burg, tang, nlines, used = dxa_line_points(pos, spacing=2.0)
    MDXLO = float(kwargs["MDXLO"]); MDXHI = float(kwargs["MDXHI"])
    MDZLO = float(kwargs["MDZLO"]); MDZHI = float(kwargs["MDZHI"])
    inside = (MDXLO < q[:, 0]) & (q[:, 0] < MDXHI) & (MDZLO < q[:, 2]) & (q[:, 2] < MDZHI)
    q = q[inside]
    x, y, z = [], [], []
    if len(q) >= 3:
      x, y, z = detect_dislocation_loop(list(q[:, 0]), list(q[:, 1]), list(q[:, 2]), 5)
    res = np.zeros((len(x), 3))
    yplane = -float(kwargs["LATTICE"]) * float(kwargs["DY"]) / 6.
    for i in range(len(x)):
      res[i, 0] = x[i]
      res[i, 1] = yplane
      res[i, 2] = z[i]
    step = int(kwargs["step"]) if "step" in kwargs else -1
    with open("dxa_log.txt", "a") as lg:
      lg.write("step %d atoms %d lines %d dxa %d linepts_in_md %d points_to_dd %d ymin %.2f ymax %.2f time %.2f\\n" % (
        step, len(pos), nlines, int(used), len(q), len(x),
        q[:, 1].min() if len(q) else 0., q[:, 1].max() if len(q) else 0., time.time() - t0))
    if step >= 0:
      np.savetxt("dxa_points/step%06d.txt" % step, np.c_[q, burg[inside], tang[inside]] if len(q) else np.zeros((0, 9)),
                 fmt="%.3f", header="x y z bx by bz tx ty tz (DXA line points inside the MD region)")
    return res
'''
branch_lines = '''  elif("slipatoms" in kwargs):
  # DXA detection, full-dislocation centrelines (dxa/make_dxa_case.py --lines)
    import time
    from dxa_detection import dxa_centreline_rows
    t0 = time.time()
    pos = np.asarray(kwargs["slipatoms"], dtype=float).reshape(-1, 3)
    box = (float(kwargs["MDXLO"]), float(kwargs["MDXHI"]), float(kwargs["MDZLO"]), float(kwargs["MDZHI"]))
    rows, info = dxa_centreline_rows(pos, box=box, spacing=2.0)
    step = int(kwargs["step"]) if "step" in kwargs else -1
    with open("dxa_log.txt", "a") as lg:
      lg.write("step %d atoms %d lines %d pieces %d rows %d unpaired_partial_A %.1f time %.2f\\n" % (
        step, len(pos), info["lines"], info["pieces"], info["points"], info["unpaired_partial_length"], time.time() - t0))
    if step >= 0:
      np.savetxt("dxa_points/step%06d.txt" % step, rows, fmt="%.4f",
                 header="x y z bx by bz nx ny nz piece_id (full-dislocation centrelines inside the MD region)")
    return rows
'''
anchor = '  elif("dislo_atoms" in kwargs):'
assert s.count(anchor) == 1
if not centro:
    s = s.replace(anchor, (branch_lines if lines else branch) + anchor)
open(f, "w").write(s)

if os.path.exists(os.path.join(out, "run_T.pbs")):
    f = os.path.join(out, "run_T.pbs")
    s = open(f).read()
    s = re.sub(r"^#PBS -N .*$", "#PBS -N " + os.path.basename(out)[:15], s, flags=re.M)
    if amel:
        s = re.sub(r"\S*/clients/AMEL\b", amel, s)
    if not centro and "OVITO_THREAD_COUNT" not in s:
        s = s.replace("mpirun ", "setenv OVITO_THREAD_COUNT 1\nmpirun -x OVITO_THREAD_COUNT ", 1)
    open(f, "w").write(s)
print("made", out)
