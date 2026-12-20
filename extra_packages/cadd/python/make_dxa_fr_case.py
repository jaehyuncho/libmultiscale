#!/usr/bin/env python3
"""Make a CADD3D Frank-Read (test2) case that detects dislocations with DXA centrelines.

usage: python3 make_dxa_fr_case.py SRC_CASE_DIR OUT_DIR [--amel PATH] [--pair-dist A]

SRC is a test2 case (two Frank-Read sources on the planes y = +-YHI/2). Changes:
  * lib_file.config: slabs of +-2*ADY around both slip planes (GEOMETRY slip), FILTER Fslip,
    COMPUTE slipatoms (their current positions) and COMPUTE dxa1 (PYTHON, gathered on
    rank 0); DETECT_COMPUTE centro1 -> dxa1. The centro chain and its dumps stay.
  * impose_shearstrain.py: branch for "slipatoms": full-dislocation centrelines from
    python_functions/dxa_detection.py (10 columns x y z bx by bz nx ny nz piece_id), cut to
    the MD region without the pad. The C++ side snaps every slaved DD node onto the closest
    centreline of the same Burgers vector (line mode). One line per call in dxa_log.txt,
    the rows in dxa_points/.
  * run_test2.pbs: job name, AMEL path (--amel), OVITO_THREAD_COUNT=1.
Input files that are symlinks stay symlinks; everything else is copied.
"""
import os, re, shutil, sys

src, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
amel = sys.argv[sys.argv.index("--amel") + 1] if "--amel" in sys.argv else None
pair_dist = float(sys.argv[sys.argv.index("--pair-dist") + 1]) if "--pair-dist" in sys.argv else 30.0

os.makedirs(out, exist_ok=True)
inputs = ("lib_file.config", "lammps.config", "paradis.ctrl", "impose_shearstrain.py", "run_test2.pbs",
          "ercolessi_dipole.data", "total_lmp_2.lammps", "restart_restart-0002.xml.gz", "fmm_tbl", "fmm.table")
for fn in inputs:
    p = os.path.join(src, fn)
    if not os.path.lexists(p):
        continue
    dst = os.path.join(out, fn)
    if os.path.lexists(dst):
        os.remove(dst)
    if os.path.islink(p):
        os.symlink(os.readlink(p), dst)
    else:
        shutil.copy2(p, dst)
for d in ("dumps/paradis_output/restart", "paraview", "dxa_points"):
    os.makedirs(os.path.join(out, d), exist_ok=True)

# --- lib_file.config
f = os.path.join(out, "lib_file.config")
s = open(f).read()
anchor = re.search(r"^COMPUTE centro1 .*$", s, re.M)
assert anchor, "no 'COMPUTE centro1' line"
add = ("\n#DXA detection (dxa/make_dxa_fr_case.py): slabs around both slip planes -> OVITO DXA on rank 0\n"
       "FILTER  Fslip     GEOM INPUT md GEOMETRY slip CURRENT_POSITION\n"
       "COMPUTE slipatoms EXTRACT INPUT Fslip FIELD position\n"
       "COMPUTE dxa1 PYTHON INPUT slipatoms FILENAME impose_shearstrain GATHER GATHER_ROOT 0")
s = s[:anchor.end()] + add + s[anchor.end():]
assert s.count("DETECT_COMPUTE centro1") == 1
s = s.replace("DETECT_COMPUTE centro1", "DETECT_COMPUTE dxa1")
g = re.search(r"^GEOMETRY ddtot .*$", s, re.M)
assert g, "no 'GEOMETRY ddtot' line"
geo = ("\n#geometry:slip slabs for DXA\n"
       "LET SLPTLO = PY-2.*ADY\nLET SLPTHI = PY+2.*ADY\nLET SLPBLO = NY-2.*ADY\nLET SLPBHI = NY+2.*ADY\n"
       "GEOMETRY slipt CUBE BBOX -INF INF SLPTLO SLPTHI -INF INF\n"
       "GEOMETRY slipb CUBE BBOX -INF INF SLPBLO SLPBHI -INF INF\n"
       "GEOMETRY slip  UNION IDS slipt slipb")
s = s[:g.end()] + geo + s[g.end():]
open(f, "w").write(s)

# --- impose_shearstrain.py
f = os.path.join(out, "impose_shearstrain.py")
s = open(f).read()
branch = '''  elif("slipatoms" in kwargs):
  # DXA detection, full-dislocation centrelines (dxa/make_dxa_fr_case.py)
    import time, os
    sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../python_functions"))
    from dxa_detection import dxa_centreline_rows
    t0 = time.time()
    pos = np.asarray(kwargs["slipatoms"], dtype=float).reshape(-1, 3)
    box = (float(kwargs["MDXLO"]), float(kwargs["MDXHI"]), float(kwargs["MDZLO"]), float(kwargs["MDZHI"]))
    rows, info = dxa_centreline_rows(pos, box=box, spacing=2.0, pair_dist=%(pd)g)
    step = int(kwargs["step"]) if "step" in kwargs else -1
    with open("dxa_log.txt", "a") as lg:
      lg.write("step %%d atoms %%d lines %%d pieces %%d rows %%d unpaired_partial_A %%.1f time %%.2f\\n" %% (
        step, len(pos), info["lines"], info["pieces"], info["points"], info["unpaired_partial_length"], time.time() - t0))
    if step >= 0:
      np.savetxt("dxa_points/step%%06d.txt" %% step, rows, fmt="%%.4f",
                 header="x y z bx by bz nx ny nz piece_id (full-dislocation centrelines inside the MD region)")
    return rows
''' % {"pd": pair_dist}
anchor = '  elif("dislo_atoms" in kwargs):'
assert s.count(anchor) == 1
s = s.replace(anchor, branch + anchor)
open(f, "w").write(s)

# --- run_test2.pbs
f = os.path.join(out, "run_test2.pbs")
if os.path.exists(f):
    s = open(f).read()
    s = re.sub(r"^#PBS -N .*$", "#PBS -N " + os.path.basename(out)[:15], s, flags=re.M)
    if amel:
        s = re.sub(r"\S*/clients/AMEL\b", amel, s)
    if "OVITO_THREAD_COUNT" not in s:
        s = s.replace("mpirun ", "setenv OVITO_THREAD_COUNT 1\nmpirun -x OVITO_THREAD_COUNT ", 1)
    open(f, "w").write(s)
print("made", out)
