#!/usr/bin/env python3
"""Make a CADD3D case with one FCC prismatic (vacancy) loop inside the MD region (test A).

usage: python3 make_prismatic_case.py SRC_CASE_DIR OUT_DIR [options]
       python3 make_prismatic_case.py --relaxed OUT_DIR
       python3 make_prismatic_case.py --temp T BASE_DIR OUT_DIR [--eps EPS] [--seed S]

SRC is a test2 DXA case (e.g. test2_xslip_nohatch: Ercolessi Al, a = 4.032 A, x=[11-2], y=[111],
z=[1-10], DXA centrelines, DETECT_LINE_ORDERED). Its lib_file.config, paradis.ctrl, lammps.config,
impose_shearstrain.py and run_test2.pbs are taken over with these changes:

  * Atoms: a new perfect lattice in the test2 box (72 x 30 x 56 periods, 725760 atoms) written to
    prismatic_atoms.lammps, minus two adjacent (1-10) layers (|z| < a*sqrt(2)/4) inside the loop:
    a vacancy prismatic loop, b = a/2[1-10] = +z (prismatic_atoms_unrelaxed.lammps). The
    platelet is collapsed by a CG minimization with the standalone LAMMPS (minimize.in,
    run_minimize.pbs, LAMMPS 17 Feb 2022 -> relaxed.data); "make_prismatic_case.py --relaxed OUT"
    then writes prismatic_atoms.lammps, which the run reads. No restart file is used. (A minimize
    in lammps.config aborts: in the LibMultiScale LAMMPS (18 Mar 2011) every init() after a
    minimize ends in a double free.)
  * Loop shape: a parallelogram in the x-y plane, all sides edge on the two {111} planes that
    contain b: two sides along x = [11-2] on (111) planes y = +-H, two sides along [112] on
    (11-1) planes (normal (2 sqrt2/3, 1/3, 0)), 70.5 degrees from x. H and the (11-1) offsets
    are put midway between atomic layers: 2H = H_LAYERS*d, width W = W_LAYERS*d/(2 sqrt2/3),
    d = a/sqrt3 the {111} spacing.
  * DD: the same loop as ParaDiS nodes (prismatic_loop.data), free (constraint 0), segments of
    about SEG A, each arm with the normal of its side (corner nodes carry one of each). Sense as
    in test2, whose MD dipole is also vacancy type (two (1-10) layers missing between its
    sources): clockwise seen from +z (top side along +x), b = +z along the line direction.
  * Loading: sigma_yz = SIGMA (Pa) from step 0 (LET STEP0 = 0, appliedStress yz = -SIGMA in
    paradis.ctrl, sign opposite to MD as in test2). Under sigma_yz every side is pushed along
    +-z: the (111) sides with the full stress, the (11-1) sides with a third of it, so the loop
    is drawn out along z (a prism along b) and leaves the MD region through its z faces.
  * run_test2.pbs: job name prism_loop, AMEL path (--amel).

options:
  --w-layers N   width in (11-1) layer spacings (default 24 -> W = 59.3 A)
  --h-layers N   2H in (111) layer spacings (default 22 -> H = 25.6 A)
  --seg A        DD segment length target (default 10 A)
  --sigma PA     applied sigma_yz in Pa (default 800e6)
  --z-layers K   loop plane at z0 = K*d220 (default 0; e.g. -28 -> z0 = -39.9 A, near the MD face
                 z = -72.8, so that the side gliding to -z reaches DD soon)
  --amel PATH    AMEL executable for run_test2.pbs
  --lmp PATH     standalone LAMMPS for run_minimize.pbs (default $LMP_BIN, else lmp on PATH)
  --lmp-lib DIR  added to LD_LIBRARY_PATH for it (default $LMP_LIB, else none)
--temp T BASE OUT: a finite-temperature copy of a finished prismatic case BASE (no new relaxation):
  Langevin slabs at T; atoms and LAMMPS box of prismatic_atoms.lammps scaled by 1+eps about the
  origin (reference positions follow at STEP0), interior (non-pad) atoms get velocities at 2T at
  STEP0 (SEED S, default 4928); the geometry LETs XHI..ZLO are scaled by 1+eps. eps(T) from
  the measured Ercolessi-Adams expansion (0.152 / 0.317 / 0.482 % at 100 / 200 / 300 K, linear
  between) unless --eps. Unchanged: DD mobility (0 K table), core templates, ParaDiS burgMag.
  fmm_tbl is linked to BASE's.
Input files that are symlinks stay symlinks; fmm_tbl is copied (or linked if it is a link).
"""
import os, re, shutil, sys
import numpy as np


def opt(name, default, typ=float):
    return typ(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


def write_data(path, pos, lo, hi, title):
    with open(path, "w") as w:
        w.write(title + "\n\n%d atoms\n\n1 atom types\n\n" % len(pos))
        for k, ax in enumerate("xyz"):
            w.write("%.12e %.12e %slo %shi\n" % (lo[k], hi[k], ax, ax))
        w.write("\nMasses\n\n1 26.982\n\nAtoms\n\n")
        ids = np.arange(1, len(pos) + 1)
        np.savetxt(w, np.column_stack([ids, np.ones(len(pos)), pos]), fmt="%d %d %.10f %.10f %.10f")


if sys.argv[1] == "--relaxed":
    # step 2: CASE/relaxed.data (minimize.in, write_data) -> CASE/prismatic_atoms.lammps, the run's atoms
    case = os.path.abspath(sys.argv[2])
    lines = open(os.path.join(case, "relaxed.data")).read().splitlines()
    n = int(next(l for l in lines if l.strip().endswith(" atoms")).split()[0])
    box = np.array([[float(v) for v in next(l for l in lines if l.strip().endswith("%slo %shi" % (ax, ax))).split()[:2]]
                    for ax in "xyz"])
    k = next(i for i, l in enumerate(lines) if l.startswith("Atoms"))
    rows = [l.split() for l in lines[k + 1:] if l.strip()][:n]
    a = np.array([r[:5] for r in rows], float)       # id type x y z [ix iy iz]
    assert len(a) == n
    a = a[np.argsort(a[:, 0])]
    assert np.all(a[:, 0] == np.arange(1, n + 1))
    pos = a[:, 2:5]
    # wrap into the box (the minimizer may move an atom across a periodic face)
    L = box[:, 1] - box[:, 0]
    pos = box[:, 0] + np.mod(pos - box[:, 0], L)
    u = np.loadtxt(os.path.join(case, "prismatic_atoms_unrelaxed.lammps"), skiprows=16)[:, 2:5]
    du = pos - u
    du -= L * np.round(du / L)
    write_data(os.path.join(case, "prismatic_atoms.lammps"), pos, box[:, 0], box[:, 1],
               "LAMMPS data file: prismatic loop case after CG minimization (make_prismatic_case.py --relaxed)")
    print("%s: %d atoms relaxed; displacement max %.3f A, > 0.5 A for %d atoms" % (
        case, n, np.linalg.norm(du, axis=1).max(), (np.linalg.norm(du, axis=1) > 0.5).sum()))
    sys.exit(0)

if sys.argv[1] == "--temp":
    # finite T: BASE (a relaxed prismatic case) -> OUT at temperature T
    T = float(sys.argv[2])
    base, out = os.path.abspath(sys.argv[3]), os.path.abspath(sys.argv[4])
    if "--eps" in sys.argv:
        eps = opt("--eps", 0.0)
    else:   # Ercolessi-Adams Al, NPT at zero pressure (LAMMPS 2022, 6912 atoms): a(0 K) = 4.032082 A
        Tt, et = [0.0, 100.0, 200.0, 300.0], [0.0, 0.001516, 0.003165, 0.004822]
        if not 0.0 <= T <= 300.0:
            sys.exit("--temp: no measured expansion above 300 K, give --eps")
        eps = float(np.interp(T, Tt, et))
    seed = opt("--seed", 4928, int)
    f = 1.0 + eps
    os.makedirs(out)
    for d in ["paraview", "dumps", "dxa_points", "snap", "restart"]:
        os.makedirs(os.path.join(out, d))
    for fn in os.listdir(base):
        p = os.path.join(base, fn)
        if fn == "fmm_tbl":
            # large and unchanged: link to the base case's file
            os.symlink(os.path.realpath(p), os.path.join(out, fn))
        elif fn in ("paradis.ctrl", "lammps.config", "prismatic_loop.data") or fn.endswith(".pbs"):
            shutil.copy(p, out)
    # atoms and LAMMPS box expanded in the data file itself: the run starts on the expanded lattice
    # and imposeP0 takes the reference positions from it at STEP0. (Expanding at STEP0 inside the
    # run needs the LAMMPS box changed first; CHANGE_DOMAIN_BOX does that only when a restart is read.)
    dat = os.path.join(base, "prismatic_atoms.lammps")
    head = open(dat).read(2000).splitlines()
    box = np.array([[float(v) for v in next(l for l in head if l.strip().endswith("%slo %shi" % (ax, ax))).split()[:2]]
                    for ax in "xyz"]) * f
    a = np.loadtxt(dat, skiprows=16)
    assert len(a) == int(next(l for l in head if l.strip().endswith(" atoms")).split()[0])
    assert np.all(a[:, 0] == np.arange(1, len(a) + 1))
    write_data(os.path.join(out, "prismatic_atoms.lammps"), a[:, 2:5] * f, box[:, 0], box[:, 1],
               "LAMMPS data file: prismatic loop case, expanded by %.6f for T = %g K (make_prismatic_case.py --temp)"
               % (eps, T))
    shutil.copy(os.path.join(base, "impose_shearstrain.py"), out)

    lib = open(os.path.join(base, "lib_file.config")).read()
    lib = re.sub(r"^# prismatic loop test A[^\n]*", lambda m: m.group(0) + ", T = %g K (eps %.6f)" % (T, eps),
                 lib, count=1, flags=re.M)
    n = len(re.findall(r"LANGEVIN INPUT \S+ TEMP ", lib))
    assert n == 2, "expected two Langevin slabs"
    lib = re.sub(r"(LANGEVIN INPUT \S+ TEMP )\S+", r"\g<1>%g" % T, lib)
    lib = re.sub(r"(LANGEVIN[^\n]*SEED )(\d+)", lambda m: m.group(1) + str(seed + int(m.group(2))), lib)
    nlet = len(re.findall(r"^LET\s+[XYZ](?:HI|LO)\s*=", lib, flags=re.M))
    assert nlet == 6, "expected LET XHI..ZLO"
    lib = re.sub(r"^(LET\s+[XYZ](?:HI|LO)\s*=\s*)(-?[0-9.eE+-]+)",
                 lambda m: "%s%.10g" % (m.group(1), float(m.group(2)) * f), lib, flags=re.M)
    lib = re.sub(r"^LET STEP0", "LET THERMEXP = %.6f\nLET TEMPK = %g\nLET STEP0" % (eps, T), lib, count=1, flags=re.M)
    lib = re.sub(r"^GEOMETRY total_md ", "GEOMETRY inner    CUBE BBOX MDXLO MDXHI MDYLO MDYHI MDZLO MDZHI\n"
                 "GEOMETRY total_md ", lib, count=1, flags=re.M)
    lib = re.sub(r"^FILTER Fdd ", "FILTER Finner   GEOM INPUT md GEOMETRY inner\nFILTER Fdd ", lib, count=1, flags=re.M)
    m = re.search(r"STIMULATION imposestrain[^\n]*\n", lib)
    assert m and lib.count("GEOMETRY inner ") == 1 and lib.count("FILTER Finner ") == 1
    lib = lib[:m.end()] + """
#finite temperature (make_prismatic_case.py --temp): atoms start on the expanded lattice
#(prismatic_atoms.lammps), interior atoms get velocities at 2T
STIMULATION initvel  TEMPERATURE INPUT Finner TEMP %g SEED %d ONESHOT STEP0
""" % (2 * T, seed) + lib[m.end():]
    open(os.path.join(out, "lib_file.config"), "w").write(lib)
    for fn in os.listdir(out):
        if fn.endswith(".pbs"):
            p = os.path.join(out, fn)
            s = re.sub(r"^#PBS -N \S+", "#PBS -N prism_T%d" % round(T), open(p).read(), count=1, flags=re.M)
            open(p, "w").write(s)
    print("%s: T = %g K, eps = %.6f, LAMMPS box x %.4f..%.4f; DD mobility unchanged (0 K table)" % (
        out, T, eps, box[0][0], box[0][1]))
    sys.exit(0)

src, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
lmp = opt("--lmp", os.environ.get("LMP_BIN", "lmp"), str)           # tested with LAMMPS 17 Feb 2022 (HPE MPT 2.28)
lmp_lib = opt("--lmp-lib", os.environ.get("LMP_LIB", ""), str)
w_layers = opt("--w-layers", 24, int)
h_layers = opt("--h-layers", 22, int)
seg = opt("--seg", 10.0)
sigma = opt("--sigma", 800e6)
z_layers = opt("--z-layers", 0, int)
amel = opt("--amel", None, str)

A = 4.032
d111 = A / np.sqrt(3.0)                       # {111} layer spacing
d220 = A * np.sqrt(2.0) / 4.0                 # (1-10) layer spacing, |b| = 2*d220
sx, sy = -1.0 / 3.0, 2.0 * np.sqrt(2.0) / 3.0 # [112] in the lab frame (unit, in the x-y plane)
n2 = np.array([2.0 * np.sqrt(2.0) / 3.0, 1.0 / 3.0, 0.0])   # (11-1) normal in the lab frame
H = h_layers * d111 / 2.0
W = w_layers * d111 / n2[0]
P = W * n2[0] / 2.0                           # the (11-1) sides lie on n2.r = +-P
z0 = z_layers * d220                          # a (1-10) layer boundary: layers at (k+1/2)*d220
cot = -sx / sy                                # x shift per unit y along a (11-1) side: 0.35355

# ---------------------------------------------------------------- atoms
R = np.array([[1, 1, -2], [1, 1, 1], [1, -1, 0]], float)
R /= np.linalg.norm(R, axis=1)[:, None]       # rows: lab axes in cubic coordinates
nper = np.array([72, 30, 56])
per = A * np.array([np.sqrt(6.0) / 2.0, np.sqrt(3.0), np.sqrt(2.0) / 2.0])
hi = nper * per / 2.0
lo = -hi
# a lattice site at r0 puts the (111) and (11-1) layers at (k+1/2)*d111 and the (1-10) layers
# at (k+1/2)*d220: the loop's glide planes y = +-H, n2.r = +-P lie midway between atomic layers
r0 = np.array([d111 / (6.0 * n2[0]) * 2.0, d111 / 2.0, d220 / 2.0])
assert abs(r0 @ n2 - d111 / 2.0) < 1e-9
basis = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
nc = int(np.ceil(np.linalg.norm(hi) / A)) + 2
g = np.arange(-nc, nc + 1)
cells = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
eps = 1e-6
pos = []
for b in basis:
    lab = ((cells + b) * A) @ R.T + r0
    keep = np.all((lab >= lo - eps) & (lab < hi - eps), axis=1)
    pos.append(lab[keep])
pos = np.concatenate(pos)
assert len(pos) == 6 * nper.prod(), (len(pos), 6 * nper.prod())
inside = (np.abs(pos[:, 1]) < H) & (np.abs(pos @ n2) < P) & (np.abs(pos[:, 2] - z0) < d220)
pos = pos[~inside]
nrem = int(inside.sum())

# ---------------------------------------------------------------- DD loop
TL = np.array([-W / 2 - cot * H, H, z0])
TR = np.array([W / 2 - cot * H, H, z0])
BR = np.array([W / 2 + cot * H, -H, z0])
BL = np.array([-W / 2 + cot * H, -H, z0])
ny = np.array([0.0, 1.0, 0.0])
sides = [(TL, TR, ny), (TR, BR, n2), (BR, BL, ny), (BL, TL, n2)]   # clockwise seen from +z
nodes, arm_n = [], []          # node positions; normal of the arm to the next node
for p0, p1, nrm in sides:
    k = max(1, int(round(np.linalg.norm(p1 - p0) / seg)))
    for i in range(k):
        nodes.append(p0 + (p1 - p0) * i / k)
        arm_n.append(nrm)
N = len(nodes)
for p0, p1, nrm in sides:      # every side in its own plane, b in every plane
    assert abs((p1 - p0) @ nrm) < 1e-9 and abs(nrm[2]) < 1e-12

# ---------------------------------------------------------------- copy SRC
os.makedirs(out, exist_ok=True)
for fn in ("lib_file.config", "lammps.config", "paradis.ctrl", "impose_shearstrain.py",
           "run_test2.pbs", "fmm_tbl", "fmm.table"):
    p = os.path.join(src, fn)
    if not os.path.lexists(p):
        continue
    dst = os.path.join(out, fn)
    if os.path.islink(dst) or os.path.isfile(dst):
        os.remove(dst)
    elif os.path.isdir(dst):
        shutil.rmtree(dst)
    if os.path.islink(p):
        os.symlink(os.readlink(p), dst)
    elif os.path.isdir(p):
        shutil.copytree(p, dst)
    else:
        shutil.copy2(p, dst)
for dd in ("dumps/paradis_output/restart", "paraview", "dxa_points"):
    os.makedirs(os.path.join(out, dd), exist_ok=True)


def sub1(s, pat, rep, what):
    s2, n = re.subn(pat, rep, s, flags=re.M)
    assert n == 1, "%s: %d matches for %r" % (what, n, pat)
    return s2


# --- lib_file.config
f = os.path.join(out, "lib_file.config")
s = open(f).read()
s = re.sub(r"^RESTART_FILE .*\n", "", s, flags=re.M)          # absent if SRC is a prismatic case
s = re.sub(r"^# prismatic loop test A .*\n", "", s, flags=re.M)
s = sub1(s, r"^(DATAFILE\s+)\S+", r"\g<1>prismatic_loop.data", "lib_file.config")
s = sub1(s, r"^LET STEP0 = .*$", "LET STEP0 = 0", "lib_file.config")
s = sub1(s, r"^LET sigmayz= .*$", "LET sigmayz= %.1f" % sigma, "lib_file.config")
s = sub1(s, r"^(DETECT_LINE_CROSS_SLIP) .*$", r"\1 0", "lib_file.config")
s = sub1(s, r"^(DETECT_LINE_ORDERED) .*$", r"\1 1", "lib_file.config")
s = ("# prismatic loop test A (make_prismatic_case.py): W = %.3f A, H = %.3f A, %d DD nodes, "
     "%d atoms removed, sigma_yz = %.3g Pa, z0 = %.3f A\n" % (W, H, N, nrem, sigma, z0)) + s
open(f, "w").write(s)

# --- lammps.config: the relaxed atoms. No minimize here: in the LAMMPS of the LibMultiScale build
# (18 Mar 2011) any init() after a minimize aborts with a double free. minimize.in relaxes the
# platelet beforehand with a standalone LAMMPS 2022 (run_minimize.pbs), see the steps at the end
f = os.path.join(out, "lammps.config")
s = open(f).read()
s = sub1(s, r"^read_data\s+\S+", "read_data  prismatic_atoms.lammps", "lammps.config")
open(f, "w").write(s)
pair = re.findall(r"^pair_(?:style|coeff) .*$", s, re.M)
assert len(pair) == 2, pair
with open(os.path.join(out, "minimize.in"), "w") as w:
    w.write("# collapse the removed (1-10) platelet into the prismatic loop (make_prismatic_case.py)\n"
            "units metal\ndimension 3\natom_style atomic\nboundary p p p\n"
            "read_data prismatic_atoms_unrelaxed.lammps\n" + "\n".join(pair) + "\n"
            "neighbor 0.1 bin\nneigh_modify every 1 delay 0 check yes\nthermo 50\n"
            "min_style cg\nminimize 0.0 1.0e-6 5000 50000\n"
            "write_data relaxed.data nocoeff\n")

# --- paradis.ctrl: appliedStress = [xx yy zz yz xz xy], yz = -sigma (sign opposite to MD)
f = os.path.join(out, "paradis.ctrl")
s = open(f).read()
m = re.search(r"appliedStress\s*=\s*\[([^\]]*)\]", s)
assert m, "no appliedStress in paradis.ctrl"
v = [float(x) for x in m.group(1).split()]
assert len(v) == 6
v = [0.0, 0.0, 0.0, -sigma, 0.0, 0.0]
s = s[:m.start(1)] + "\n" + "\n".join("%.6e" % x for x in v) + "\n" + s[m.end(1):]
open(f, "w").write(s)

# --- run_test2.pbs
f = os.path.join(out, "run_test2.pbs")
if os.path.exists(f):
    s = open(f).read()
    s = sub1(s, r"^#PBS -N .*$", "#PBS -N prism_loop", "run_test2.pbs")
    if amel:
        s = sub1(s, r"\S+/clients/AMEL", amel, "run_test2.pbs")
    open(f, "w").write(s)


# --- run_minimize.pbs: standalone LAMMPS 2022 (HPE MPT 2.28, libstdc++ from the build's conda env)
f = os.path.join(out, "run_test2.pbs")
hdr = [l for l in open(f).read().splitlines() if l.startswith("#PBS")] if os.path.exists(f) else []
hdr = [("#PBS -N prism_min" if l.startswith("#PBS -N") else
        "#PBS -l walltime=1:00:00" if l.startswith("#PBS -l walltime") else l) for l in hdr]
with open(os.path.join(out, "run_minimize.pbs"), "w") as w:
    w.write("#!/bin/bash\n" + "\n".join(hdr) + "\n"
            "# CG minimization of the prismatic loop platelet (make_prismatic_case.py) -> relaxed.data\n"
            "cd $PBS_O_WORKDIR\nsource /usr/share/modules/init/bash\nmodule purge\n"
            "module load mpi-hpe/mpt.2.28_25Apr23_rhel87\n"
            + ("export LD_LIBRARY_PATH=%s:$LD_LIBRARY_PATH\n" % lmp_lib if lmp_lib else "") +
            "mpiexec -np 40 %s -in minimize.in > minimize.log 2>&1\n"
            "echo \"exit=$? $(date)\" > minimize_finished.txt\n" % lmp)

# ---------------------------------------------------------------- write atoms and DD nodes
write_data(os.path.join(out, "prismatic_atoms_unrelaxed.lammps"), pos, lo, hi,
           "LAMMPS data file: perfect Al lattice (a = %.4f, x=[11-2] y=[111] z=[1-10]) with a "
           "vacancy prismatic loop platelet removed (make_prismatic_case.py)" % A)

with open(os.path.join(out, "prismatic_loop.data"), "w") as w:
    w.write("dataFileVersion =   4\nnumFileSegments =   1\n"
            "minCoordinates = [\n  -5000.0\n  -5000.0\n  -5000.0\n  ]\n"
            "maxCoordinates = [\n  5000.0\n  5000.0\n  5000.0\n  ]\n"
            "nodeCount = %d\ndataDecompType =   1\ndataDecompGeometry = [\n  1\n  1\n  1\n  ]\n"
            "domainDecomposition = \n -5000.0\n   -5000.0\n     -5000.0\n     5000.0\n   5000.0\n 5000.0\n"
            "nodalData = \n" % N)
    for i in range(N):
        prv, nxt = (i - 1) % N, (i + 1) % N
        x = nodes[i]
        w.write("\t 0,%d %.10f %.10f %.10f 2 0\n" % (i + 1, x[0], x[1], x[2]))
        # arm to the next node: b = +z along the line direction; arm to the previous node: -z
        w.write("\t\t 0,%d 0.0 0.0 1.0\n\t\t\t %.10f %.10f %.10f\n" % (nxt + 1, *arm_n[i]))
        w.write("\t\t 0,%d 0.0 0.0 -1.0\n\t\t\t %.10f %.10f %.10f\n" % (prv + 1, *arm_n[prv]))

print("%s: W = %.3f A, H = %.3f A, corners TL %s TR %s BR %s BL %s" % (
    out, W, H, np.round(TL[:2], 3), np.round(TR[:2], 3), np.round(BR[:2], 3), np.round(BL[:2], 3)))
print("  atoms %d (removed %d, two (1-10) layers = %.0f expected), DD nodes %d, sigma_yz %.3g Pa" % (
    len(pos), nrem, 2 * W * 2 * H / (A ** 3 / 4 / d220), N, sigma))
print("next: in OUT, qsub run_minimize.pbs (standalone LAMMPS -> relaxed.data), then\n"
      "      python3 make_prismatic_case.py --relaxed OUT (-> prismatic_atoms.lammps), then qsub run_test2.pbs")
