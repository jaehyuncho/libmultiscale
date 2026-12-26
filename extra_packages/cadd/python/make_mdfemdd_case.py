#!/usr/bin/env python3
"""Make an MD-FEM-DD case (CADD3D + free surface) from a finished CADD3D case.

usage: python3 make_mdfemdd_case.py BASE_CASE_DIR OUT_DIR [options]

BASE is a CADD3D case directory (e.g. a prismatic loop case of make_prismatic_case.py:
lib_file.config with a CADDTEMPLATE coupler "template dd md", paradis.ctrl, lammps.config,
run_test2.pbs). The new case adds an elastic FEM model (Akantu, 1 rank) of a block with one
free face, and the two couplers of the DD-FEM superposition:

  * DDFEM (dd-fe): DD stress -> FEM tractions on the free face, FEM correction stress -> DD
    forces, dislocations leaving through the free face are cut there (SURFACE_EXIT),
  * MDFEMPAD (md-fe), only with --md-pad: FEM correction displacement added to the MD pad
    atoms after the CADD coupler sets them (same frequency as the CADD detection,
    UPDATE_FREQUENCY). By default the FEM is coupled to DD only (image forces on DD); MD
    feels the surface only through the DD field on its pad.

Block: x in [-LX, LX], y in [-LY, LY], z in [ZS, ZS + HEIGHT]; the face z = ZS (outward normal
-z) is free, the face z = ZS + HEIGHT is fixed. The mesh is graded (first spacing H0 at the free
face and at x = 0, y = 0, growth GROWTH, up to HMAX). The MD box and the DD structure must lie
inside the block. FEM material: E = 2 mu (1 + nu) with mu, nu from paradis.ctrl (the DD field
uses them).

Files: lib_file.config, paradis.ctrl, lammps.config, impose_shearstrain.py and the DD data file
are copied, the atoms data file and fmm_tbl are linked; mesh.msh, material.dat and run.pbs are
written. PBS: MDPROC = ncpus - 2, DDPROC = 1, FE = 1.

options:
  --zs Z          free face z (default -110)
  --lx/--ly L     half widths (default 600)
  --height H      block height above the free face (default 1200)
  --h0/--growth/--hmax  mesh grading (default 4 / 1.15 / 80)
  --freq N        DDFEM coupling and FEM solve every N steps (default 10)
  --applied-stress 0|1  DDFEM APPLIED_STRESS (default 0: the free face carries the applied traction)
  --md-pad        also add the MDFEMPAD coupler (FEM correction on the MD pad atoms)
  --nsteps N      default NSTEPS in run.pbs (default 5000)
  --amel PATH     AMEL with the Akantu plugin
  --env PATH      bash script that sets up the environment of that AMEL
  --queue Q, --walltime W, --ncpus N, --pbs-model M, --pbs-group G
"""
import argparse
import os
import re
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_ddfem_screw_case import graded, write_mesh, EV_A3  # noqa: E402


def sub1(s, pat, rep, what):
    s2, n = re.subn(pat, rep, s, flags=re.M)
    assert n == 1, "%s: %d matches for %r" % (what, n, pat)
    return s2


def mirrored(L, h0, growth, hmax):
    g = graded(L, h0, growth, hmax)
    return np.concatenate([-g[::-1], g[1:]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base")
    ap.add_argument("out")
    ap.add_argument("--zs", type=float, default=-110.0)
    ap.add_argument("--lx", type=float, default=600.0)
    ap.add_argument("--ly", type=float, default=600.0)
    ap.add_argument("--height", type=float, default=1200.0)
    ap.add_argument("--h0", type=float, default=4.0)
    ap.add_argument("--growth", type=float, default=1.15)
    ap.add_argument("--hmax", type=float, default=80.0)
    ap.add_argument("--freq", type=int, default=10)
    ap.add_argument("--nsteps", type=int, default=5000)
    ap.add_argument("--md-pad", action="store_true",
                    help="add the MDFEMPAD coupler (FEM correction displacement on the MD pad atoms)")
    ap.add_argument("--applied-stress", type=int, default=0,
                    help="DDFEM APPLIED_STRESS: 1 = the free face is also free of the applied load "
                         "(with sigma_yz loading and a z face this removes the driving stress); "
                         "default 0 = the face carries the applied traction, only the dislocation "
                         "fields are corrected")
    ap.add_argument("--amel", default=os.environ.get("LM_FEM_AMEL", "AMEL"))
    ap.add_argument("--env", default=os.environ.get("LM_ENV_SCRIPT", ""))
    ap.add_argument("--queue", default="devel")
    ap.add_argument("--walltime", default="2:00:00")
    ap.add_argument("--ncpus", type=int, default=40)
    ap.add_argument("--pbs-model", default=os.environ.get("PBS_MODEL", ""))
    ap.add_argument("--pbs-group", default=os.environ.get("PBS_GROUP", ""))
    a = ap.parse_args()

    base, out = os.path.abspath(a.base), os.path.abspath(a.out)
    os.makedirs(out)
    for d in ("out", "paraview", "dumps/paradis_output/restart", "dxa_points", "snap"):
        os.makedirs(os.path.join(out, d), exist_ok=True)

    lib = open(os.path.join(base, "lib_file.config")).read()
    datafile = re.search(r"^DATAFILE\s+(\S+)", lib, re.M).group(1)
    for fn in ("paradis.ctrl", "lammps.config", "impose_shearstrain.py", datafile):
        shutil.copy(os.path.join(base, fn), out)
    lmp = open(os.path.join(base, "lammps.config")).read()
    atoms = re.search(r"^read_data\s+(\S+)", lmp, re.M).group(1)
    os.symlink(os.path.realpath(os.path.join(base, atoms)), os.path.join(out, atoms))
    os.symlink(os.path.realpath(os.path.join(base, "fmm_tbl")), os.path.join(out, "fmm_tbl"))

    ctrl = open(os.path.join(base, "paradis.ctrl")).read()
    mu = float(re.search(r"shearModulus\s*=\s*([0-9.eE+-]+)", ctrl).group(1))
    nu = float(re.search(r"pois\s*=\s*([0-9.eE+-]+)", ctrl).group(1))
    E = 2 * mu * (1 + nu) / EV_A3
    with open(os.path.join(out, "material.dat"), "w") as f:
        f.write("material elastic [\n\t name = elastic\n\t rho = 1.6465129043044597\n"
                "\t E   = %.12g    # eV/A^3 (= 2 mu (1+nu), mu = %g Pa from paradis.ctrl)\n"
                "\t nu  = %g\n]\n" % (E, mu, nu))

    # mesh: k = 0 face (z = ZS) is the free face, physical name "bottom" in write_mesh;
    # the k = nz-1 face (z = ZS + HEIGHT, "top") is fixed
    xs = mirrored(a.lx, a.h0, a.growth, a.hmax)
    ys = mirrored(a.ly, a.h0, a.growth, a.hmax)
    zs = a.zs + graded(a.height, a.h0, a.growth, a.hmax)
    nnode, nhex = write_mesh(os.path.join(out, "mesh.msh"), xs, ys, zs)
    ztop = a.zs + a.height

    lib = re.sub(r"^# prismatic loop test A[^\n]*", lambda m: m.group(0), lib, count=1, flags=re.M)
    lib = ("# MD-FEM-DD (make_mdfemdd_case.py from %s): free surface z = %g, FEM block x +-%g, "
           "y +-%g, z %g..%g, DDFEM every %d steps\n" % (os.path.basename(base), a.zs, a.lx, a.ly,
                                                       a.zs, ztop, a.freq)) + lib
    lib = sub1(lib, r"^(DD_CODE\s+PARADIS\s+dd)\s*$",
               r"\1\nPROCESSORS\tfe 1\nELAST_CODE \tAKANTU fe\n"
               r"FILTER Ffefixed GEOM INPUT fe GEOMETRY gfefixed BASED_ON_NODES\n"
               r"STIMULATION fefixed BLOCK INPUT Ffefixed DIR 1 1 1 ONESHOT 0", "DD_CODE")
    m = re.search(r"^COUPLING_CODE\s+\S+\s+dd\s+md\s+CADDTEMPLATE[^\n]*\n", lib, re.M)
    assert m, "no CADDTEMPLATE coupler"
    cfreq = "cfreq"
    lib = (lib[:m.end()] +
           "# DD-FEM superposition (free surface: image forces on DD)"
           + (" and FEM correction of the MD pad" if a.md_pad else "") + "\n"
           "COUPLING_CODE sup dd fe DDFEM FREE_SURFACE bottom OUTPUT_PREFIX out/ddfem OUTPUT_FREQ %d "
           "FREQ %d FEEDBACK 1 SURFACE_EXIT 1 APPLIED_STRESS %d\n" % (5 * a.freq, a.freq, a.applied_stress)
           + ("COUPLING_CODE mdfe md fe MDFEMPAD PAD_GEOMETRY pad FREQ %s\n" % cfreq if a.md_pad else "")
           + lib[m.end():])
    lib = sub1(lib, r"^(DUMPER total_dd\s[^\n]*)$",
               r"\1\nDUMPER fepara PARAVIEW INPUT fe DISP PREFIX paraview/ FREQ dfreq", "DUMPER total_dd")
    # Akantu section before the geometry section; geometries appended to it
    i = lib.index("Section Geometries")
    j = lib.rfind("\n", 0, i)
    lib = (lib[:j + 1] +
           "#akantu section (FEM model of the body with the free surface)\n"
           "Section AKANTU:fe MetalUnits\nIS_STATIC\nTOLERANCE 1e-12\nMAX_ITER 1\nSOLVE_FREQ %d\n"
           "DOMAIN_GEOMETRY febox\nMESH_FILENAME mesh.msh\nMATERIAL_FILENAME material.dat\n"
           "TIMESTEP 1\nendSection\n\n" % a.freq + lib[j + 1:])
    k = lib.rindex("endSection")
    lib = (lib[:k] + "#geometry:FEM block (make_mdfemdd_case.py)\n"
           "GEOMETRY febox    CUBE BBOX %g %g %g %g %g %g\n"
           "GEOMETRY gfefixed CUBE BBOX -INF INF -INF INF %g INF\n" % (
               -a.lx, a.lx, -a.ly, a.ly, a.zs, ztop, ztop - 1.0) + lib[k:])
    open(os.path.join(out, "lib_file.config"), "w").write(lib)

    model = (":model=%s" % a.pbs_model) if a.pbs_model else ""
    group = ("#PBS -W group_list=%s\n" % a.pbs_group) if a.pbs_group else ""
    with open(os.path.join(out, "run.pbs"), "w") as f:
        f.write("#!/bin/bash\n#PBS -S /bin/bash\n#PBS -l select=1:ncpus=%d:mpiprocs=%d%s\n%s"
                "#PBS -q %s\n#PBS -N mdfemdd\n#PBS -l walltime=%s\n#PBS -j oe\n"
                "# MD-FEM-DD (make_mdfemdd_case.py). Submit with\n"
                "#   qsub -v LM_FEM_AMEL=...,LM_ENV_SCRIPT=... run.pbs\n"
                "cd $PBS_O_WORKDIR\n"
                "[ -n \"$LM_ENV_SCRIPT\" ] && source \"$LM_ENV_SCRIPT\"\n"
                "AMEL=${LM_FEM_AMEL:-%s}\n"
                "export MDPROC=%d DDPROC=1 OMPI_MCA_btl=^openib OVITO_THREAD_COUNT=1\n"
                "NSTEPS=${NSTEPS:-%d}\n"
                "date > started.txt\n"
                "mpirun -x OVITO_THREAD_COUNT -np %d \"$AMEL\" lib_file.config $NSTEPS > run_$NSTEPS.log 2>&1\n"
                "echo \"exit=$? $(date)\" > finished.txt\n"
                % (a.ncpus, a.ncpus, model, group, a.queue, a.walltime, a.amel, a.ncpus - 2,
                   a.nsteps, a.ncpus))
    with open(os.path.join(out, "case_info.txt"), "w") as f:
        f.write("base %s\nzs %g\nlx %g\nly %g\nheight %g\nfreq %d\nmu %g\nnu %g\nnodes %d\nhex %d\n"
                % (base, a.zs, a.lx, a.ly, a.height, a.freq, mu, nu, nnode, nhex))
    print("%s: FEM block %d nodes, %d hex; free surface z = %g; E = %.6g eV/A^3" % (out, nnode, nhex, a.zs, E))


if __name__ == "__main__":
    main()
