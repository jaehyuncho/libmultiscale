#!/usr/bin/env python3
"""Make a DD-FEM superposition validation case: a straight screw dislocation
parallel to the free surface of an elastic block (stage 2a, static).

Geometry (coordinates in the DD/LM length unit, normally Angstrom):
  FEM block  x in [-LX, LX], y in [-LY, LY], z in [-H, 0]; top face z = 0 is the
             free surface ("top"), bottom face z = -H is fixed ("bottom").
  DD line    screw along x at (y, z) = (0, -d), b = (B, 0, 0), extended far
             beyond the block (x = +-XDD) so it is effectively infinite inside;
             all DD nodes pinned (nothing moves in stage 2a).

Analytic check: the FEM correction stress equals the field of the image screw
(-b) at (0, +d): at the dislocation sigma_xy^ = mu b / (4 pi d), so the image
force per length is mu b^2 / (4 pi d) toward the surface.

Mesh: hexahedra, graded in y and z (fine near y = 0 and z = 0), uniform in x;
written as gmsh 2.1 ASCII with physical names top (2D), bottom (2D), body (3D).

Usage:
  python3 make_ddfem_screw_case.py OUT_DIR --depth D [--h0 4] [--growth 1.15]
        [--lx 800] [--ly 800] [--height 800] [--nx 40] [--mob MOBFILE]
"""
import argparse
import math
import os

import numpy as np

MU = 48.779e9      # ParaDiS shear modulus of the CADD Al cases (Pa)
NU = 0.31
EV_A3 = 1.602176634e11  # Pa per eV/A^3


def graded(length, h0, growth, hmax):
    """Coordinates 0 .. length, first spacing h0, growing by 'growth' up to hmax."""
    xs, x, h = [0.0], 0.0, h0
    while x + h < length - 1e-9:
        x += h
        xs.append(x)
        h = min(h * growth, hmax)
    if length - xs[-1] < 0.3 * h and len(xs) > 1:
        xs[-1] = length
    else:
        xs.append(length)
    return np.array(xs)


def write_mesh(path, xs, ys, zs):
    nx, ny, nz = len(xs), len(ys), len(zs)

    def nid(i, j, k):
        return 1 + i + nx * (j + ny * k)

    lines = ["$MeshFormat", "2.1 0 8", "$EndMeshFormat",
             "$PhysicalNames", "3", '2 1 "top"', '2 2 "bottom"', '3 3 "body"',
             "$EndPhysicalNames", "$Nodes", str(nx * ny * nz)]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                lines.append("%d %.10g %.10g %.10g" % (nid(i, j, k), xs[i], ys[j], zs[k]))
    lines.append("$EndNodes")
    elems = []
    ktop, kbot = nz - 1, 0
    for j in range(ny - 1):
        for i in range(nx - 1):
            # top face, outward normal +z: counter-clockwise seen from above
            elems.append((3, 1, [nid(i, j, ktop), nid(i + 1, j, ktop),
                                 nid(i + 1, j + 1, ktop), nid(i, j + 1, ktop)]))
    for j in range(ny - 1):
        for i in range(nx - 1):
            # bottom face, outward normal -z
            elems.append((3, 2, [nid(i, j, kbot), nid(i, j + 1, kbot),
                                 nid(i + 1, j + 1, kbot), nid(i + 1, j, kbot)]))
    for k in range(nz - 1):
        for j in range(ny - 1):
            for i in range(nx - 1):
                elems.append((5, 3, [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k),
                                     nid(i, j + 1, k), nid(i, j, k + 1), nid(i + 1, j, k + 1),
                                     nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]))
    lines += ["$Elements", str(len(elems))]
    for e, (typ, phys, nodes) in enumerate(elems, 1):
        lines.append("%d %d 2 %d %d %s" % (e, typ, phys, phys, " ".join(map(str, nodes))))
    lines.append("$EndElements")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    nhex = (nx - 1) * (ny - 1) * (nz - 1)
    return nx * ny * nz, nhex


def write_paradis_data(path, depth, xdd, nseg, b, box, free=False):
    xs = np.linspace(-xdd, xdd, nseg + 1)
    n = len(xs)
    out = ["dataFileVersion =   4", "numFileSegments =   1",
           "minCoordinates = [", "  %g" % -box, "  %g" % -box, "  %g" % -box, "  ]",
           "maxCoordinates = [", "  %g" % box, "  %g" % box, "  %g" % box, "  ]",
           "nodeCount = %d" % n, "dataDecompType =   1",
           "dataDecompGeometry = [", "  1", "  1", "  1", "  ]",
           "domainDecomposition = ", " %g" % -box, "   %g" % -box, "     %g" % -box,
           "     %g" % box, "   %g" % box, " %g" % box, "nodalData = "]
    # glide plane normal (0,1,0): plane contains the line (x) and the surface normal (z)
    for i, x in enumerate(xs):
        nbrs = []
        if i > 0:
            nbrs.append((i - 1, -b))
        if i < n - 1:
            nbrs.append((i + 1, b))
        pinned = (not free) or i == 0 or i == n - 1
        out.append("\t 0,%d %.10f %.10f %.10f %d %d" % (i, x, 0.0, -depth, len(nbrs), 7 if pinned else 0))
        for j, bb in nbrs:
            out.append("\t\t 0,%d %.10f 0.0 0.0" % (j, bb))
            out.append("\t\t\t 0.0000000000 1.0000000000 0.0000000000")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")
    return n


PARADIS_CTRL = """dirname =   "dumps/paradis_output"
numXdoms = 1
numYdoms = 1
numZdoms = 1
numXcells = 4
numYcells = 4
numZcells = 4
xBoundType = 1
yBoundType = 1
zBoundType = 1
xBoundMin =-{box}
xBoundMax = {box}
yBoundMin =-{box}
yBoundMax = {box}
zBoundMin =-{box}
zBoundMax = {box}
fmEnabled = 1
fmMPOrder  = 4
fmTaylorOrder = 2
fmCorrectionTbl = {fmtbl}
maxstep =   100
maxDT = {maxdt}
remeshRule =   2
minSeg = {minseg}
maxSeg = {maxseg}
DLBfreq = 300
timestepIntegrator = "trapezoidtimestep"
MobScrew = {mob_lin}
MobEdge =  {mob_lin}
MobClimb = 0.0
mobilityLaw =   "FCC_0"
mobilityFile = {mobfile}
enforceGlidePlanes = 1.0
enableCrossSlip = 0.0
burgMag =   2.85105454174e-10
elasticinteraction=1
rtol = 0.5
rc = 1.0
shearModulus = {mu}
pois = {nu}
loadType =   0
appliedStress = [
0.0
0.0
0.0
0.0
0.0
{sxy}
]
savecn =   0
savecnfreq = 10000
saveprop =  0
savepropfreq = 10000
"""

LIB_FILE = """# DD-FEM superposition, stage 2a (make_ddfem_screw_case.py): screw dislocation
# along x at depth d = {depth} below the free surface z = 0 of an elastic block
Section MultiScale MetalUnits
DIMENSION 3
UNITCODE MetalUnits
COM DISTRIBUTED

INCLUDE lib_file.config Geometries

PROCESSORS dd $DDPROC
DD_CODE PARADIS dd
PROCESSORS fe 1
ELAST_CODE AKANTU fe

FILTER bottom GEOM INPUT fe GEOMETRY gbottom BASED_ON_NODES
STIMULATION fixbottom BLOCK INPUT bottom DIR 1 1 1 ONESHOT 0

COUPLING_CODE sup dd fe DDFEM FREE_SURFACE top PROBE_FILE probes.txt OUTPUT_PREFIX out/ddfem OUTPUT_FREQ {ofreq} FEEDBACK {feedback} SURFACE_EXIT {sexit} APPLIED_STRESS {appst}

DUMPER fepara PARAVIEW INPUT fe DISP PREFIX paraview/ FREQ {ofreq}
endSection

Section Geometries MetalUnits
LET INF = 1e30
GEOMETRY gbottom CUBE BBOX -INF INF -INF INF {zb0} {zb1}
GEOMETRY febox CUBE BBOX {xlo} {xhi} {ylo} {yhi} {zlo} 0
GEOMETRY ddtot CUBE BBOX -{box} {box} -{box} {box} -{box} {box}
endSection

Section AKANTU:fe MetalUnits
IS_STATIC
TOLERANCE {fem_tol}
MAX_ITER 1
DOMAIN_GEOMETRY febox
MESH_FILENAME mesh.msh
MATERIAL_FILENAME material.dat
TIMESTEP 1
endSection

Section PARADIS:dd MetalUnits
NUMDLBSTEPS 0
CONTROLFILE paradis.ctrl
DATAFILE screw.data
MOBILITYFILE {mob}
TIMESTEP {dt}
DOMAIN_GEOMETRY ddtot
BOUNDARY
endSection
"""

MATERIAL = """material elastic [
	 name = elastic_al
	 rho = 1.6465129043044597
	 E   = {E:.12g}    # eV/A^3 (= 2 mu (1+nu) with mu = {mu:g} Pa)
	 nu  = {nu}
]
"""

PBS = """#!/bin/bash
#PBS -S /bin/bash
#PBS -l select=1:ncpus={ncpus}:mpiprocs={ncpus}{model}
{group}#PBS -q {queue}
#PBS -N ddfem_d{depth:g}
#PBS -l walltime={walltime}
#PBS -j oe
# DD-FEM stage 2a: 1 DD rank + 1 FEM rank.
# Submit with: qsub -v LM_FEM_AMEL=/path/to/AMEL,LM_ENV_SCRIPT=/path/to/env.sh run.pbs
cd $PBS_O_WORKDIR
[ -n "$LM_ENV_SCRIPT" ] && source "$LM_ENV_SCRIPT"
export DDPROC=1
export OMPI_MCA_btl="^openib"
NSTEPS=${{NSTEPS:-{nsteps}}}
date > started.txt
mpirun -np 2 "$LM_FEM_AMEL" lib_file.config $NSTEPS > run_$NSTEPS.log 2>&1
echo "exit=$? $(date)" > finished.txt
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--depth", type=float, required=True)
    ap.add_argument("--h0", type=float, default=4.0, help="element size at y=0 and z=0")
    ap.add_argument("--growth", type=float, default=1.15)
    ap.add_argument("--hmax", type=float, default=80.0)
    ap.add_argument("--lx", type=float, default=800.0)
    ap.add_argument("--ly", type=float, default=800.0)
    ap.add_argument("--height", type=float, default=800.0)
    ap.add_argument("--nx", type=int, default=40)
    ap.add_argument("--b", type=float, default=1.0, help="Burgers vector length (DD length unit)")
    ap.add_argument("--xdd", type=float, default=4500.0, help="DD line half length")
    ap.add_argument("--box", type=float, default=5000.0, help="ParaDiS box half size")
    ap.add_argument("--nseg", type=int, default=36)
    ap.add_argument("--mob", default="../mobility_law/al_ercolessi/mobility_Ercolessi.mob")
    ap.add_argument("--fmm-table", default="fmm_tbl/fmCorrTbl42_10000b.tbl.ercolessi",
                    help="ParaDiS FMM correction table (free boundaries need FMM); must match box, mu, nu")
    ap.add_argument("--free", action="store_true",
                    help="DD line free to glide (only its two end nodes pinned); default all pinned")
    ap.add_argument("--mobility-linear", type=float, default=0.0,
                    help="constant mobility (1/(Pa s)) with FCC_0 and mobilityFile = 0; default: tables (--mob)")
    ap.add_argument("--dt", type=float, default=1e-7, help="LM/ParaDiS TIMESTEP (ParaDiS timeMax per LM step)")
    ap.add_argument("--maxdt", type=float, default=1e-7, help="ParaDiS maxDT")
    ap.add_argument("--nsteps", type=int, default=3, help="default NSTEPS in run.pbs")
    ap.add_argument("--output-freq", type=int, default=1)
    ap.add_argument("--feedback", type=int, default=1, help="DDFEM FEEDBACK (1: sigma^ added to DD forces)")
    ap.add_argument("--surface-exit", type=int, default=1,
                    help="DDFEM SURFACE_EXIT (1: dislocations are cut at the free surface)")
    ap.add_argument("--fem-tolerance", type=float, default=1e-12,
                    help="Akantu static TOLERANCE; small so the FEM is re-solved every step "
                         "(the default 1e-3 skips solves while the traction changes slowly)")
    ap.add_argument("--applied-tau", type=float, default=0.0,
                    help="ParaDiS applied sigma_xy resolved on the screw (Pa); > 0 pushes it toward the "
                         "surface. It loads neither the free face z = 0 nor the glide plane normal")
    ap.add_argument("--applied-stress", type=int, default=0, help="DDFEM APPLIED_STRESS (default 0)")
    ap.add_argument("--queue", default="devel")
    ap.add_argument("--walltime", default="0:20:00")
    ap.add_argument("--ncpus", type=int, default=40)
    ap.add_argument("--pbs-model", default=os.environ.get("PBS_MODEL", ""))
    ap.add_argument("--pbs-group", default=os.environ.get("PBS_GROUP", ""))
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    for sub in ("out", "paraview", "dumps"):
        os.makedirs(os.path.join(a.out, sub), exist_ok=True)

    yh = graded(a.ly, a.h0, a.growth, a.hmax)
    ys = np.concatenate([-yh[::-1], yh[1:]])
    zs = -graded(a.height, a.h0, a.growth, a.hmax)[::-1]
    xs = np.linspace(-a.lx, a.lx, a.nx + 1)
    nnode, nhex = write_mesh(os.path.join(a.out, "mesh.msh"), xs, ys, zs)

    seg = 2 * a.xdd / a.nseg
    nddn = write_paradis_data(os.path.join(a.out, "screw.data"), a.depth, a.xdd, a.nseg, a.b, a.box,
                              free=a.free)
    with open(os.path.join(a.out, "paradis.ctrl"), "w") as f:
        f.write(PARADIS_CTRL.format(box=a.box, minseg=0.4 * seg, maxseg=1.5 * seg, mu=MU, nu=NU,
                                    fmtbl=a.fmm_table, maxdt=a.maxdt,
                                    mob_lin=a.mobility_linear if a.mobility_linear else 0.0,
                                    mobfile=0 if a.mobility_linear else 1,
                                    # line along +x with b = +b x: PK force f_z = -b sigma_xy per length,
                                    # so sigma_xy = -tau sign(b) pushes the screw up toward the surface
                                    sxy=-a.applied_tau * math.copysign(1.0, a.b)))

    E = 2 * MU * (1 + NU) / EV_A3
    with open(os.path.join(a.out, "material.dat"), "w") as f:
        f.write(MATERIAL.format(E=E, mu=MU, nu=NU))

    dz = zs[1] - zs[0]
    with open(os.path.join(a.out, "lib_file.config"), "w") as f:
        f.write(LIB_FILE.format(depth=a.depth, zb0=-a.height - 0.1 * dz, zb1=-a.height + 0.1 * dz,
                                xlo=-a.lx, xhi=a.lx, ylo=-a.ly, yhi=a.ly, zlo=-a.height,
                                box=a.box, mob=a.mob, dt=a.dt, ofreq=a.output_freq,
                                feedback=a.feedback, fem_tol=a.fem_tolerance,
                                sexit=a.surface_exit, appst=a.applied_stress))

    # probes: vertical line above/below the dislocation, horizontal line at its depth,
    # and a line just below the surface; all at x = 0 (mid-length)
    probes = []
    for z in np.linspace(-min(a.height * 0.9, 6 * a.depth), -0.5, 121):
        probes.append((0.0, 0.0, z))
    for y in np.linspace(-6 * a.depth, 6 * a.depth, 121):
        probes.append((0.0, y, -a.depth))
    for y in np.linspace(-6 * a.depth, 6 * a.depth, 121):
        probes.append((0.0, y, -0.5))
    with open(os.path.join(a.out, "probes.txt"), "w") as f:
        f.write("# x y z (lines: vertical x=y=0; horizontal z=-d; horizontal z=-0.5)\n")
        for p in probes:
            f.write("%.6f %.6f %.6f\n" % p)

    with open(os.path.join(a.out, "run.pbs"), "w") as f:
        f.write(PBS.format(depth=a.depth, queue=a.queue, walltime=a.walltime, ncpus=a.ncpus,
                           nsteps=a.nsteps,
                           model=(":model=" + a.pbs_model) if a.pbs_model else "",
                           group=("#PBS -W group_list=%s\n" % a.pbs_group) if a.pbs_group else ""))

    with open(os.path.join(a.out, "case_info.txt"), "w") as f:
        f.write("depth %g\nb %g\nmu %g\nnu %g\nlx %g\nly %g\nheight %g\nh0 %g\ngrowth %g\n"
                "nodes %d\nhex %d\ndd_nodes %d\nmobility_linear %g\nfree %d\nxdd %g\napplied_tau %g\n"
                % (a.depth, a.b, MU, NU, a.lx, a.ly, a.height, a.h0, a.growth, nnode, nhex, nddn,
                   a.mobility_linear, int(a.free), a.xdd, a.applied_tau))
    print("%s: mesh %d nodes, %d hex (%d x %d x %d); DD line %d nodes; image stress at the line "
          "mu b/(4 pi d) = %.4g Pa" % (a.out, nnode, nhex, len(xs) - 1, len(ys) - 1, len(zs) - 1,
                                      nddn, MU * a.b / (4 * math.pi * a.depth)))


if __name__ == "__main__":
    main()
