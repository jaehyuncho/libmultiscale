#!/usr/bin/env sh

# strain computed as follows:
# in doubt check that this value still corresponds to the value in
# anisotropic_mendelev_aluminum.dat of test_pbc_aluminum of single_scale/AKANTU/
# the C66 component of the stiffness tensor is 
export C66=0.169372865037
export STRESS=624.15096e-6 # 100 MPa in eV/Å^3
export NPROC=7


mkdir -p output
# run the sim
mpirun -np $NPROC ../../../clients/AMEL $1 101


if [ $? != 0 ]
then
    echo "Libmultiscale failed"
    exit -1
else
    echo "Libmultiscale successful"
fi


python check_output.py output/upper_traction_prestep3.txt


if [ $? != 0 ]
then
    echo "Evaluation of results failed"
    exit -2
else
    echo "Evaluation of results successful"
fi
