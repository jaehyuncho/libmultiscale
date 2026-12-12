NPROC=1 ./TEST_MIGRATION dense-crystal.config
if [$? -ne 0 ]
then
    exit $?
fi
NPROC=2 mpirun -np 2 ./TEST_MIGRATION dense-crystal.config
if [$? -ne 0 ]
then
    exit $?
fi
NPROC=4 mpirun -np 4 ./TEST_MIGRATION dense-crystal.config
if [$? -ne 0 ]
then
    exit $?
fi
NPROC=6 mpirun -np 6 ./TEST_MIGRATION dense-crystal.config
if [$? -ne 0 ]
then
    exit $?
fi
NPROC=8 mpirun -np 8 ./TEST_MIGRATION dense-crystal.config
if [$? -ne 0 ]
then
    exit $?
fi