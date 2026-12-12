mpirun -np 1 ../../../clients/AMEL test_2D_DumperRestart.config $1
mpirun -np 1 ../../../clients/AMEL test_2D_RestartFile.config $2

diff dumperRESTART_restart-0000.xml.gz dumperRESTART2_restart-0000.xml.gz