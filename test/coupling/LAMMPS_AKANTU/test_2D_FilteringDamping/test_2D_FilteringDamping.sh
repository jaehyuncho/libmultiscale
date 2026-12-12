mpirun -np 1 ../../../clients/AMEL test.config 202

diff <(head -3 referenceData.txt) <(head -3 friction-restitution-coupling0.txt)