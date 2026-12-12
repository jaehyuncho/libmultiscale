mpirun -np 1 ../../../clients/AMEL test_2D_KineticEnergy.config $2

#kinetic energy computation analytical equation
#"KE = 0.5*rho*area*vel^2"
rho=3.8328782866680342684;
sqrt3=1.73205080756887729353
sqrt2=1.4142135623730950488
r0=$(echo "4.0320*$sqrt2/2" | bc -l)
r1=$(echo "$r0*$sqrt3" | bc -l)
Lx=$(echo "10*$r0" | bc -l)
Ly=$(echo "10*$r1" | bc -l)
area=$(echo "$Lx*$Ly" | bc -l)
velx=2.0
vely=2.0
unit_conversion=2390.06
keAnalytic=$(echo "0.5*$rho*$area*($velx*$velx+$vely*$vely)" | bc -l)
keElem=$(awk -v unit=$unit_conversion 'FNR == 3 {printf "%.4f", ($4/unit)}' libMS-energy.txt)
keNode=$(awk -v unit=$unit_conversion 'FNR == 3 {printf "%.4f", ($6/unit)}' libMS-energy.txt)

diffe1=$(awk -v a=$keAnalytic -v b=$keElem 'BEGIN{printf "%.4f", (a-b)}')
diffe2=$(awk -v a=$keAnalytic -v b=$keNode 'BEGIN{printf "%.4f", (a-b)}')

echo "1) Actual kinetic energy = " $keAnalytic
echo "2) Kinetic energy based on elements = " $keElem
echo "3) Kinetic energy based on nodes = " $keNode
echo "4) Energy difference (1-2) = " $diffe1
echo "5) Energy difference (1-3) = " $diffe2

reference=0.0406
error=$(awk -v n1=$diffe1 -v ref=$reference  'BEGIN{if(n1-ref>=0) printf "%.4f", (n1-ref); else printf "%.4f", -(n1-ref);}')
flag=$(awk -v err=$error 'BEGIN{if(err <= 1e-3) print 0; else print 1;}')
if [ $flag == "0" ]; then 
    exit 0;
else
    exit 1;
fi

reference=-899.3511
error=$(awk -v n1=$diffe1 -v ref=$reference  'BEGIN{if(n1-ref>=0) printf "%.4f", (n1-ref); else printf "%.4f", -(n1-ref);}')
flag=$(awk -v err=$error 'BEGIN{if(err <= 1e-3) print 0; else print 1;}')
if [ $flag == "0" ]; then 
    exit 0;
else
    exit 1;
fi