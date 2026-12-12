#!/usr/bin/env bash

rm paraview-VTUs/paraview_pvf0000.proc0000.vtu
touch paraview-VTUs/paraview_pvf0000.proc0000.vtu
echo "nothing happened" >> paraview-VTUs/paraview_pvf0000.proc0000.vtu

EXECUTABLE=../../../clients/AMEL

$EXECUTABLE test_PLUGIN.conf 10

if [ $? != 0 ]
then
    echo "Execution of libmultiscale failed"
    exit -1
fi

REFERENCE_CHECKSUM="d1573ba9f4366953754dd4dec47b74cf  paraview-VTUs/paraview_pvf0000.proc0000.vtu"
REFERENCE_CHECKSUM1="ffeffa74dcbdae2aca7cb3361d00e635  paraview-VTUs/paraview_pvf0001.proc0000.vtu"


if [ "$(md5sum paraview-VTUs/paraview_pvf0000.proc0000.vtu)" != "$REFERENCE_CHECKSUM" ];
then
    echo "FAILED! File0 has different md5sums:"
    echo "checksum  = $(md5sum paraview-VTUs/paraview_pvf0000.proc0000.vtu)"
    echo "reference = $REFERENCE_CHECKSUM"
    exit -1
fi

if [ "$(md5sum paraview-VTUs/paraview_pvf0001.proc0000.vtu)" != "$REFERENCE_CHECKSUM1" ];
then
    echo "FAILED! File1 ha different md5sums:"
    echo "checksum  = $(md5sum paraview-VTUs/paraview_pvf0001.proc0000.vtu)"
    echo "reference = $REFERENCE_CHECKSUM1"
    exit -1
fi
