#!/usr/bin/env bash

mkdir -p dumps
rm dumps/pv_dd-VTUs/pv_dd_pvf0001.proc0000.vtu
rm dumps/disp-VTUs/disp_pvf0001.proc0000.vtu
touch dumps/pv_dd-VTUs/pv_dd_pvf0001.proc0000.vtu
touch dumps/disp-VTUs/disp_pvf0001.proc0000.vtu
echo "nothing happened" >> dumps/pv_dd-VTUs/pv_dd_pvf0001.proc0000.vtu
echo "nothing happened" >> dumps/disp-VTUs/disp_pvf0001.proc0000.vtu

EXECUTABLE=../../../clients/AMEL

$EXECUTABLE test_displacements.conf 10

if [ $? != 0 ]
then
    echo "Execution of libmultiscale failed"
    exit -1
fi

REFERENCE_CHECKSUM0="6d5a14996088f1f2634168216b019ed7  dumps/pv_dd-VTUs/pv_dd_pvf0001.proc0000.vtu"
REFERENCE_CHECKSUM1="d34234758e1e41965136c0a211ed522b  dumps/disp-VTUs/disp_pvf0001.proc0000.vtu"

if [ "$(md5sum dumps/pv_dd-VTUs/pv_dd_pvf0001.proc0000.vtu)" != "$REFERENCE_CHECKSUM0" ];
then
    echo "FAILED! File0 has different md5sums:"
    echo "checksum  = $(md5sum dumps/pv_dd-VTUs/pv_dd_pvf0001.proc0000.vtu)"
    echo "reference = $REFERENCE_CHECKSUM0"
    exit -1
fi

if [ "$(md5sum dumps/disp-VTUs/disp_pvf0001.proc0000.vtu)" != "$REFERENCE_CHECKSUM1" ];
then
    echo "FAILED! File1 has different md5sums:"
    echo "checksum  = $(md5sum dumps/disp-VTUs/disp_pvf0001.proc0000.vtu)"
    echo "reference = $REFERENCE_CHECKSUM1"
    exit -1
fi
