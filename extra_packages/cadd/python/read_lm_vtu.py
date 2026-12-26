#!/usr/bin/env python
"""Minimal reader for LM PARAVIEW dumper VTUs (inline base64 binary, no vtk/meshio needed)."""
import base64, re, struct, sys
import numpy as np

def read_vtu(fname):
    """Return dict: 'points' (N,3), and each named DataArray as an array (N,ncomp)."""
    txt = open(fname, "rb").read().decode("latin-1")
    out = {}
    for m in re.finditer(r"<DataArray([^>]*)>\s*([^<]*)</DataArray>", txt):
        attr, data = m.group(1), m.group(2).strip()
        typ = re.search(r'type\s*=\s*"(\w+)"', attr).group(1)
        nm = re.search(r'Name\s*=\s*"([^"]*)"', attr)
        nc = re.search(r'NumberOfComponents\s*=\s*"(\d+)"', attr)
        nc = int(nc.group(1)) if nc else 1
        raw = base64.b64decode(data)
        dt = {"Float64": "<f8", "Float32": "<f4", "Int32": "<i4", "UInt32": "<u4", "Int64": "<i8"}[typ]
        nbytes = struct.unpack("<I", raw[:4])[0]       # VTK binary header: UInt32 byte count
        arr = np.frombuffer(raw[4:4 + nbytes], dtype=dt)
        if nc > 1:
            arr = arr.reshape(-1, nc)
        out[nm.group(1) if nm else "points"] = arr
    return out

if __name__ == "__main__":
    d = read_vtu(sys.argv[1])
    for k, v in d.items():
        print(k, v.shape, v.min(axis=0) if v.ndim > 1 else v.min(), v.max(axis=0) if v.ndim > 1 else v.max())
