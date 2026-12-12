#!/usr/bin/env python
# -*- coding: utf-8 -*- 
from __future__ import print_function

import os
import sys
import numpy as np

tolerance = 0.0076
def main():
    filename = sys.argv[1]
    if not os.path.isfile(filename):
        print("Output file '{0}' was not found!".format(filename),
              file=sys.stderr)
        sys.exit(-1)
    with open(filename) as fh:
        lines = [line.strip() for line in fh]
        step_str, entry_str, f_x_str, f_y_str, f_z_str = lines[1].split()
        force = np.array([float(f_x_str), float(f_y_str), float(f_z_str)])
        norm = np.sqrt((force**2).sum())
        print("force = {0}".format(force))
        print("Norm of total force : |F| = {0} eV/Å".format(norm))
        if norm > tolerance:
            print("residual force too big: |F| = {0} eV/Å".format(norm),
              file=sys.stderr)
            sys.exit(-2)
        sys.exit(0)

if __name__ == "__main__":
    main()
