import numpy as np

def compute(**kwargs):
    pts = 5

    b = np.empty((pts-1,3))
    for i in range(pts-1):
        b[i,0] = 1.
        b[i,1] = 0.
        b[i,2] = 0.

    return b


