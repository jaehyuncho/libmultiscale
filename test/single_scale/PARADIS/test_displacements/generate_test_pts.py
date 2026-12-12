
import numpy as np

def compute(**kwargs):
    pts = np.array([5, 5, 5])
    minCoords = np.array([-1.75e4, -1.75e4, -1.75e4])
    maxCoords = np.array([ 1.75e4,  1.75e4,  1.75e4])

    delta = (maxCoords-minCoords)/(pts-1)
    pos = np.empty((pts[0]*pts[1]*pts[2],3))
    p = 0
    for i in range(pts[0]):
        for j in range(pts[1]):
            for k in range(pts[2]):
                pos[p,:] = minCoords + delta*[i,j,k]
                p = p+1
    return pos


if __name__ == "__main__":
    a = np.array([[2.,3.,9.]])
    print compute(a,1)
