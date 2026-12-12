
import numpy as np

def compute(**kwargs):
    vec = 1e-4*np.copy(kwargs["p0"])**2
    return vec


if __name__ == "__main__":
    a = np.array([[2,2], [3,3]])
    print compute(a,1)
