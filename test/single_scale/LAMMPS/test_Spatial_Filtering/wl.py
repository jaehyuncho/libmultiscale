
import numpy as np

def compute(**kwargs):
    vec = np.copy(kwargs["amplitudeMax"])
    ts = kwargs["step"]
    LX = kwargs["LX"]
    LY = kwargs["LY"]
    print "AAAAAA"
    print vec
    wlx = LX/(2.*(ts+1))
    wly = LY/(2.*(ts+1))
    wl_sq = 1./np.sqrt((1./wlx)**2+(1./wly)**2)
    vec.resize(vec.shape[0],vec.shape[1]+1)
    vec[:,vec.shape[1]-1] = wl_sq*np.ones(vec.shape[0])
    return vec
    
