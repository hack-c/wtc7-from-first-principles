"""Observation-anchored travelling fires . Gives the hour the fire reaches each point; fire_case.py turns that into temperatures.
Hours are local time (EDT) on 11 Sep 2001. Anchors flagged 1 are photographed/witnessed positions in NCSTAR 1-9 ch.5
(NIST NCSTAR 1-9 chapter 5); flagged 0 are assumed links between them, and are what the scenario jitter varies."""
import numpy as np
A={7:[(15,98,12.25,0),(9,118,12.9,0),(40,134,14.95,1),(62,134,15.21,1),(85,130,16.1,0),(98,120,16.6,0)],
 8:[(57,93,12.7,0),(25,130,15.3,0),(51,133,15.68,1),(65,133,15.73,1),(91,133,15.92,1),(100,118,16.0,1),(94,100,16.8,0)],
 9:[(20,110,15.6,0),(29,133,16.0,1),(55,133,16.17,1),(78,133,16.33,1),(95,120,17.0,0)],
 11:[(60,93,13.0,0),(95,97,13.9,1),(100,118,15.2,0),(95,132,16.0,0),(80,133,16.6,1),(57,133,17.1,0)],
 12:[(60,93,12.5,0),(95,100,14.1,1),(97,110,14.19,1),(100,125,14.6,0),(84,133,14.95,1),(60,133,15.5,0),(30,133,16.2,0)],
 13:[(95,100,14.5,0),(100,125,14.9,0),(78,133,15.68,1),(55,133,16.4,0),(23.5,133,17.0,1)]}
T0,T1=12.,19.;DT=10. # table spacing, minutes
def arrival(fl,x,y,jit,rng):
    a=np.array(A[fl]);t=a[:,2]+np.where(a[:,3]==1,.05,1)*rng.normal(0,jit,len(a))
    d=np.hypot(x[:,None]-a[:,0],y[:,None]-a[:,1])+2;w=d**-3;ta=(w*t).sum(1)/w.sum(1)
    for _ in range(6):
        k=rng.normal(0,2*np.pi/30,2);ta=ta+jit*.35*np.cos(k[0]*x+k[1]*y+rng.uniform(0,6.28))
    return ta
