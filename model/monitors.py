"""The eleven roof points whose movement every run records."""
import numpy as np
p=np.load('data/prep.npz');X=p['X'];isc=p['isc']
cols={'C79':(83.836,121.51),'C80':(81.6,111.4),'C81':(79.9,103.2),'C76':(70.4,118.8),'C58':(29.3,118.8),'C61':(29.3,109.6),'NW':(4.5,134.7),'N50':(51.4,134.8),'NE':(103.1,134.6),'S':(51.5,92.0),'SE':(94.0,92.4)}
def at(xy,z):
    s=np.where(isc&(abs(X[:,2]-z)<.5))[0];return s[np.argmin(np.hypot(X[s,0]-xy[0],X[s,1]-xy[1]))]
mon=[at(v,142.34) for v in cols.values()]
