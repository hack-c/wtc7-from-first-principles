import numpy as np,sys,glob,os
print('case | peak girder bf C | at first 20 mm drop of C79 end: fire, Tg, west mm, away-from-column mm | drop at C44 fire | girder sag cm at that time')
for n in sys.argv[1:]:
    z=np.load(f'r/{n}.npz');L=[q.split(',') for q in open(f'r/{n}.j.csv')];w=5+3*len(z['box'])+19;j=np.array([[float(v) for v in q] for q in L if len(q)==w and q[-1].strip()]);u,nr=z['u'],z['nrm'];c=5+3*len(z['box'])
    d=lambda m:j[:,c+3*m:c+3*m+3];d9=-1e3*d(0)[:,2];d4=-1e3*d(3)[:,2];tg=j[:,2:5:2].max(1)
    k=np.where(d9>20)[0];k4=np.where(d4>20)[0];hold=d9.max()<20
    west=1e3*(d(0)[:,:2]@nr);aw=1e3*(d(0)[:,:2]@u);aw4=-1e3*(d(3)[:,:2]@u);sg=''
    f=f'r/{n}.shell.bin'
    if os.path.getsize(f)>0 and not os.path.islink(f):
        N=len(z['X']);F=np.memmap(f,np.dtype([('h','f4',4),('u','f4',(N,3))]),'r');fm=j[k[0],1] if len(k) else 1e9;q=[i for i in range(len(F)) if F['h'][i,1]<=fm];sg=round(-100*min(F['u'][i][z['sB']:,2].min() for i in q[-3:]))
    if len(k): i=k[0];print(f'{n:14s} LOST {tg.max():5.0f} | {j[i,1]:5.0f} {tg[i]:4.0f} west {west[i]:5.0f} away {aw[i]:5.0f} | maxwest before {west[:i+1].max():4.0f} | C44 {j[k4[0],1] if len(k4) else 0:5.0f} away {aw4[k4[0]] if len(k4) else 0:4.0f}| sag {sg}')
    else: print(f'{n:14s} HELD {tg.max():5.0f} | max west {west.max():4.0f} east {-west.min():4.0f} away {aw.max():4.0f} | C44 {j[k4[0],1] if len(k4) else 0:5.0f} | fire {j[-1,1]:.0f} sag {sg}')
