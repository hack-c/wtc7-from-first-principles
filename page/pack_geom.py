"""python3 pack_geom.py OUT.json     the building's shape, for the page"""
import numpy as np,json,sys,os
from pack_run import HERE, z64,X as XA,S_
p=np.load('data/prep.npz',allow_pickle=True);m=np.load('data/mesh0.npz',allow_pickle=True);X=p['X'];em=p['em'];role=p['role'];sec=p['secs'][p['es']]
o=X.mean(0);c=np.array([53.6,113.4,0]);P=np.round((XA-c)*100).astype('i2')  # cm
kind=np.where(role!=1,np.where(p['per'][em[:,0]],1,0),np.where(p['perim'],2,3)).astype('u1')
size=np.clip(np.stack([np.where(sec[:,6]>0,sec[:,6],.35),np.where(sec[:,7]>0,sec[:,7],.3)],1)*100,8,120).astype('u1')
mp=np.arange(len(XA));mp[S_]=len(X)+np.arange(len(S_));tr=mp[p['tri']].astype('u2')
# facade panels: perimeter column segments paired with the neighbour reached by a spandrel at both levels
per=[(a,b) for (a,b),r,q in zip(em,role,kind) if q==1];up={}
for a,b in per:
    if X[a,2]>X[b,2]:a,b=b,a
    up[a]=b
adj={}
for (a,b),q in zip(em,kind):
    if q==2: adj.setdefault(a,[]).append(b);adj.setdefault(b,[]).append(a)
def nxt(n): # walk along spandrel to neighbouring columns
    r=[]
    for s in adj.get(n,[]):
        pr,cu=n,s
        for _ in range(6):
            if cu in up or cu in set_top: r.append(cu);break
            f=[k for k in adj.get(cu,[]) if k!=pr]
            if not f:break
            pr,cu=cu,f[0]
    return r
set_top=set(up.values());quads=[];
for a in up:
    for b in nxt(a):
        if b>a and b in up:
            ta,tb=up[a],up[b]
            if abs(X[ta,2]-X[tb,2])<.6 and abs(X[a,2]-X[b,2])<.6: quads.append((a,b,tb,ta))
print('facade panels',len(quads))
g=dict(n=len(XA),ne=len(em),P=z64(P),em=z64(em.astype('u2')),kind=z64(kind),size=z64(size),tris=z64(tr),nt=len(tr),quads=z64(np.array(quads,'u2')),nq=len(quads),planes=[round(float(z),2) for z in p['planes']])
s=json.dumps(g);open(os.path.join(HERE,sys.argv[1]),'w').write(s);print(round(len(s)/1e6,2),'MB')
