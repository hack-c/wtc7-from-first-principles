"""python3 pack_meridian.py GEOM.json RUN.json     One Meridian Plaza, run meridian-19 (recorded)"""
import numpy as np,json,sys,os
from pack_run import HERE,z64
sys.path.insert(0,'.');import meridian as omp2
n='meridian-19';e=dict(omp2.ens()['O19']);m=dict(np.load(f"data/{e['mesh']}.npz",allow_pickle=True));X=m['X'];S_=m['S'];XA=np.vstack([X,X[S_]]);em=m['em'];kind=m['kind'].astype(str);sec=omp2.secs[m['es']];NM=len(XA);NE=len(em)
print({k:int((kind==k).sum()) for k in set(kind)},set(m['role']))
c=np.array([X[:,0].mean(),X[:,1].mean(),37.]);c[0]=(X[:,0].min()+X[:,0].max())/2;c[1]=(X[:,1].min()+X[:,1].max())/2;P=np.round((XA-c)*100).astype('i2')
per=(abs(P[em[:,0],0])>P[:,0].max()-60)|(abs(P[em[:,0],1])>P[:,1].max()-60);col=m['role']!=1
K=np.where(col,np.where(per,1,0),np.where(np.isin(kind,('spandrel','endframe')),2,3)).astype('u1')
size=np.clip(np.stack([np.where(sec[:,6]>0,sec[:,6],.35),np.where(sec[:,7]>0,sec[:,7],.3)],1)*100,8,120).astype('u1')
mp=np.arange(NM);mp[S_]=len(X)+np.arange(len(S_));tr=mp[m['tri']].astype('u2')
key={};
for i,(q,f) in enumerate(zip(np.round(X[:,:2],2),m['fl'])): key[(q[0],q[1],int(f))]=i
qd=[]
for (a,b),k in zip(em,kind):
    if k in('spandrel','endframe'):
        f=int(m['fl'][a]);g=[key.get((round(X[i,0],2),round(X[i,1],2),f-1)) for i in(a,b)]
        if None not in g and g[0]!=g[1]: qd.append((g[0],g[1],b,a))
g=dict(n=NM,ne=NE,P=z64(P),em=z64(em.astype('u2')),kind=z64(K),size=z64(size),tris=z64(tr),nt=len(tr),quads=z64(np.array(qd,'u2')),nq=len(qd))
json.dump(g,open(os.path.join(HERE,sys.argv[1]),'w'));print('geom',len(json.dumps(g))/1e6,'quads',len(qd),'z',P[:,2].min(),P[:,2].max(),'x',P[:,0].max(),P[:,1].max())
F=np.memmap(f'runs/{n}.frames.bin',np.dtype([('h','f4',4),('d','i2',3*NM),('e','u1',NE)]),'r');h=np.array(F['h']);ph=h[:,2];ref=max(0,np.argmax(ph>0)-1);print(len(F),h[-1],'phases',set(ph))
raw=open(f'runs/{n}.case','rb').read();q=np.frombuffer(raw[224:248],'i4');o=248;he=np.frombuffer(raw[o:o+4*q[1]],'i4');o+=4*(q[1]+q[2]+q[3]+q[4]);TE=np.frombuffer(raw[o:o+16*q[0]*q[1]],'f4').reshape(q[0],q[1],4)[:,:,0]
print('heated framing floors',sorted(set(m['fl'][em[he,0]])),'peak',TE.max())
idx=sorted({ref+int(j) for j in np.linspace(0,len(h)-1-ref,60)});Q=2
D=np.round((np.array(F['d'][idx]).reshape(len(idx),NM,3).astype('i4')-np.array(F['d'][ref]).reshape(NM,3))/Q).clip(-9000,9000).astype('i2');print('max drop m',-D[-1,:,2].min()*Q/100,'p99.9',np.quantile(-D[-1,:,2],.999)*Q/100)
pr=np.zeros_like(D);pr[1:]=D[:-1];pr[2:]+=D[1:-1]-D[:-2];R=(D-pr).astype('i2').transpose(0,2,1).reshape(len(idx),-1);dead=np.full(NE,255,'u1')
for k,i in enumerate(idx): a=(F['e'][i]==255)&(dead==255);dead[a]=k
tb=np.clip(TE/5,0,255).astype('u1');tb=np.diff(tb,axis=0,prepend=np.zeros((1,tb.shape[1]),'u1')).astype('u1')
s=json.dumps(dict(name=n,q=Q/100,nf=len(idx),t=[round(float(v),2) for v in h[idx,0]],clock=[round(float(v),1) for v in h[idx,1]],phase=[1]*len(idx),lo=z64((R&255).astype('u1')),hi=z64(((R>>8)&255).astype('u1')),dead=z64(dead),he=z64(he.astype('u2')),nT=int(TE.shape[0]),T=z64(tb)))
open(os.path.join(HERE,sys.argv[2]),'w').write(s);print('run MB',len(s)/1e6)
