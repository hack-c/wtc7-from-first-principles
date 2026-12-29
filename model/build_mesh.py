"""Turn the raw source structure into the solver's mesh. Units SI. Independent of the old project's code."""
import json,gzip,numpy as np,collections as C
from scipy.spatial import cKDTree,Delaunay
IN=.0254;KSI=6.894757e6
d=json.load(gzip.open('data/source_structure.json.gz','rt'))
Jk=list(d['joints']);P=np.array([d['joints'][k] for k in Jk]);ix={k:i for i,k in enumerate(Jk)}
F=[(ix[v[0]],ix[v[1]],v[2],v[3],v[4],k) for k,v in d['frames'].items()]
names=sorted({f[2] for f in F});S={n:d['sections'][n] for n in names}
# 1 split frames at joints lying on them
tr=cKDTree(P);segs=[]
for a,b,s,ang,role,k in F:
    p,q=P[a],P[b];L=np.linalg.norm(q-p);u=(q-p)/L
    c=[i for i in tr.query_ball_point((p+q)/2,L/2+.01) if i not in(a,b)]
    if c:
        r=P[c]-p;t=r@u;off=np.linalg.norm(r-np.outer(t,u),axis=1)
        c=[(tt,i) for tt,i,o in zip(t,c,off) if o<.012 and .005<tt<L-.005]
    pts=[a]+[i for _,i in sorted(c)]+[b]
    segs+=[(x,y,s,role,k) for x,y in zip(pts,pts[1:])]
print('split segments',len(segs))
# 2 merge nodes joined by very short segments (prefer keeping column nodes); columns' splice points removed later
par=list(range(len(P)))
def find(i):
    while par[i]!=i: par[i]=par[par[i]];i=par[i]
    return i
colnode=set()
for a,b,s,role,k in segs:
    if role!='horizontal': colnode|={a,b}
MINL=.75
Ls=lambda a,b:np.linalg.norm(P[a]-P[b])
for a,b,s,role,k in sorted(segs,key=lambda q:Ls(q[0],q[1])):
    if role!='horizontal' and Ls(a,b)>.3: continue
    a,b=find(a),find(b)
    if a!=b and Ls(a,b)<.30 and abs(P[a][2]-P[b][2])<.31: par[b]=a;continue
    if a!=b and Ls(a,b)<MINL and not(a in colnode and b in colnode) and abs(P[a][2]-P[b][2])<.3:
        if a in colnode: par[b]=a
        else: par[a]=b
E={}
for a,b,s,role,k in segs:
    a,b=find(a),find(b)
    if a==b: continue
    key=(min(a,b),max(a,b))
    if key not in E or float(S[s]['Area'])>float(S[E[key][0]]['Area']): E[key]=(s,role,k)
# 3 remove degree-2 splice nodes in columns and collinear plain nodes in beams (<max length)
adj=C.defaultdict(set)
for (a,b) in E: adj[a].add(b);adj[b].add(a)
rest={find(ix[k]) for k in d['restraints']}
areanodes={find(ix[j]) for a in d['areas'].values() for j in a}
rm=0
for n in list(adj):
    if len(adj[n])!=2 or n in rest: continue
    a,b=adj[n];ka=(min(a,n),max(a,n));kb=(min(b,n),max(b,n));A,B=E[ka],E[kb]
    u=P[n]-P[a];v=P[b]-P[n];lu,lv=np.linalg.norm(u),np.linalg.norm(v);cs=u@v/lu/lv
    kk=(min(a,b),max(a,b))
    if kk in E or cs<.995: continue
    col=A[1]!='horizontal' and B[1]!='horizontal'
    if col or (A[1]==B[1]=='horizontal' and A[0]==B[0] and lu+lv<3.2):
        pick=A if float(S[A[0]]['Area'])<=float(S[B[0]]['Area']) else B
        del E[ka],E[kb];E[kk]=pick;adj[a].discard(n);adj[b].discard(n);adj[a].add(b);adj[b].add(a);del adj[n];rm+=1
used=sorted({n for e in E for n in e});print('nodes',len(used),'elements',len(E),'removed',rm)
# drop pieces not connected to the base
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
rid={n:i for i,n in enumerate(used)}
ed=np.array([(rid[a],rid[b]) for a,b in E]);nc,lab=connected_components(coo_matrix((np.ones(len(ed)),ed.T),shape=(len(used),)*2),directed=False)
main=np.argmax(np.bincount(lab));print('components',nc,'nodes outside main',(lab!=main).sum())
keep=[n for n in used if lab[rid[n]]==main];nid={n:i for i,n in enumerate(keep)}
X=P[keep];el=[(nid[a],nid[b],s,r,k) for (a,b),(s,r,k) in E.items() if a in nid]
# floors
isc=np.zeros(len(X),bool)
for a,b,s,r,k in el:
    if r=='vertical': isc[[a,b]]=1
lev=[-36.0426]+sorted({round(X[a][2],2) for a,b,s,r,k in el if r=='horizontal'})
cnt=C.Counter(round(X[a][2],2) for a,b,s,r,k in el if r=='horizontal')
planes=[z for z,c in sorted(cnt.items()) if c>150]
print(len(planes),[round(z,1) for z in planes])
Zf=d['frames']['24286'];print('Floor-8 reference member z',d['joints'][Zf[0]],'area counts',{z:cnt[z] for z in list(cnt)[:0]})
# slabs
tn=[];Et={}
node_load=np.zeros(len(X));loads={l[0]:l[3]*KSI/1000 for l in d['area_loads']}
props={'ShellThick':(5.5*IN,.083912037),'ASEC1':(12*IN,.0868055)}
from matplotlib.path import Path
tot=0;trp=0;tris=[]
flo=np.full(len(X),-1)
polys=C.defaultdict(list)
for k,a in d['areas'].items():
    q=P[[ix[j] for j in a]];z=q[:,2].mean()
    t,g=props[d['area_section'][k]];w=t*g*4.4482216/IN**3+loads.get(k,0)
    A=.5*abs(np.dot(q[:,0],np.roll(q[:,1],1))-np.dot(q[:,1],np.roll(q[:,0],1)));tot+=A*w
    polys[int(np.argmin([abs(z-p) for p in planes]))].append((Path(q[:,:2]),w,t,A))
for f,pl in polys.items():
    sel=np.where(abs(X[:,2]-planes[f])<.35)[0];flo[sel]=f
    if len(sel)<4: print('few nodes',f);continue
    D=Delaunay(X[sel,:2]+1e-5*np.random.default_rng(f).normal(size=(len(sel),2)))
    T=sel[D.simplices];pq=X[T][:,:,:2];ctr=pq.mean(1);u1=pq[:,1]-pq[:,0];u2=pq[:,2]-pq[:,0];A=.5*abs(u1[:,0]*u2[:,1]-u1[:,1]*u2[:,0])
    wt=np.zeros(len(T));th=np.zeros(len(T))
    for pa,w,t,_ in pl:
        m=pa.contains_points(ctr,radius=1e-6)|pa.contains_points(ctr,radius=-1e-6);wt[m]=w;th[m]=t
    ok=(wt>0)&(A>1e-3);want=sum(a*w for _,w,_,a in pl);got=(A*wt)[ok].sum();sc=want/got;trp+=got
    for tt,a,w,t in zip(T[ok],A[ok],wt[ok],th[ok]):
        tris.append([*tt])
        node_load[tt]+=a*w*sc/3
        for i,j in((0,1),(1,2),(2,0)):
            key=(min(tt[i],tt[j]),max(tt[i],tt[j]));e=Et.setdefault(key,[0,0]);e[0]+=a;e[1]=t
print('slab load MN',tot/1e6,'direct tri coverage',trp/tot,'slab springs',len(Et))
# element data
secs=[]
for n in names:
    s=S[n];f=lambda k,df=0:float(s.get(k,df) or df)
    secs.append([f('Area')*IN**2,f('I33')*IN**4,f('I22')*IN**4,f('TorsConst')*IN**4,f('Z33')*IN**3,f('Z22')*IN**3,f('t3')*IN,f('t2')*IN,f('tf')*IN,f('tw')*IN])
secs=np.array(secs);print('section key sample',{k:v for k,v in S['W24X55'].items() if k in('t3','t2','tf','tw')})
em=np.array([(a,b) for a,b,*_ in el]);es=np.array([names.index(e[2]) for e in el]);role=np.array([{'vertical':0,'horizontal':1,'inclined':2}[e[3]] for e in el])
np.savez('data/mesh0.npz',X=X,em=em,es=es,role=role,secs=secs,names=names,load=node_load,floor=flo,planes=planes,isc=isc,fix=[nid[n] for n in rest if n in nid],
 tris=np.array(tris),se=np.array(list(Et)),sd=np.array(list(Et.values())),fid=[e[4] for e in el])
L=np.linalg.norm(X[em[:,0]]-X[em[:,1]],axis=1);W=node_load.sum()+(L*secs[es,0]*7850*9.81).sum()
print('total MN',W/1e6,'L pct',np.percentile(L,[0,1,5,50,99,100]))
