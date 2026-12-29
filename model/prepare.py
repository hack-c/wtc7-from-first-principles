"""python3 prepare.py [side_limit_inches] [output.mesh]
Mesh -> solver input: connection types, strengths, buckling lengths. All assumptions are named constants."""
import numpy as np,collections as C
from scipy.spatial import ConvexHull
from mesh_io import write,loosen
from scipy.spatial import Delaunay
import sys
SIDE=float(sys.argv[1]) if len(sys.argv)>1 else 6.25   # inches a girder can slide sideways on its shelf before it falls off (NIST's corrected value)
OUT=sys.argv[2] if len(sys.argv)>2 else 'data/wtc7.mesh'
FY_50=369.6e6; FY_36=253.7e6   # static yield, NCSTAR 1-9 App. E: A572 Gr.50 floor framing (2.4.2) and interior columns; A36 exterior columns and moment frame (2.4.4, 11.2)
BOLT=200e3                              # one bolt in single shear, about 45 kip (NCSTAR 1-9 8.7, 11.2.4)
MESH=59e-6*485e6;DECK=100e3;WU=.015;TS=.1016;FC=24.1e6 # 6x6 W1.4 mesh, deck a third effective for laps, 0.15 m cross wires, 2.5 in over 3 in deck, 3500 psi
PT=80e3   # slab tension N/m: light welded mesh (29-60 kN/m) plus partly lapped deck
STUD=14*86.7e3   # half of the ~26 three-quarter-inch studs per floor beam, shared with the end connection
COMP_I=2.2;COMP_M=1.6                  # partial composite, limited by 14 studs per half span at 19.5 kip: Mn/Mp = 1.55 (W24x55), 1.88 (W16x26), Fy 50
m=np.load('data/mesh0.npz',allow_pickle=True);X=m['X'];em=m['em'];es=m['es'];role=m['role'];secs=m['secs'];names=m['names'];planes=m['planes'];flo=m['floor'].copy();isc=m['isc']
near=np.array([int(np.argmin(abs(planes-z))) for z in X[:,2]]);flo=np.where(flo<0,near,flo)
fixn=np.zeros(len(X),int);fixn[m['fix']]=1

# --- documented transfer structure absent from the source deck (NCSTAR 1-9 sec. 2.4.5 and 12.2) ---
F5,F7=-27.4320,-19.4310
def nn(x,y,z,col=False,tol=1.6):
    s=np.where(abs(X[:,2]-z)<.4)[0]
    if col: s=s[isc[s]]
    k=s[np.argmin(np.hypot(X[s,0]-x,X[s,1]-y))];assert np.hypot(X[k,0]-x,X[k,1]-y)<tol,(x,y,z,X[k]);return k
TR=len(secs);secs=np.vstack([secs,[.139,6.0e-3,2.0e-3,4e-4,.0205,.0125,.57,.45,.12,.08],[.28,.45,.006,1e-3,.36,.025,2.7,.6,.12,.05]]);names=np.r_[names,['TRUSS-DIAG','TRANSFER-GIRDER']]
add=[]
def link(a,b,k): add.append((a,b,k))
c76,c77,c78=nn(70.38,118.77,F7),nn(70.38,110.26,F7),nn(70.38,103.23,F7)
link(c76,nn(61.85,118.77,F5),TR);link(c76,nn(75.13,120.45,F5),TR)                       # Truss 1
link(c77,nn(61.85,109.4,F5),TR);link(c77,nn(81.6,111.4,F5),TR)                          # Truss 2
link(c78,c77,TR+1);link(c78,nn(70.38,99.9,F7),TR+1)                                     # girder MG-23
c58,c59=nn(22.2,118.77,F7),nn(22.2,110.82,F7)
link(c58,nn(22.2,120.4,F7),TR+1);link(c58,nn(22.2,115.1,F7),TR+1);link(c59,nn(22.2,109.8,F7),TR+1);link(c59,nn(22.2,112.2,F7),TR+1)
north=[(29.34,29.3),(34.85,35.5),(40.36,35.5),(45.9,44.3),(51.43,53.1),(56.97,53.1),(62.48,61.85),(68.0,61.85)]
for xc,xb in north:                                                                     # cantilever girders, columns 47-54
    t,fu,bk=nn(xc,134.85,F7),nn(xc,132.79,F7),nn(xb,118.77,F7);link(t,fu,TR+1);link(fu,bk,TR+1)
link(nn(16.42,134.85,-31.78),nn(10.6,134.8,-36.04,tol=3),TR);link(nn(16.42,134.85,-31.78),nn(23.7,134.8,-36.04,tol=3),TR)
have={(min(a,b),max(a,b)):e for e,(a,b) in enumerate(em)}
for a,b,k in add:
    q=(min(a,b),max(a,b))
    if q in have: es[have[q]]=k
    else: em=np.vstack([em,[a,b]]);es=np.r_[es,k];role=np.r_[role,2]
# split long beams on the fire-affected floors at midspan
LOAD=m['load'].copy();ne0=len(em);l_=np.linalg.norm(X[em[:,1]]-X[em[:,0]],axis=1);sp_=np.where((role==1)&(flo[em[:,0]]>=4)&(flo[em[:,0]]<12)&(l_>3.0)&(es<TR))[0];nn0=len(X)
X=np.vstack([X,.5*(X[em[sp_,0]]+X[em[sp_,1]])]);nid_=nn0+np.arange(len(sp_));em=np.vstack([em,np.c_[nid_,em[sp_,1]]]);em[sp_,1]=nid_;es=np.r_[es,es[sp_]];role=np.r_[role,role[sp_]]
flo=np.r_[flo,flo[em[sp_,0]]];isc=np.r_[isc,np.zeros(len(sp_),bool)];fixn=np.r_[fixn,np.zeros(len(sp_),int)];LOAD=np.r_[LOAD,np.zeros(len(sp_))]
L=np.linalg.norm(X[em[:,1]]-X[em[:,0]],axis=1);U=(X[em[:,1]]-X[em[:,0]])/L[:,None]
inc=C.defaultdict(list)
for e,(a,b) in enumerate(em):inc[a].append(e);inc[b].append(e)
bad=np.array([names[k]=='W4X13' for k in es])&(X[em[:,0],2]<-19)
es[bad]=list(names).index('W24X55')   # light ties used as floor beams in the lobby levels
# perimeter = near the outer line of columns
q=X[isc&(abs(X[:,2]-0)<.4)][:,:2];hull=ConvexHull(q).equations
def outd(p): return (hull[:,:2]@p[:2]+hull[:,2]).max()   # 0 on outline, negative inside
od=np.array([outd(p) for p in X]);per=lambda n:od[n]>-.5
perim=np.array([per(a) and per(b) and abs((hull[np.argmax(hull[:,:2]@X[a,:2]+hull[:,2]),:2]@U[e,:2]))<.2 for e,(a,b) in enumerate(em)])&(role==1)
def ang(e,f,n):
    u=U[e]*(1 if em[e][0]==n else -1);v=U[f]*(1 if em[f][0]==n else -1);return u@v
rig=np.ones((len(em),2),int);cap=np.zeros((len(em),2));Xn=list(X);Wn=list(LOAD);cn=[];em2=em.copy();fl2=list(flo);fix2=list(fixn)
keycol=np.array([[83.836,121.51],[79.9,103.2]])  # columns 79, 81 (seated girders inside)
sw=np.where(es>=TR,.35,1)*secs[es,0]*L*7850*9.81
W=LOAD.copy();tris=m['tris'];up=flo>=5;W[up]*=1-(5.5*.0254*.083912037*4.4482216/.0254**3-2430)/4896.   # ribbed slab averages 4 in, the source deck weighs 5.5 in solid
new=[];nfl=[];FF=range(4,12);keep=[~np.isin(flo[tris[:,0]],list(FF))];T2=[tris[keep[0]]];beamset={(min(a,b),max(a,b)) for a,b in em}
for f in FF:
    t=tris[flo[tris[:,0]]==f];nds=np.unique(np.r_[t.ravel(),nid_[flo[nid_]==f]]);tot_=W[nds].sum();W[nds]=0;ed={tuple(sorted((q[i],q[j]))) for q in t for i,j in((0,1),(1,2),(2,0))};mids=[]
    for a,b in ed:
        if (a,b) in beamset or np.linalg.norm(X[a]-X[b])<2.2: continue
        q=.5*(X[a]+X[b])
        if all(np.hypot(*(q-r)[:2])>1.2 for r in mids) and np.hypot(*(X[nds]-q)[:,:2].T).min()>.9: mids.append(q)
    base=len(X)+len(new);new+=mids;nfl+=[f]*len(mids);allp=np.r_[nds,np.arange(base,base+len(mids))];P=np.vstack([X[nds],np.array(mids).reshape(-1,3)])[:,:2]
    D=Delaunay(P+1e-5*np.random.default_rng(f).normal(size=P.shape)).simplices;c=P[D].mean(1);from matplotlib.tri import Triangulation
    old=X[t][:,:,:2];ins=np.zeros(len(D),bool)
    for q in old:
        d=(q[1,0]-q[0,0])*(q[2,1]-q[0,1])-(q[2,0]-q[0,0])*(q[1,1]-q[0,1]);u=((c[:,0]-q[0,0])*(q[2,1]-q[0,1])-(q[2,0]-q[0,0])*(c[:,1]-q[0,1]))/d;v=((q[1,0]-q[0,0])*(c[:,1]-q[0,1])-(c[:,0]-q[0,0])*(q[1,1]-q[0,1]))/d;ins|=(u>=-1e-6)&(v>=-1e-6)&(u+v<=1+1e-6)
    a=P[D[:,1]]-P[D[:,0]];b=P[D[:,2]]-P[D[:,0]];A=.5*abs(a[:,0]*b[:,1]-a[:,1]*b[:,0]);ok=ins&(A>.05);D,A=D[ok],A[ok];T2.append(allp[D]);Wadd=(allp,D,A,tot_/A.sum())
    W=np.r_[W,np.zeros(len(mids))]
    for k in range(3): np.add.at(W,allp[D[:,k]],A*tot_/A.sum()/3)
tris=np.vstack(T2);X=np.vstack([X,np.array(new)]);flo=np.r_[flo,nfl];isc=np.r_[isc,np.zeros(len(new),bool)];fixn=np.r_[fixn,np.zeros(len(new),int)];Xn=list(X);fl2=list(flo);fix2=list(fixn);od=np.r_[od,np.full(len(new),-9.)]
Wst=np.zeros(len(X));np.add.at(Wst,em[:,0],sw/2);np.add.at(Wst,em[:,1],sw/2);Wn=list(W)
stat=C.Counter()
for e,(a,b) in enumerate(em):
    if role[e]!=1: continue
    lvl=flo[a];s=secs[es[e]];d_in=(s[6] or .3)/.0254;n=max(2,int((d_in-4)/3))
    for k,nd in enumerate((a,b)):
        if perim[e] : stat['moment frame']+=1;continue
        if es[e]>=TR or(lvl<=4 and s[0]>.05): stat['transfer, rigid']+=1;continue
        kc=3 if lvl<=4 else 1   # lobby and transfer floors were far heavier than the deck shows
        if isc[nd]:
            isper=per(nd);seat=isper or np.hypot(*(keycol-X[nd,:2]).T).min()<.6
            j=len(Xn);Xn.append(X[nd].copy());Wn.append(0.);fl2.append(-1);fix2.append(0);em2[e][k]=j;rig[e][k]=0
            typ=2 if isper else 1 if seat else 0
            c=kc*(4*BOLT if seat else n*BOLT*1.2)
            cn.append((nd,j,e,typ,lvl,c,(4.5 if isper else 6.25)*.0254,(5.5 if isper else SIDE)*.0254));stat[('bolted web','seat interior','seat exterior')[typ]]+=1
        else:
            oth=[f for f in inc[nd] if f!=e and role[f]!=0]
            if any(ang(e,f,nd)<-.96 for f in oth): stat['continuous']+=1;continue
            thru=any(ang(f,g,nd)<-.96 for f in oth for g in oth if g>f)
            if not thru and len(oth)<2: stat['no through member, rigid']+=1;continue
            if not thru: stat['corner, rigid']+=1;continue
            rig[e][k]=0;cap[e][k]=kc*n*BOLT;stat['beam to girder']+=1
print(stat)
# buckling slenderness
r22=np.sqrt(secs[:,2]/secs[:,0]);r33=np.sqrt(secs[:,1]/secs[:,0]);rmin=np.minimum(r22,r33)
lam=np.where(role==0,.8*L/rmin[es],L/rmin[es])
# strong-axis span of beams: walk collinear chain
chain=np.zeros(len(em));gird=np.zeros(len(em),bool)
for e in range(len(em)):
    if role[e]!=1: continue
    tot=L[e];ends=0
    for nd in em[e]:
        cur,n=e,nd
        for _ in range(30):
            if isc[n]:ends+=1;break
            nx=[f for f in inc[n] if f!=cur and role[f]==1 and ang(cur,f,n)<-.96 and es[f]==es[cur]]
            if not nx:break
            cur=nx[0];tot+=L[cur];n=em[cur][0] if em[cur][1]==n else em[cur][1]
    chain[e]=tot;gird[e]=ends==2   # column-to-column line: girder, no shear studs (NCSTAR 1-9 2.4.2)

FYE=np.where(role==1,np.where(perim,FY_36,FY_50),np.where([per(a) for a in em[:,0]],FY_36,FY_50))
BU=np.ones(len(em))
import os
if os.path.exists('data/colN.npy'):
    Nc=np.load('data/colN.npy');Nc=np.r_[Nc,np.zeros(len(em)-len(Nc))]
    if len(Nc)==len(em):
        t=role!=1
        BU[t]=np.maximum(1,-Nc[t]/(.44*FYE[t]*secs[es,0][t]))   # code consistency: allowable-stress design (0.55Fy at D+L) implies <=0.44Fy at service load
        print('columns raised to code minimum',(BU>1).sum(),'max area ratio',BU.max())
el=[];comps=[]
for e,(a,b) in enumerate(em2):
    s=secs[es[e]];u=U[e]
    if role[e]==0 or abs(u[2])>.95:
        # strong axis bends in the plane normal to the nearest face; core columns: web north-south
        n=em[e][0];h=hull[np.argmax(hull[:,:2]@X[n,:2]+hull[:,2]),:2] if per(n) else np.array([0,1.]);e2=np.array([-h[1],h[0],0]) if per(n) else np.array([0,1.,0])
        e2=e2-(e2@u)*u;e2/=np.linalg.norm(e2)
    else: e2=np.array([0,0,1.])-u[2]*u;e2/=np.linalg.norm(e2)
    comp=role[e]==1 and not perim[e] and s[0]<.045 and flo[em[e][0]]>=1 and not gird[e]
    if BU[e]>1: s=s*np.array([BU[e],BU[e]*1.1,BU[e]*2,BU[e]*20,BU[e],BU[e]*1.6,1,1,1,1])
    As=(s[6]*s[9]) or s[0]/3;comps.append(comp);shr=1+12*2.6*s[1]/(As*L[e]**2)   # shear flexibility (Timoshenko)
    Iz=s[1];Wz=s[4];Wz=Wz or 2*s[1]/(s[6] or .3);Wy=s[5] or 2*s[2]/(s[7] or .2)
    el.append((a,b,role[e],flo[em[e][0]],*rig[e],s[0],Iz,s[2],max(s[3],1e-8),Wz,Wy,lam[e],FYE[e],*cap[e],*e2,As,min(STUD,s[0]*FYE[e]) if comp else 0,(s[6] or .3)/2+.0762+.03 if comp else 0,1. if role[e]==1 and rig[e][0] and isc[em[e][0]] and s[0]<.12 else 0,1. if role[e]==1 and rig[e][1] and isc[em[e][1]] and s[0]<.12 else 0))
comps=np.array(comps);ctr=.5*(X[em[:,0]]+X[em[:,1]]);tc=X[tris].mean(1);rib=np.zeros((len(tris),2));fe=flo[em[:,0]]
for f in np.unique(flo[tris[:,0]]):
    q=np.where((role==1)&comps&(fe==f))[0];w=np.where(flo[tris[:,0]]==f)[0]
    if not len(q): rib[w]=(0,1);continue
    k=q[np.argmin(np.hypot(tc[w][:,None,0]-ctr[q][:,0],tc[w][:,None,1]-ctr[q][:,1]),1)];rib[w]=np.c_[-U[k,1],U[k,0]]
rib[np.hypot(*rib.T)<.1]=(0,1);tri=[(*t,*r,TS*(2 if flo[t[0]]<=4 else 1),MESH*(6 if flo[t[0]]<=4 else 1),DECK*(3 if flo[t[0]]<=4 else 1),WU*(3 if flo[t[0]]<=4 else 1)*(-1 if flo[t[0]] in FF else 1),FC) for t,r in zip(tris,rib)]
k_=len(Xn)-len(X);ic=np.r_[isc,np.zeros(k_,bool)]
A_=loosen(np.array(Xn),np.r_[W,np.zeros(k_)],np.r_[Wst,np.zeros(k_)],np.array(fix2),fl2,el,tri,cn,len(X),FF,ic,lambda e:(152e3,.01) if e[20]>0 else (29e3,.005))
write(OUT,*A_[:8]);W=W+Wst
np.savez('data/prep.npz',flo=flo,per=od>-.5,perim=perim,em=em,L=L,comp=comps,role=role,es=es,secs=secs,X=X,isc=isc,planes=planes,tri=tris,names=names,W=W,S=A_[8])
print('W MN',W.sum()/1e6,'nodes',len(Xn),'tri',len(tri),'conns',len(cn))
