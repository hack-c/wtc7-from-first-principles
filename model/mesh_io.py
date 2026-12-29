import numpy as np
E0=dict(As=0,Nc=0,yc=0,w0=0,w1=0)
def write(path,X,W,fix,fl,el,tri,cn,nm):
    """el: (a,b,role,fl,ri,rj, A,Iz,Iy,J,Wz,Wy,lam,fy,capi,capj,e2x,e2y,e2z, As,Nc,yc,weldi,weldj); tri: (a,b,c, ribx,riby,t,mesh N/m,deck N/m,wu m, fc Pa)"""
    with open(path,'wb') as f:
        np.array([len(X),len(el),len(tri),len(cn),nm,0,2,0],'i4').tofile(f)
        np.asarray(X,'f8').tofile(f);np.asarray(W,'f8').tofile(f);np.asarray(fix,'i4').tofile(f);np.asarray(fl,'i4').tofile(f)
        for a,ni,nd in((el,6,18),(tri,3,7),(cn,5,3)):
            r=np.zeros(len(a),np.dtype([('i','i4',ni),('d','f8',nd)]))
            if len(a): e=np.array(a,'f8');assert e.shape[1]==ni+nd,(e.shape,ni,nd);r['i']=e[:,:ni];r['d']=e[:,ni:]
            r.tofile(f)
DEF=dict(dt=5e-4,conn=1,seat=1,fy=1,load=1,slab=1,fmin=0,rate=30,tHeat=5,tEnd=60,dynmax=20,aG=1.5,aH=1.0,aD=.03,outdt=.2,HR=.35,nofail=0,dTs=10,force=0,kct=0,ground=-1e9,arel=1.0,bear=1,weld=0,flb=-1,kft=0,s1=0,s2=0)
def case(path,TE=None,TS=None,he=(),hs=(),rem=(),remt=None,mon=(),**k):
    """TE [time, element, (bottom flange, web, top flange, slab over beam)]; TS [time, triangle, (concrete mean, deck, stiffness-weighted bottom-top difference, mesh, stiffness-weighted mean)]"""
    bad=set(k)-set(DEF);assert not bad,bad
    p={**DEF,**k};P=np.array([p[q] for q in DEF],'f8');assert len(P)==28
    nT=len(TE) if TE is not None else len(TS) if TS is not None else 1
    TE=np.zeros((nT,0,4)) if TE is None else np.asarray(TE);TS=np.zeros((nT,0,5)) if TS is None else np.asarray(TS)
    if TE.ndim==2: TE=np.stack([TE,TE,TE,np.full_like(TE,20.)],2)
    assert TE.shape==(nT,len(he),4) and TS.shape==(nT,len(hs),5)
    with open(path,'wb') as f:
        P.tofile(f);np.array([nT,len(he),len(hs),len(rem),len(mon),0],'i4').tofile(f)
        for a in(he,hs,rem,mon):np.asarray(a,'i4').tofile(f)
        TE.astype('f4').tofile(f);TS.astype('f4').tofile(f);np.asarray(np.zeros(len(rem)) if remt is None else remt,'f8').tofile(f)

def loosen(X,Wslab,Wsteel,fix,fl,el,tri,cn,nm,floors,iscol,stud):
    """Separate the slab from the steel on the given floors: a second node over every steel node that is not a column, joined by a type-3 tie.
    stud(e) -> (strength N per m, slip at which it shears). Returns arguments for write()."""
    X=np.asarray(X,float);fl=np.asarray(fl);n=len(X);tn=np.unique([t[:3] for t in tri]).astype(int);inc={}
    for i,e in enumerate(el):
        if e[2]!=1: continue
        L=np.linalg.norm(X[int(e[0])]-X[int(e[1])])
        for k in(0,1):
            if e[k]<nm: inc.setdefault(int(e[k]),[]).append((i,L))
    F=set(floors);S=[i for i in tn if fl[i] in F and not iscol[i] and i in inc];new={i:nm+j for j,i in enumerate(S)};k=len(S)
    mv=lambda i:int(i)+k if i>=nm else int(i)
    X2=np.vstack([X[:nm],X[S],X[nm:]]);W=np.r_[Wslab[:nm]+Wsteel[:nm],Wslab[S],np.zeros(n-nm)];W[S]=Wsteel[S];fl2=np.r_[fl[:nm],fl[S],fl[nm:]];fix2=np.r_[fix[:nm],np.zeros(k,int),fix[nm:]]
    el2=[(mv(e[0]),mv(e[1]),*e[2:]) for e in el];tri2=[(*[new.get(int(i),int(i)) for i in t[:3]],*t[3:]) for t in tri];cn2=[(mv(c[0]),mv(c[1]),*c[2:]) for c in cn]
    for i in S:
        q=max(inc[i],key=lambda r:stud(el[r[0]])[0]);cap,sl=stud(el[q[0]]);tr=.5*sum(L for j,L in inc[i] if stud(el[j])[0]==cap);cn2.append((i,new[i],q[0],3,fl[i],max(cap*tr,1.),sl,0.))
    return X2,W,fix2,fl2,el2,tri2,cn2,nm+k,np.array(S)
