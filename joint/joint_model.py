"""Floor 13 of WTC 7 with girder A2001 (columns 79-44) as shells. python3 -c "import sub; sub.build(name, scenario)" """
import sys,os;sys.path.insert(1,'../model')
import numpy as np
from mesh_io import write,case
from shell_io import wshell,ibeam
from scipy.spatial import Delaunay
cr2=lambda a,b:a[0]*b[1]-a[1]*b[0]
IN=.0254;V='../model/'
def rmesh(path):
    f=open(path,'rb');h=np.fromfile(f,'i4',8);n=h[0];X=np.fromfile(f,'f8',3*n).reshape(-1,3);W=np.fromfile(f,'f8',n);fix=np.fromfile(f,'i4',n);fl=np.fromfile(f,'i4',n);r=lambda ni,nd,k:np.fromfile(f,np.dtype([('i','i4',ni),('d','f8',nd)]),k)
    return h,X,W,fix,fl,r(6,18,h[1]),r(3,7,h[2]),r(5,3,h[3])
P=dict(np.load(V+'data/prep.npz',allow_pickle=True));M=rmesh(V+'data/wtc7_short_seat.mesh');LV=10
c79=np.array([83.835875,121.5136]);U0=np.array([3.964,13.336]);
D_,BF,TF,TW=33.09*IN,11.51*IN,.855*IN,.58*IN
def build(name,s=None,nist=False,sideplate=True,stiff=True,backstop=True,studs=False,braces=True,walls='v2',seat=12.,slabcold=False,opts=None,slabhot=True,dt=2e-5,rate=None,mus=None,fine=1,clear=3.678,beamT=600,girdT=500,cool=0.,hold=0.):
    h,X,W,fix,fl,el,tri,cn=M;nm0=len(P['X']);NM=h[4];S=P['S'];flo=P['flo'];em=P['em'];nms=P['names'][P['es']];isc=P['isc'];role=P['role']
    L10=np.where(flo==LV)[0];col=[i for i in L10 if isc[i]];n79=col[np.argmin([np.hypot(*(X[i,:2]-c79)) for i in col])];n44=col[np.argmin([np.hypot(*(X[i,:2]-[87.8,134.85])) for i in col])]
    A,B=X[n79,:2],X[n44,:2];u=(B-A)/np.linalg.norm(B-A);Lc=np.linalg.norm(B-A);nrm=np.array([-u[1],u[0]])      # nrm points west
    side=lambda q:(np.asarray(q)[...,:2]-A)@nrm;along=lambda q:(np.asarray(q)[...,:2]-A)@u
    # --- which v2 elements to keep
    ea,eb=el['i'][:,0],el['i'][:,1];mid=.5*(X[em[:,0]]+X[em[:,1]]);k10=(role==1)&(flo[em[:,0]]==LV);kc=(role!=1)&(((flo[em[:,0]]==LV)&np.isin(flo[em[:,1]],(LV-1,LV+1)))|((flo[em[:,1]]==LV)&np.isin(flo[em[:,0]],(LV-1,LV+1))))
    gird=k10&(nms=='W33X130')&(abs(side(mid))<.7)&(along(mid)>0)&(along(mid)<Lc);ne=(side(mid)<.8)&(mid[:,1]>122.)&(mid[:,0]>83.9)
    beams=k10&ne&((nms=='W24X55')|((nms=='W21X44')&(mid[:,1]>133.)&(mid[:,0]>87.)))
    keep=(k10&~gird&~beams)|kc
    N={};XX=[];WW=[];FX=[];FL=[]
    def node(p,w=0.,f=0,l=LV): XX.append(np.asarray(p,float));WW.append(w);FX.append(f);FL.append(l);return len(XX)-1
    def old(i):
        if i not in N: l=fl[i];N[i]=node(X[i],W[i],0,l)
        return N[i]
    steel=np.unique(em[keep].ravel())
    for i in steel: old(i)
    for i in steel:
        if flo[i]!=LV: FX[N[i]]=1
    old(n79);old(n44)
    EL=[];meta=[]
    def addel(a,b,rec,fromold=None): EL.append((a,b,*rec));meta.append(fromold);return len(EL)-1
    dup={}
    emap={}
    for e in np.where(keep)[0]:
        ab=[]
        for q in(ea[e],eb[e]):
            if q<NM: ab.append(old(q))
            else: dup.setdefault(q,None);ab.append(('d',q))
        emap[e]=addel(ab[0],ab[1],[*el['i'][e][2:],*el['d'][e]],e)
    # --- new floor beams, straight, 1 m elements
    bl=np.where(k10&(nms=='W24X55')&ne)[0][0];r24=[*el['i'][bl][2:],*el['d'][bl]];q21=np.where(beams&(nms=='W21X44'))[0][0];r21=[*el['i'][q21][2:],*el['d'][q21]];q12=np.where(k10&(nms=='W12X26'))[0][0];r12=[*el['i'][q12][2:],*el['d'][q12]]
    def rec(r,L,ri=1,rj=1,capi=0,capj=0): r=list(r);r[2]=ri;r[3]=rj;I=4;r[I+6]=L/np.sqrt(r[I+2]/r[I+0]);r[I+8]=capi;r[I+9]=capj;r[I+10:I+13]=[0,0,1.];return r
    near=lambda x,y,pool:pool[np.argmin([np.hypot(X[i,0]-x,X[i,1]-y) for i in pool])]
    ext=[near(100.46,122.36,col),near(101.09,125.29,col),near(101.72,128.22,col),near(102.35,131.15,col),near(102.88,133.63,list(L10))];Yb=[X[i,1] for i in ext];zc=X[n79,2]
    NMK=[];ty=[];newb=[];web=lambda y:A+u*((y-A[1])/u[1]);cnn=[];arm=.09;S0=np.array(S);sl_old={i:nm0+j for j,i in enumerate(S)}
    newname=['K3004','C3004','B3004','A3004','G3005']
    for b,(e_,y) in enumerate(zip(ext,Yb)):
        r=r24 if b<4 else r21;p0=web(y)+[arm,0];p1=X[e_,:2];nn=16;ns=[node([*(p0+(p1-p0)*t),zc]) for t in np.linspace(0,1,nn+1)[:-1]];d_=('n',b);ns.append(d_);Lb=(p1[0]-p0[0])/nn
        for i in range(nn): newb.append((addel(ns[i],ns[i+1],rec(r,Lb,1,int(i<nn-1)),None),b));
        NMK.append(ns)
    # lateral support beams S3007, G3007, K3007 between G3005 and the north wall
    if braces:
        nw=[i for i in L10 if X[i,1]>134.4 and X[i,0]>88]
        for xb in(91.43,95.06,99.07):
            i=near(xb,134.8,nw);g=[q for q in NMK[4][:-1]];j=g[np.argmin([abs(XX[q][0]-X[i,0]) for q in g])];addel(j,old(i),rec(r12,np.hypot(*(XX[j][:2]-X[i,:2])),0,0,0,0),None)
    # --- slab
    st=np.isin(tri['i'][:,0],[sl_old.get(i,i) for i in L10])|np.isin(tri['i'][:,0],L10);T10=np.where(st)[0];inv={nm0+j:i for j,i in enumerate(S)}
    pos=lambda i:X[inv.get(i,i)];cen=np.array([np.mean([pos(i) for i in t],0) for t in tri['i'][T10]]);reg=(side(cen)<0)&(cen[:,1]>122.36)&(along(cen)<Lc+.6)
    keepT=T10[~reg];cut=T10[reg];kn=set(tri['i'][keepT].ravel());cu=set(tri['i'][cut].ravel());bd=[i for i in cu if i in kn or inv.get(i,i)==i and isc[min(i,nm0-1)] or i<nm0 or abs(pos(i)[1]-134.85)<.35 or pos(i)[1]-119.43>(pos(i)[0]-99.83)/.215-.1*0 and pos(i)[0]>99.8]
    snode={}
    def sn(i):
        if i not in snode: snode[i]=old(i) if i<nm0 else node(X[i],0.,0,LV)
        return snode[i]
    TR=[(*[sn(i) for i in t['i']],*t['d']) for t in tri[keepT]]
    bp=[sn(i) for i in bd];pts=[XX[i][:2] for i in bp];ids=list(bp);ties=[]
    for b in range(1,5):
        for q in NMK[b][:-1][1::2]:
            if min(np.hypot(*(np.array(pts)-XX[q][:2]).T))>.6: j=node(XX[q],0.);ids.append(j);pts.append(XX[q][:2]);ties.append((q,j,b))
    for y in [(Yb[i]+Yb[i+1])/2 for i in range(4)]:
        for t in np.linspace(0,1,9)[1:-1]:
            a0=web(y)[0];a1=np.interp(y,Yb,[X[i,0] for i in ext]);p=np.array([a0+(a1-a0)*t,y])
            if min(np.hypot(*(np.array(pts)-p).T))>.7: j=node([*p,zc],0.);ids.append(j);pts.append(p)
    pts=np.array(pts);poly=[A,B,[91.43,134.85],[95.06,134.85],[99.07,134.7],[103.08,134.55],X[ext[4],:2],X[ext[3],:2],X[ext[2],:2],X[ext[1],:2],X[ext[0],:2]]
    from matplotlib.path import Path
    Dl=Delaunay(pts+1e-5*np.random.default_rng(2).normal(size=pts.shape)).simplices;ctr=pts[Dl].mean(1);ok=Path(np.array(poly)).contains_points(ctr)&(ctr[:,1]>122.36);d0=tri['d'][T10[0]].copy();
    for t in Dl[ok]:
        a,b,c=pts[t]
        if abs(cr2(b-a,c-a))>.08: TR.append((*[ids[i] for i in t],0,1,*d0[2:]))      # ribs run north-south across these beams
    TA=np.array([.5*abs(cr2(XX[t[1]][:2]-XX[t[0]][:2],XX[t[2]][:2]-XX[t[0]][:2])) for t in TR]);qs=4100.
    for t,a in zip(TR,TA):
        for i in t[:3]: WW[i]+=qs*a/3
    nstruct=len(XX)
    # --- connector duplicates
    CN=[];last=lambda e:e
    for q in dup: dup[q]=node(X[q],0.,0,-1)
    EL=[tuple(dup[z[1]] if isinstance(z,tuple) and z[0]=='d' else z for z in e) for e in EL]
    ncol={}
    for b,e_ in enumerate(ext): ncol[b]=node([*X[e_,:2],zc],0.,0,-1)
    EL=[tuple(ncol[z[1]] if isinstance(z,tuple) else z for z in e) for e in EL]
    con=cn[(cn['i'][:,3]!=3)];
    c2=[c for c in con if c['i'][0]==ext[0] and c['i'][3]==2] or [c for c in con if c['i'][3]==2 and flo[c['i'][0]]==LV]
    for c in con:
        if c['i'][1] in dup and c['i'][2] in emap: CN.append((old(c['i'][0]),dup[c['i'][1]],emap[c['i'][2]],c['i'][3],LV,*c['d']))
    for b,e_ in enumerate(ext):
        ei=[k for k,bb in newb if bb==b][-1];CN.append((old(e_),ncol[b],ei,2 if b<4 else 0,LV,*(c2[0]['d'] if b<4 else (4*200e3*1.2,.114,.14))))
    for c in cn[(cn['i'][:,3]==3)]:
        a,n=c['i'][0],c['i'][1]
        if a in N and n in snode and c['i'][2] in emap: CN.append((N[a],snode[n],emap[c['i'][2]],3,LV,*c['d']))
    dn1,dn2=node([0,0,60.],0,1,-1),node([1,0,60.],0,1,-1);dummy=addel(dn1,dn2,rec(r12,1.));EL[dummy]=EL[dummy][:20+0]+(0.,)+EL[dummy][21:]
    for q,j,b in ties: ei=[k for k,bb in newb if bb==b];ee=min(ei,key=lambda k:min(np.hypot(*(XX[EL[k][0]]-XX[q])[:2]),9));CN.append((q,j,ee,3,LV,152e3*2*np.hypot(*(XX[NMK[b][1]]-XX[NMK[b][0]])[:2]),.01,0))
    k30=[i for i in bd if i>=nm0 and abs(pos(i)[1]-122.36)<.03 and side(pos(i))<-.4 and i in snode]
    for i in k30:
        q=min(NMK[0][:-1],key=lambda n:abs(XX[n][0]-pos(i)[0]));ei=[k for k,bb in newb if bb==0];ee=min(ei,key=lambda k:abs(XX[EL[k][0]][0]-pos(i)[0]));CN.append((q,snode[i],ee,3,LV,152e3*2.05,.01,0))
    # --- shell girder
    g0=13.24*IN;gl=531.6*IN;x_=[0.,.035,.072,.108,.145,.185,.23,.285,.35,.43,.52,.62];x_+=list(np.arange(.75,gl-.75,.125));x_+=list(gl-np.array([.62,.5,.4,.31,.235,.17,.108,.055,0.]));x_=np.array(x_)
    xb=[along(web(y))-g0 for y in Yb];xw=along([85.46,127.])-g0
    for t in xb+[xw]: k=np.argmin(abs(x_-t));x_[k]=t
    nf,nw=8,11;GX,Q,Bi,Ti,Wb,xs_,ys_,zs_=ibeam(0,0,D_,BF,TF,TW,nf,nw,xs=x_);sB=len(XX)
    n_=np.array([np.cos(np.radians(77.63)),np.sin(np.radians(77.63))]);s_=np.array([-n_[1],n_[0]])            # column 79: face normal, west
    w_corner=lambda off:((u*g0+nrm*(off+BF/2))@s_);off=(8.945*IN-clear*IN)-w_corner(0.);off/=nrm@s_       # girder offset that leaves the drawn clearance to the west side plate
    zg=zc;gp=lambda p:[*(A+u*(g0+p[0])+nrm*off+nrm*p[1]),zg+p[2]]
    for p in GX: node(gp(p),0.,0,-2)
    ghosts=np.where(gird)[0];gal=np.array([along(mid[e])-g0 for e in ghosts]);seg=lambda x:int(np.argmin(abs(gal-x)));QQ=[];fyg=345e6
    if s is not None: fyg*=1
    for a,b,c,d,z,t in Q: QQ.append((a+sB,b+sB,c+sB,d+sB,z,seg(GX[[a,c],0].mean()),t,fyg))
    if stiff:
        kz=int(round(18*IN/(zs_[1]-zs_[0])))
        for sg in(-1,1):
            js=[nf//2+sg*j for j in range(0,nf//2+1)];g=np.zeros((len(js),kz+1),int)
            for a,j in enumerate(js):
                for k in range(kz+1): g[a,k]=Bi(1,j)+sB if k==0 else Wb(1,k)+sB if a==0 else node(gp((x_[1],ys_[j],zs_[k])),0.,0,-2)
            for a in range(len(js)-1):
                for k in range(kz): QQ.append((g[a,k],g[a+1,k],g[a+1,k+1],g[a,k+1],3,seg(0),.75*IN,248e6))
    for q in QQ:
        p=[XX[i] for i in q[:4]];ar=.5*np.linalg.norm(np.cross(p[2]-p[0],p[3]-p[1]))
        for i in q[:4]: WW[i]+=ar*q[6]*77010/4
    # slab line over the girder rests on the top flange
    gt=[i for i in snode if i>=nm0 and abs(side(pos(i)))<.7 and .3<along(pos(i))<Lc-.3 and nms is not None and ((em[gird]==inv[i]).any())]
    for i in gt:
        k=int(np.argmin(abs(x_-(along(pos(i))-g0))));tr=1.6;CN.append((sB+Ti(k,nf//2),snode[i],dummy,3,LV,187e3*tr if studs else 1.,.01 if studs else .005,0))
    # --- bolts
    BO=[];zb=zg+(D_-.599)/2;gax=[*u,0.];e_z=np.eye(3)
    def bolt(a,b,grp,pa,pb,ax,cap,dmax,slot,kout=2e7): BO.append((a,b,grp,*(np.asarray(pa)-XX[a]),*(np.asarray(pb)-XX[b]),*ax,cap,dmax,slot,kout))
    AB=200e3
    for b,y in enumerate(Yb):
        k=int(np.argmin(abs(x_-xb[b])));nn=6 if b<4 else 4;zz=zg+zs_;best=np.argsort(abs(zz-(zb if b<4 else zg+(D_-.525)/2)))[:nn]
        for j in best: w=sB+Wb(k,j);p=np.array([*(XX[NMK[b][0]][:2]),XX[w][2]]);bolt(NMK[b][0],w,b,p,p,gax,AB,.008,.0016)
    lo=[i for i in steel if flo[i]==LV and np.hypot(X[i,0]-85.46,X[i,1]-127.)<.3]
    if lo:
        k=int(np.argmin(abs(x_-xw)))
        for j in np.argsort(abs(zs_-.2))[:3]: w=sB+Wb(k,j);p=np.array([*XX[N[lo[0]]][:2],XX[w][2]]);bolt(N[lo[0]],w,9,p,p,gax,AB,.008,.0016)
    up=[0,0,1.];kb=3
    for j in(nf//2-2,nf//2+2):
        q=sB+Bi(kb,j);bolt(N[n79],q,20,XX[q],XX[q],up,AB,.008,.0016);q=sB+Ti(kb,j);bolt(N[n79],q,21,XX[q],XX[q],up,AB,.008,.008)
        kk=len(x_)-3;q=sB+Bi(kk,j);bolt(N[n44],q,22,XX[q],XX[q],up,AB,.008,.0016);q=sB+Ti(kk,j);bolt(N[n44],q,23,XX[q],XX[q],up,AB,.008,.0016)
    # --- rigid contact boxes
    e3=lambda a:[*a,0.];zf=zg-D_/2;BX=[]
    def box(c,i,ctr,ax1,ax2,hx,hy,z0,z1): o=np.array([*ctr,(z0+z1)/2])-XX[c];BX.append((c,i,*o,*e3(ax1),*e3(ax2),0,0,1,hx,hy,(z1-z0)/2))
    C=N[n79];F=11.21*IN
    box(C,0,A+u*(g0-2*IN*1.0+8.25*IN/2-.15)+nrm*off,u,nrm,8.25*IN/2+.15,seat*IN/2,zf-1*IN,zf)      # seat
    box(C,1,A+n_*F/2,n_,s_,F/2,8.945*IN,zf-.4,zg+.7)                       # column flange face
    if sideplate:
        box(C,2,A+s_*(9.945*IN),n_,s_,13*IN,1*IN,zf-.4,zg+.7);box(C,3,A-s_*(9.945*IN),n_,s_,13*IN,1*IN,zf-.4,zg+.7)
    if backstop: box(C,4,A+n_*14*IN,n_,s_,1*IN,9.44*IN,zf-15*IN,zf-1*IN)     # 2 x 14 x 18 7/8 support plate, one inch below the seat surface
    C=N[n44];e44=A+u*(g0+gl)+nrm*off
    box(C,10,e44-u*.02,u,nrm,.12,8*IN,zf-1.5*IN,zf);box(C,11,e44+u*(2*IN+.15),u,nrm,.15,.3,zf-.3,zg+.6)
    for sg in(-1,1): box(C,12,e44+u*.05+nrm*sg*(BF/2+1*IN+.05),u,nrm,.12,.05,zf-.3,zg+.6)
    if len(BX)<9: pass
    mon=[sB+Bi(0,nf//2),sB+Bi(0,nf),sB+Ti(0,nf//2),sB+Bi(len(x_)-1,nf//2),sB+Bi(len(x_)-1,nf),sB+Ti(len(x_)-1,nf//2)];cs=[];ct=[]
    for i in range(sB,len(XX)):
        a=(np.array(XX[i][:2])-A)@u-g0
        if (a<.55 or a>gl-.45) and i not in mon: cs.append(i);ct.append(TF/2 if abs(abs(XX[i][2]-zg)-(D_-TF)/2)<1e-3 else 0.)
    CNn=mon+cs;CT=[TF/2]*6+ct
    # --- temperatures
    XXa=np.array(XX);res={}
    nT=None
    if nist:
        f_=np.r_[np.linspace(0,1,25),np.ones(int(hold*24)),np.linspace(1,0,25)[1:] if cool else []];nT=len(f_);he=[k for k,_ in newb];TE=np.zeros((nT,len(he),4));TE[...,:3]=(20+(beamT-20)*f_)[:,None,None];TE[...,3]=20;TJ=np.zeros((nT,len(ghosts),3));TJ[:]=(20+(girdT-20)*f_)[:,None,None];hs=[];TS=np.zeros((nT,0,5));kw=dict(dTs=10.,rate=rate or 60.)
    else:
        import fire_case as fire2
        emn=np.array([(e[0],e[1]) for e in EL]);rl=np.array([e[2] for e in EL]);pe=dict(P);Xg=np.vstack([XXa]);fg=np.array(FL);fg=np.where(fg<0,LV,fg)
        em_=np.vstack([emn,np.zeros((len(ghosts),2),int)]);xg=[];base=len(Xg)
        for j,e in enumerate(ghosts): xg+=[X[em[e,0]],X[em[e,1]]];em_[len(emn)+j]=[base+2*j,base+2*j+1]
        es_=[P['es'][m_] if m_ is not None else None for m_ in meta];i24,i21,i12=P['es'][bl],P['es'][q21],P['es'][q12];nb={k for k,_ in newb};bb=dict(newb)
        es_=[e if e is not None else(i24 if k in nb and bb[k]<4 else i21 if k in nb else i12) for k,e in enumerate(es_)]+[P['es'][e] for e in ghosts]
        perN=np.zeros(base+len(xg),bool)
        for i,j in N.items():
            if i<nm0: perN[j]=P['per'][i]
        pe.update(X=np.vstack([Xg,np.array(xg)]),em=em_,role=np.r_[rl,np.ones(len(ghosts),int)],es=np.array(es_),flo=np.r_[fg,np.full(len(xg),LV)],per=perN,tri=np.array([t[:3] for t in TR]))
        cap={};fire2.case=lambda path,**k:cap.update(k);fire2.make('x',dict({k:v for k,v in s.items() if k not in('move','gcap','bcap','scold')},floors=[12]),pe,[0])
        he=np.asarray(cap['he']);TE=cap['TE'];gh=he>=len(emn);TJ=np.full((len(TE),len(ghosts),3),20.);
        for a,j in enumerate(np.where(gh)[0]): TJ[:,he[j]-len(emn)]=TE[:,j,:3]
        TE=TE[:,~gh];he=he[~gh];hs=cap['hs'];TS=cap['TS']
        if s.get('gcap'): TJ=np.minimum(TJ,s['gcap'])
        if s.get('bcap'): TE=np.minimum(TE,s['bcap'])
        if s.get('scold'): TS=np.full_like(TS,20.)
        nT=len(TE);kw={k:cap[k] for k in('conn','fy','load','slab','weld','flb')};kw.update(dTs=fire2.DT,rate=rate or 70.)
    if walls=='v2' and s is not None:
        F_=np.load(s['move'],allow_pickle=True).item()
        xy=P['X'];cols=[i for i in F_['idx'] if flo[i]==LV];ii=[i for i in N if i<nm0 and flo[i] in(LV-1,LV+1)];pm=np.array([N[i] for i in ii]);tw=lambda i:[k for k in F_['idx'] if np.hypot(*(xy[k,:2]-xy[i,:2]))<.4]
        U=np.stack([np.mean([F_['u'][:,F_['idx'][k]] for k in tw(i)],0) for i in ii],1);g=np.exp(-((F_['t'][:,None]-F_['t'][None])/20.)**2);g/=g.sum(1,keepdims=True);U=np.einsum('ab,bcd->acd',g,U);U-=U[:1];tt=np.arange(nT)*kw['dTs'];Ui=np.stack([[np.interp(tt,F_['t'],U[:,a,c]) for c in range(3)] for a in range(len(ii))],0).transpose(2,0,1)
        with open(f'r/{name}.mv','wb') as f:np.array([len(pm),nT],'i4').tofile(f);pm.astype('i4').tofile(f);Ui.astype('f4').tofile(f)
    elif os.path.exists(f'r/{name}.mv'): open(f'r/{name}.mv','wb').write(b'')
    if walls=='rigid':
        for e in ext[:4]: FX[N[e]]=1
        FX[N[ext[4]]]=1;FX[N[n44]]=1;FX[N[n79]]=1
    write(f'r/{name}.mesh',XXa,WW,FX,FL,EL,TR,CN,nstruct);wshell(f'r/{name}.sh',QQ,BO,BX,CNn,CT,TJ)
    kw.update(opts or {});case(f'r/{name}.case',TE=TE,TS=TS,he=he,hs=hs,mon=[N[n79],N[n44],NMK[0][8],NMK[3][8]],dt=dt,aG=2.,tHeat=3.,tEnd=60,dynmax=2.,outdt=.5,aH=2.,**kw)
    np.savez(f'r/{name}.npz',A=A,u=u,nrm=nrm,n=n_,s=s_,sB=sB,nq=len(QQ),Q=np.array([q[:6] for q in QQ]),X=XXa,mon=mon,ext=[N[e] for e in ext],n79=N[n79],n44=N[n44],xb=xb,box=np.array(BX),EL=np.array([(e[0],e[1],e[2]) for e in EL]),newb=np.array(newb),TJ=TJ,TR=np.array([t[:3] for t in TR]),nmk0=[q[0] for q in NMK])
    if name=='chk' or os.environ.get('VERB'): print(name,'nodes',len(XX),'el',len(EL),'tri',len(TR),'area',round(TA.sum()),'conn',len(CN),'quads',len(QQ),'bolts',len(BO),'boxes',len(BX),'girder nodes under slab',len(gt),'ties',len(ties),'k30',len(k30),'offset mm',round(off*1e3,1),'W MN',round(sum(WW)/1e6,2))
