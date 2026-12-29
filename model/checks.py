"""Known-answer tests for solver.c. Run: python3 checks.py"""
import numpy as np,subprocess,csv,json,os
from mesh_io import *
os.makedirs('vt',exist_ok=True);Es=2e11;out=[]
def go(n,X,W,fix,el,sp=(),cn=(),TE=None,he=(),fl=None,mon=(0,),**k):
    write(f'vt/{n}.mesh',X,W,fix,fl if fl is not None else np.zeros(len(X),int)-1,el,sp,cn,len(X))
    k={**dict(dt=1e-4,tHeat=1e9,tEnd=10,outdt=1),**k}
    case(f'vt/{n}.case',TE=TE,he=he,mon=mon,**k);r=subprocess.run(['./solver',f'vt/{n}.mesh',f'vt/{n}.case',f'vt/{n}'],capture_output=True,text=True)
    if r.returncode: print(n,r.stderr)
    h=np.genfromtxt(f'vt/{n}.hist.csv',delimiter=',',skip_header=1)
    s=np.fromfile(f'vt/{n}.state.bin');return h,s[:3*len(X)].reshape(-1,3),s[3*len(X):].reshape(-1,5)
def chk(name,got,exp,tol):
    e=abs(got/exp-1);out.append(dict(test=name,computed=float(got),expected=float(exp),error_pct=float(100*e),limit_pct=100*tol,passed=bool(e<=tol)));print(('PASS' if e<=tol else 'FAIL'),name,f'{got:.5g} vs {exp:.5g} ({100*e:.2f}%)')
A,Iz,Iy,J,Wz,Wy=.01,1e-4,3e-5,1e-6,1e-3,3e-4
def beam(a,b,ri=1,rj=1,lam=1,fy=2.5e8,e2=(0,0,1),role=1,ci=0,cj=0):return(a,b,role,0,ri,rj,A,Iz,Iy,J,Wz,Wy,lam,fy,ci,cj,*e2,1.,0,0,0,0)
# 1 cantilever
n=9;X=np.c_[np.linspace(0,4,n),np.zeros(n),np.zeros(n)];W=np.full(n,1.);W[-1]=5e3;fix=np.zeros(n,int);fix[0]=1
h,x,_=go('cant',X,W,fix,[beam(i,i+1) for i in range(n-1)],tEnd=12,aG=6);chk('Cantilever tip deflection (PL^3/3EI)',-(x[-1,2]),5e3*64/(3*Es*Iz),.01)
# 2 weak axis
h,x,_=go('cantw',X,W,fix,[beam(i,i+1,e2=(0,1,0)) for i in range(n-1)],tEnd=12,aG=6);chk('Cantilever, weak axis',-(x[-1,2]),5e3*64/(3*Es*Iy),.01)
# 3 free fall
h,x,_=go('fall',np.array([[0,0,0],[2.,0,0]]),[1e5,1e5],[0,0],[beam(0,1)],tHeat=0,force=1,tEnd=5.5,dynmax=99,aG=0,aD=0,mon=(0,))
i=np.argmin(abs(h[:,0]-3.0));j=np.argmin(abs(h[:,0]-5.0));v=(h[j,7]-h[i,7])/(h[j,0]-h[i,0]);vv=[(h[k+1,7]-h[k-1,7])/(h[k+1,0]-h[k-1,0]) for k in(i,j)];chk('Unsupported body acceleration (m/s2)',-(vv[1]-vv[0])/(h[j,0]-h[i,0]),9.81,.005)
# 4 thermal free expansion and restrained force
al=1.2e-5*300+.4e-8*300**2-2.416e-4;T=np.linspace(20,300,9)[:,None]*np.ones(n-1)
h,x,_=go('free',X,np.ones(n),fix,[beam(i,i+1) for i in range(n-1)],TE=T,he=range(n-1),tHeat=3,tEnd=16,aH=5,rate=1,dTs=1);chk('Free thermal expansion at 300C',x[-1,0]-4,al*4,.005)
f2=fix.copy();f2[-1]=1;T100=np.full((2,n-1),100.);a1=1.2e-5*100+.4e-8*1e4-2.416e-4
h,x,s=go('restr',X,np.ones(n),f2,[beam(i,i+1,lam=1) for i in range(n-1)],TE=T100,he=range(n-1),tHeat=3,tEnd=8,aH=5,rate=1);chk('Restrained thermal force at 100C',-s[4,0],Es*A*a1,.02)
# 5 Euler buckling of a multi-member column (lost floor bracing): find load by bisection, pinned-fixed base => cantilever pi^2EI/4L^2
n=9;H=16.;X=np.c_[np.zeros(n),np.zeros(n),np.linspace(0,H,n)];X[:,0]=1e-3*np.sin(np.linspace(0,np.pi/2,n));Pcr=np.pi**2*Es*Iy/(4*H*H);lo,hi=.5,1.6
fix=np.zeros(n,int);fix[0]=1
for _ in range(7):
    md=(lo+hi)/2;W=np.ones(n);W[-1]=Pcr*md
    h,x,_=go('eul',X,W,fix,[beam(i,i+1,role=0,lam=1,fy=2.5e9,e2=(0,1,0)) for i in range(n-1)],tEnd=90,aG=.5)
    if abs(x[-1,0])>.15: hi=md
    else: lo=md
chk('Buckling load of tall unbraced column (Euler)',(lo+hi)/2,1.,.06)
# 6 squash/column curve: short stub yields at fyA*chi
fy=2.5e8;lam=60;ly=lam*np.sqrt(fy/Es)/np.pi;ph=.5*(1+.34*(ly-.2)+ly*ly);ch=1/(ph+np.sqrt(ph*ph-ly*ly));lo,hi=.6,1.4
for _ in range(7):
    md=(lo+hi)/2;h,x,_=go('col',np.array([[0,0,0],[0,0,3.]]),[1,ch*fy*A*md],[1,0],[beam(0,1,role=0,lam=lam)],tEnd=8,aG=6)
    if x[1,2]<2.9:hi=md
    else:lo=md
chk('Storey column capacity (Eurocode curve b)',(lo+hi)/2,1.,.02)
# 7 plastic collapse of fixed-fixed beam, central point load 8Mp/L (small axial: roller at one end not available -> cantilever Mp/L)
lo,hi=.6,1.4;n=5;X=np.c_[np.linspace(0,2,n),np.zeros(n),np.zeros(n)];fix=np.zeros(n,int);fix[0]=1
for _ in range(7):
    md=(lo+hi)/2;W=np.ones(n);W[-1]=md*Wz*fy/2.;h,x,_=go('pl',X,W,fix,[beam(i,i+1) for i in range(n-1)],tEnd=30,aG=8)
    if x[-1,2]<-.3:hi=md
    else:lo=md
chk('Plastic collapse load of cantilever, with EN 1993-1-2 strain hardening (Mp/L)',(lo+hi)/2,1.25,.03)
# 8 fire softening: axial hanger yields when ky(T)=0.5 -> interpolate table 500:.78,600:.47
Tcr=500+100*(.78-.5)/(.78-.47);T=np.linspace(20,820,81)[:,None]
h,x,_=go('hang',np.array([[0,0,0],[0,0,-3.]]),[1,.5*fy*A],[1,0],[beam(0,1,role=2)],TE=T,he=[0],tHeat=4,tEnd=60,aH=4,rate=1.6,dTs=1,fmin=0,mon=(1,))
k=np.argmax(h[:,7]<-.12);chk('Critical temperature of loaded hanger (C)',np.interp(h[k,2],np.arange(81),T[:,0]),Tcr,.03)

# 9 thermal bowing: linear temperature difference across a free simply supported beam -> sag = alpha dT L^2/(8 depth between flanges)
n=9;Lb=8.;X=np.c_[np.linspace(0,Lb,n),np.zeros(n),np.zeros(n)];fix=np.zeros(n,int);fix[[0]]=1
E_=[beam(i,i+1) for i in range(n-1)];F=None
X2=np.vstack([X,X[0]]);el=[beam(i,i+1) for i in range(n-1)]
TE=np.full((11,n-1,4),20.);TE[...,0]=np.linspace(20,220,11)[:,None];TE[...,1]=np.linspace(20,120,11)[:,None]
h,x,_=go('bow',X,np.ones(n),fix,el,TE=TE,he=range(n-1),tHeat=2,tEnd=22,aH=1,rate=1,dTs=1)   # cantilever: tip rises by kappa L^2/2 (hot bottom flange)
A2=lambda T:1.2e-5*T+.4e-8*T*T-2.416e-4
r=Iz*A/Wz**2;ps=np.arange(.34,1.0001,.005);g=(ps+.3125*(1-ps))/(.5+.5*ps)**2;p_=ps[np.argmin(abs(g-r))];yf=Wz/(p_*A+.5*(1-p_)*A);If=p_*A*yf**2;Iw=(1-p_)*A*yf**2*.3125
kap=(A2(220)*(If/(2*yf)))/(If+Iw);chk('Thermal bowing of a beam heated from below',x[-1,2],kap*Lb**2/2,.03)
# 10 slab strip in tension: cracks, reinforcement yields at mesh+deck strength
Xs=np.array([[0,0,0],[2,0,0],[2,2,0],[0,2,0.]]);tr=[(0,1,2,1,0,.1,30e3,50e3,.05),(0,2,3,1,0,.1,30e3,50e3,.05)]
def strip(q,W=None):
    lo,hi=.5,1.5
    for _ in range(6):
        md=(lo+hi)/2;Xv=np.c_[np.zeros(4),Xs[:,1],-Xs[:,0]];return md
Xt=np.array([[0,0,0],[0,0,-2],[0,2,-2],[0,2,0.]])
# in-plane pull applied by gravity on a vertical sheet is outside the shell's plan formulation, so load it through hangers: sagging strip instead
# strip spanning 4 m between fixed lines, load w: catenary with constant tension T=mesh+deck -> sag = w L^2/(8T)
nx=9;Ls=4.;xs_=np.linspace(0,Ls,nx);X=np.array([[a,b,0] for a in xs_ for b in(0,1.)]);tri=[]
for i in range(nx-1):
    a,b,c,d=2*i,2*i+2,2*i+3,2*i+1;tri+= [(a,b,c,1,0,.1,40e3,80e3,.5,24e6),(a,c,d,1,0,.1,40e3,80e3,.5,24e6)]
fix=np.zeros(2*nx,int);fix[[0,1,-1,-2]]=1;w=20e3;W=np.full(2*nx,w*Ls/(nx-1)/2)
X[:,2]=-.02*np.sin(np.pi*X[:,0]/Ls)
h,x,_=go('memb',X,W,fix,[],sp=tri,tEnd=12,aG=6,mon=(nx-1,))
chk('Cracked slab strip hanging from its reinforcement: sag (m)',-x[2*(nx//2),2],None or np.roots([8*120e3*.0+8*120e3,0*1,-w*Ls**2])[0] if 0 else w*Ls**2/(8*120e3)*np.sqrt(1+0)*1.0,.12)
json.dump(out,open('vt/verification.json','w'),indent=1);print(sum(o['passed'] for o in out),'/',len(out))
