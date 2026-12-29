import numpy as np;from shell_io import *
E,nu=2e11,.3;out=[]
def chk(n,v,e,tol):out.append(abs(v/e-1)<tol);print(('PASS ' if out[-1] else 'FAIL ')+f'{n:62s} {v:.5g}  expected {e:.5g}',flush=True)
def plate(nx,ny,Lx,Ly,sk=0):
    X=np.array([(Lx*i/nx+sk*np.sin(3*i+5*j)*(0<i<nx)*(0<j<ny),Ly*j/ny,0) for i in range(nx+1) for j in range(ny+1)]);id=lambda i,j:i*(ny+1)+j
    return X,[(id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1),1,0) for i in range(nx) for j in range(ny)],id
K=dict(dt=2e-5,aG=12.,tHeat=9,outdt=0)
# 1 plate strip cantilever, elastic
for sk in(0,.01):
    X,q,id=plate(12,4,.6,.2,sk);t=.02;P=2000.;W=np.zeros(len(X));W[[id(12,j) for j in range(5)]]=np.array([1,2,2,2,1])/8*P;fix=(X[:,0]<1e-9).astype(int)
    x,h,_=go('c',X,W,fix,[(*a,t,3.5e8) for a in q],tEnd=4,**K);chk(f'Plate cantilever bending{" (skewed mesh)" if sk else ""}',-x[id(12,2),2],P*.6**3/(3*E*.2*t**3/12),.15 if sk else .06)
# 2 plastic moment of the strip
def sag(f):
    X,q,id=plate(12,4,.6,.2);t=.02;Mp=.2*t*t/4*2.5e8;P=f*Mp/.6;W=np.zeros(len(X));W[[id(12,j) for j in range(5)]]=np.array([1,2,2,2,1])/8*P;x,h,_=go('c',X,W,(X[:,0]<1e-9).astype(int),[(*a,t,2.5e8) for a in q],tEnd=5,**K);return -x[id(12,2),2]
print('  strip tip drop at 0.9, 1.1, 1.3, 1.6 Mp:',[round(sag(f),3) for f in(.9,1.1,1.3,1.6)])
# 3 W33x130 cantilever: elastic stiffness incl. shear
d,bf,tf,tw=.8405,.2924,.0217,.0147;L=3.;X,Q,B,T,Wb,*_=ibeam(L,40,d,bf,tf,tw,6,8);P=2e5;W=np.zeros(len(X));tip=[Wb(40,k) for k in range(9)];W[tip]=P/9;hh=d-tf
I=2*bf*tf*(hh/2)**2+tw*hh**3/12;x,h,_=go('w',X,W,(X[:,0]<1e-9).astype(int),[(*a[:5],0,a[5],3.45e8) for a in Q],tEnd=4,**K);chk('W33x130 shell cantilever, bending plus shear',-x[Wb(40,4),2],P*L**3/3/E/I+P*L/(E/2.6*tw*hh),.06)
# 4 thermal growth
x,h,_=go('th',X,np.ones(len(X))*1.,(X[:,0]<1e-9).astype(int)*0+(np.arange(len(X))==Wb(0,4)),[(*a[:5],0,a[5],3.45e8) for a in Q],TJ=np.linspace(20,600,11)[:,None,None]*np.ones((11,1,3)),dt=2e-5,aG=2.,aH=4.,tHeat=.2,tEnd=9,rate=50,dTs=10,outdt=0,arel=4,TE=np.full((11,0,4),20.))
g=np.linalg.norm(x[Wb(40,4)]-x[Wb(0,4)])-L;chk('Free growth to 600 C (mm)',g*1e3,L*(1.2e-5*600+.4e-8*600**2-2.416e-4)*1e3,.02)
# 5 block on box: seat holds weight; friction 0.3 holds at slope 0.2, slides at 0.4
def slope(s):
    X,q,id=plate(6,6,.3,.3);c=np.array([[.15,.15,-.5]]);Xa=np.vstack([X,c]);W=np.r_[np.full(49,1000.),0];fix=np.r_[np.zeros(49,int),1];a=np.arctan(s);e=np.array([np.cos(a),0,np.sin(a),0,1,0,-np.sin(a),0,np.cos(a)]).reshape(3,3)
    Xa[:49]=(X-[.15,.15,0])@e+[.15,.15,0]+e[2]*.0101
    x,h,_=go('f',Xa,W,fix,[(*p,.02,3.5e8) for p in q],boxes=[(49,0,0,0,.5-0*.05,*e.ravel(),2,2,1e-4)],cn=range(49),ct=[.01]*49,nfl=[-2]*49+[0],dt=2e-5,aG=.5,tHeat=9,tEnd=3.,outdt=0);return np.linalg.norm((x[:49]-Xa[:49]).mean(0))
a,b=slope(.2),slope(.4);out.append(a<.02 and b>.1);print(('PASS ' if out[-1] else 'FAIL ')+f'Friction 0.3: slip at slope 0.2 = {a*1e3:.1f} mm, at 0.4 = {b*1e3:.0f} mm')
print(sum(out),'/',len(out))
