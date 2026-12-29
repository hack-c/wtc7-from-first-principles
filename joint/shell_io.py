import numpy as np,subprocess,os;os.makedirs('t',exist_ok=True)
import sys;sys.path.insert(0,'../model')
from mesh_io import *
def wshell(path,quads,bolts,boxes,cn,ct,TJ):
    """quads (n1..n4,zone,seg,t,fy); bolts (a,b,grp, oa3,ob3,ax3, cap,dmax,slot,kout); boxes (node,id, o3, e9, half3); TJ [time,seg,(bf,web,tf)]"""
    TJ=np.asarray(TJ,'f4')
    with open(path,'wb') as f:
        np.array([len(quads),len(bolts),len(boxes),TJ.shape[1],TJ.shape[0],len(cn),0,0],'i4').tofile(f)
        for a,ni,nd in((quads,6,2),(bolts,3,13),(boxes,2,15)):
            r=np.zeros(len(a),np.dtype([('i','i4',ni),('d','f8',nd)]))
            if len(a):e=np.array(a,'f8');assert e.shape[1]==ni+nd,e.shape;r['i']=e[:,:ni];r['d']=e[:,ni:]
            r.tofile(f)
        np.asarray(cn,'i4').tofile(f);np.asarray(ct,'f8').tofile(f);TJ.tofile(f)
def go(name,X,W,fix,quads,bolts=(),boxes=(),cn=(),ct=(),TJ=None,nm=0,nfl=None,el=(),**k):
    TJ=np.full((2,1,3),20.) if TJ is None else TJ;write(f't/{name}.mesh',X,W,fix,nfl if nfl is not None else [-2]*len(X),el,[],[],nm)
    c=list(cn)
    while len(c)<6:c.append(0)
    ctt=list(ct)+[0.]*(len(c)-len(ct));bx=list(boxes) or [(0,0,*[0]*3,*np.eye(3).ravel(),1e-9,1e-9,1e-9)]
    wshell(f't/{name}.sh',quads,bolts,bx,c,ctt,TJ);case(f't/{name}.case',**k)
    r=subprocess.run(['./joint_solver',f't/{name}.mesh',f't/{name}.case',f't/{name}'],capture_output=True,text=True,env={**os.environ,'SHELL_':f't/{name}.sh'})
    if r.returncode: print(r.stderr)
    x=np.fromfile(f't/{name}.state.bin')[:3*len(X)].reshape(-1,3);return x,np.genfromtxt(f't/{name}.hist.csv',delimiter=',',skip_header=1),r.stderr
def ibeam(L,nx,d,bf,tf,tw,nf,nw,xs=None):
    """W section along +x, centroid at z=0. returns X, quads (zone 0 bottom flange,1 web,2 top), id functions"""
    xs=np.linspace(0,L,nx+1) if xs is None else np.asarray(xs);nx=len(xs)-1;h=d-tf;X=[];ys=np.linspace(-bf/2,bf/2,nf+1);zs=np.linspace(-h/2,h/2,nw+1);m=nf//2;nn=2*(nf+1)+nw-1
    for x in xs:
        X+=[(x,y,-h/2) for y in ys]+[(x,y,h/2) for y in ys]+[(x,0,z) for z in zs[1:-1]]
    B=lambda i,j:i*nn+j;T=lambda i,j:i*nn+nf+1+j;Wb=lambda i,k:B(i,m) if k==0 else T(i,m) if k==nw else i*nn+2*(nf+1)+k-1;Q=[]
    for i in range(nx):
        for j in range(nf):Q+= [(B(i,j),B(i+1,j),B(i+1,j+1),B(i,j+1),0,tf),(T(i,j),T(i+1,j),T(i+1,j+1),T(i,j+1),2,tf)]
        for k in range(nw):Q.append((Wb(i,k),Wb(i+1,k),Wb(i+1,k+1),Wb(i,k+1),1,tw))
    return np.array(X),Q,B,T,Wb,xs,ys,zs
