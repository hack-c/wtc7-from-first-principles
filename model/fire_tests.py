"""Blind trials: published full-scale floor fire tests, built with the same rules as the towers. python3 fire_tests.py [mesh_div]"""
import numpy as np,subprocess,json,sys,os,collections as C
from scipy.spatial import Delaunay
from mesh_io import *
import heat
IN=.0254;TIE=os.environ.get('TIE')=='1'
#        A        I33      I22     J       Z33     Z22     d     bf     tf     tw
S={'305x165UB40':(51.3e-4,8503e-8,764e-8,14.7e-8,623e-6,142e-6,.3034,.165,.0102,.006),'356x171UB51':(64.9e-4,14136e-8,968e-8,23.8e-8,896e-6,174e-6,.355,.1715,.0115,.0074),
'610x228UB101':(129e-4,75780e-8,2915e-8,77e-8,2881e-6,400e-6,.6026,.2276,.0148,.0105),'254x254UC89':(113e-4,14268e-8,4857e-8,102e-8,1224e-6,575e-6,.2603,.2563,.0173,.0103),
'W16x31':(5.89e-3,1.561e-4,5.16e-6,1.92e-7,8.85e-4,1.152e-4,.403,.140,.0112,.007),'W18x35':(6.645e-3,2.123e-4,6.37e-6,2.11e-7,1.09e-3,1.32e-4,.450,.152,.0108,.0076),'W12x106':(2.013e-2,3.883e-4,1.253e-4,3.8e-6,2.687e-3,1.231e-3,.327,.310,.0251,.0155)}
def floor(name,bx,by,sec,prim,prim2,colsec,load,t,mesh,wu,deck,heated,peak,tpk,prot=None,light=True,div=6,fy=300e6,cap2=470e3,capc=470e3,stud2=1.1e6,H=4.,rate=30,colW=0,dt=5e-4,bfT=None,Tg=None,edges_wall=False,mon=None,space=3.0,cool=60.,slabf=1,contin=(),edge=1.,prim_f=1.,fc=40e6,fyp=None):
    xs=np.r_[0,np.cumsum(bx)];ys=np.r_[0,np.cumsum(by)];X=[];ix={}
    def nd(x,y,z=0.):
        k=(round(x,3),round(y,3),z)
        if k not in ix: ix[k]=len(X);X.append((x,y,z))
        return ix[k]
    yl=np.unique(np.round(np.concatenate([np.linspace(a,b,int(round((b-a)/space))+1) for a,b in zip(ys,ys[1:])]),3));E=[]
    col={(round(x,3),round(y,3)) for x in xs for y in ys}
    for y in yl:
        for a,b in zip(xs,xs[1:]):
            p=[nd(q,y) for q in np.linspace(a,b,div+1)];oc=(round(a,3),round(y,3)) in col
            E+=[(u,v,'sec',i==0,i==div-1,oc,sec) for i,(u,v) in enumerate(zip(p,p[1:]))]
    for x in xs:
        for a,b in zip(ys,ys[1:]):
            q=yl[(yl>=a-1e-6)&(yl<=b+1e-6)];q=np.unique(np.r_[q,(q[1:]+q[:-1])/2]);p=[nd(x,v) for v in q];s=prim if b-a<7 else prim2
            E+=[(u,v,'prim',i==0,i==len(p)-2,True,s) for i,(u,v) in enumerate(zip(p,p[1:]))]
    nf=len(X)
    # slab nodes between beams, so the slab can sag between them
    for a,b in zip(yl,yl[1:]):
        for x0,x1 in zip(xs,xs[1:]):
            for q in np.linspace(x0,x1,div+1): nd(q,(a+b)/2)
    ns=len(X)
    for x,y in col: E.append((nd(x,y,-H),nd(x,y),'col',0,0,0,colsec))
    X=np.array(X);N0=len(X);D=Delaunay(X[:ns,:2]+1e-5*np.random.default_rng(1).normal(size=(ns,2)));T=[q for q in D.simplices];tri=[];W=np.zeros(N0)
    u=lambda q:(X[q[1],:2]-X[q[0],:2],X[q[2],:2]-X[q[0],:2])
    TT=[]
    for q in T:
        a,b=u(q);A=.5*abs(a[0]*b[1]-a[1]*b[0])
        if A<.05: continue
        W[q]+=A*load/3;TT.append(q);tri.append((*q,0,1,t,mesh,deck,wu,fc))    # ribs run along y, across the secondary beams
    TT=np.array(TT);el=[];cn=[];Xn=list(X);kind=[]
    for i,(a,b,k,e0,e1,oc,sc) in enumerate(E):
        s=S[sc];ab=[a,b];rig=[1,1];cap=[0,0];L=np.linalg.norm(X[a]-X[b])
        if k!='col':
            for j,(n_,en) in enumerate(((a,e0),(b,e1))):
                if not en: continue
                if k=='sec' and not oc: rig[j]=0;cap[j]=cap2
                else: m=len(Xn);Xn.append(X[n_]);ab[j]=m;rig[j]=0;cn.append((n_,m,i,0,0,capc,.1,.1))
        e2=(0,1,0) if k=='col' else (0,0,1);rm=np.sqrt(s[2]/s[0]);lam=(.8*L if k=='col' else L)/rm;st=stud2 if k=='sec' else 0
        el.append((*ab,0 if k=='col' else 1,0,*rig,s[0],s[1],s[2],s[3],s[4],s[5],lam,fy if k=='sec' or not fyp else fyp,*cap,*e2,s[6]*s[9],st,s[6]/2+t*.9 if st else 0,0,0));kind.append(k)
    W=np.r_[W,np.zeros(len(Xn)-N0)];fix=np.zeros(len(Xn),int);fix[[ix[k] for k in ix if k[2]==-H]]=1
    # restraint of the upper frame: column tops held in plan by the braced building is supplied by the surrounding cold bays
    if TIE: write(f'vt/{name}.mesh',np.array(Xn),W,fix,[0]*N0+[-1]*(len(Xn)-N0),el,tri,cn,N0)
    else:
        ic=np.zeros(len(Xn),bool);ic[[ix[k] for k in ix if (k[0],k[1]) in col]]=1;a_=loosen(np.array(Xn),W,W*0,fix,[0]*N0+[-1]*(len(Xn)-N0),el,tri,cn,N0,[0],ic,lambda e:(250e3,.01));write(f'vt/{name}.mesh',*a_[:8])
    x0,x1,y0,y1=heated;c=np.array([(X[a]+X[b])/2 for a,b,*_ in E]);ins=(c[:,0]>=x0-.01)&(c[:,0]<=x1+.01)&(c[:,1]>=y0-.01)&(c[:,1]<=y1+.01)
    kd=np.array(kind);he=np.where(ins&(kd!='col'))[0];tc=X[TT][:,:,:2].mean(1);hs=np.where((tc[:,0]>x0)&(tc[:,0]<x1)&(tc[:,1]>y0)&(tc[:,1]<y1))[0]
    tm=np.arange(0,tpk+cool+.1,1.)
    dim=[S[E[i][6]][6:10] for i in he];on_edge=np.array([(kd[i]=='sec' and(abs(c[i,1]-y0)<.02 or abs(c[i,1]-y1)<.02))or(kd[i]=='prim' and(abs(c[i,0]-x0)<.02 or abs(c[i,0]-x1)<.02)) for i in he])
    if Tg is None:   # find the gas curve that gives the measured peak bottom-flange temperature of the interior beam (the test's input, not its answer)
        i0=[j for j,i in enumerate(he) if kd[i]=='sec'][0]
        def gas(p): return 20+(p-20)*np.where(tm<tpk,np.minimum(1,(tm/tpk)**.45),np.exp(-(tm-tpk)/25))
        lo,hi=300,1300
        for _ in range(12):
            md=(lo+hi)/2;o=heat.steel_run(gas(md)[:,None],[dim[i0]],[0],.13,np.array([True]))
            if o[:,0,0].max()<peak:lo=md
            else:hi=md
        Tg=gas(md)
    G=np.repeat(Tg[:,None],len(he),1);dp=np.zeros(len(he)) if prot is None else np.array([prot(kd[i],on_edge[j]) for j,i in enumerate(he)])
    sl=heat.slab_run(Tg[:,None],t,light=light);st=heat.steel_run(G,dim,dp,.13,np.ones(len(he),bool),expo=np.where(on_edge&(edge==1.),.6,1.),slabT=np.repeat(sl[:,0,1:2]*0+sl[:,0,:1],len(he),1))
    fc=np.where(on_edge,edge,np.where(kd[he]=='prim',prim_f,1.))[None,:,None];st=20+(st-20)*fc
    TE=np.concatenate([st,np.repeat(sl[:,0,:1],len(he),1)[:,:,None]],2);TS=np.repeat(sl,len(hs),1)
    P=X[:ns];cand=np.where((P[:,0]>x0+.5)&(P[:,0]<x1-.5)&(P[:,1]>y0+.5)&(P[:,1]<y1-.5))[0] if y1-y0>3.5 else np.where((abs(P[:,1]-(y0+y1)/2)<.01)&(P[:,0]>x0+.5)&(P[:,0]<x1-.5))[0]
    case(f'vt/{name}.case',TE=TE[::2],TS=TS[::2],he=he,hs=hs,mon=cand,tHeat=5,tEnd=5+(tpk+cool)/rate+3,aG=2.5,rate=rate,dTs=2,outdt=0,dt=dt,slab=slabf,fy=1)
    r=subprocess.run(['./solver',f'vt/{name}.mesh',f'vt/{name}.case',f'vt/{name}'],capture_output=True,text=True)
    if r.returncode:print(name,r.stderr)
    h=np.genfromtxt(f'vt/{name}.hist.csv',delimiter=',',skip_header=1);i0=np.argmin(abs(h[:,0]-4.9));d=-(h[:,7:]-h[i0,7:])*1e3;ev=C.Counter(l.split(',')[2] for l in open(f'vt/{name}.events.csv').read().split('\n')[1:] if l)
    mx=d.max(1);k=np.argmax(mx);bf=TE[:,:,0].max();return dict(peak_mm=float(mx[k]),at_min=float(h[k,2]),steel_max_C=float(bf),cold_mm=float((-h[i0,7:]).max()*1e3),events=dict(ev),scale=r.stderr.split('scaled')[1].split()[0]),h,d
card=dict(sec='305x165UB40',prim='356x171UB51',prim2='610x228UB101',colsec='254x254UC89',load=4970.,t=.105,mesh=142e-6*600e6,wu=.02,deck=100e3,capc=5e6,fc=40e6,fy=308e6,fyp=390e6)
q=.0508*0
T={ # name: measured peak, builder
'Cardington 1, single beam':(232,lambda dv,**k:floor('b1',[9]*3,[6,9,6],**card,heated=(9.51,17.49,7.5,10.5),peak=887,tpk=150,div=9,**k)),
'Cardington 4, BRE corner':(269,lambda dv,**k:floor('b4',[9]*3,[6,9,6],edge=.78,prim_f=.89,**card,heated=(0,9,0,6),peak=903,tpk=75,div=dv,**k)),
'Cardington 3, BS corner':(428,lambda dv,**k:floor('b3',[9]*3,[6,9,6],**card,heated=(0,10.2,0,7.6),peak=1014,tpk=75,prot=lambda k_,e:.025 if e else 0,div=dv,**k)),
'Cardington 5, BRE large':(557,lambda dv,**k:floor('b5',[9]*3,[6,9,6],edge=.78,prim_f=.89,**card,heated=(0,18,0,21),peak=691,tpk=70,div=dv,**k)),
'Cardington 6, office':(641,lambda dv,**k:floor('b6',[9]*3,[6,9,6],edge=.78,prim_f=.89,**card,heated=(0,14.6,0,10),peak=1150,tpk=75,div=dv,**k))}
iso=lambda n,off,cool:np.r_[20+345*np.log10(8*np.arange(0,off+1.)+1),20+(345*np.log10(8*off+1))*np.exp(-np.arange(1,cool+1.)/20)]
nist=dict(bx=[9.14]*3,by=[6.1,6.1],sec='W16x31',prim='W18x35',prim2='W18x35',colsec='W12x106',load=5200.,t=.12,deck=100e3,heated=(9.14,18.28,0,6.1),peak=0,fy=380e6,cap2=3*130e3,capc=3*130e3,stud2=1.2e6,space=3.05,cool=40.,light=True,fc=78e6,fyp=360e6,prot=lambda k,e:.021 if e else .014)
T['NIST floor 1, light mesh (107 min)']=(600,lambda dv,**k:floor('n1',**nist,mesh=60e-6*550e6,wu=.015,tpk=107,Tg=iso(0,107,40),div=dv,**k))
T['NIST floor 2, 4x mesh (131 min)']=(475,lambda dv,**k:floor('n2',**nist,mesh=230e-6*480e6,wu=.06,tpk=131,Tg=iso(0,131,40),div=dv,**k))
if __name__=='__main__':
    dv=int(sys.argv[1]) if len(sys.argv)>1 else 6;kw=dict(a.split('=') for a in sys.argv[2:]);kw={k:float(v) for k,v in kw.items()};R={}
    os.makedirs('vt',exist_ok=True)
    for n,(obs,f) in T.items():
        r,h,d=f(dv,**kw);R[n]=dict(r,measured_mm=obs,ratio=round(r['peak_mm']/obs,2));print(f"{n:36s} measured {obs}  model {r['peak_mm']:.0f}  ratio {r['peak_mm']/obs:.2f} at {r['at_min']:.0f} min, steel {r['steel_max_C']:.0f}C cold {r['cold_mm']:.0f}",r['events'],r['scale'],flush=True)
    json.dump(R,open(f'vt/fire_tests_{dv}.json','w'),indent=1)
