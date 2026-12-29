"""One Meridian Plaza, Philadelphia: same solver and constants as WTC 7. Girders sized from code loads INCLUDING wind."""
import numpy as np,collections as C,sys
from mesh_io import write,case,loosen
import heat
FT=.3048;IN=.0254;H=3.95;NF=36
FY_36=253.7e6;BOLT=200e3;MESH=59e-6*485e6;DECK=100e3;WU=.015;TS=.1016;FC=24.1e6
S={'W16x26':(7.68,301,9.59,.262,44.2,5.48,15.7,5.5,.345,.25),'W18x40':(11.8,612,19.1,.81,78.4,10,17.9,6.02,.525,.315),'W21x50':(14.7,984,24.9,1.14,110,12.2,20.8,6.53,.535,.38),
'W24x62':(18.2,1550,34.5,1.71,153,15.7,23.7,7.04,.59,.43),'W24x76':(22.4,2100,82.5,2.68,200,28.6,23.9,8.99,.68,.44),
'W14x193':(56.8,2400,931,34.8,355,180,15.5,15.7,1.44,.89),'W14x314':(92.4,4400,1630,162,606,304,17.2,16.2,2.5,1.56),'W14x398':(117,6000,2170,273,801,402,18.3,16.6,2.85,1.77),'W14x605':(178,10800,3680,869,1320,652,20.9,17.4,4.16,2.6)}
secs=np.array([[v[0]*IN**2,v[1]*IN**4,v[2]*IN**4,v[3]*IN**4,v[4]*IN**3,v[5]*IN**3,v[6]*IN,v[7]*IN,v[8]*IN,v[9]*IN] for v in S.values()]);SN=list(S)
xs=np.r_[0,19.6+20.4167*np.arange(10),19.6*2+20.4167*9]*FT;a3=29.833/3
ys=np.r_[0,a3,2*a3,29.833,39.833,49.833,59.833,59.833+a3,59.833+2*a3,89.667]*FT
Lx,Ly=xs[-1],ys[-1];CH=9.5*FT
def girder_design():
    """allowable-stress check, A36: gravity 2PL/9 at fixed ends; wind 1.2 kPa on the 68 m face by the portal method at Floor 26; 1/3 stress increase with wind"""
    P=(2430+500+1000+2400)*a3*FT*20.4167*FT;Mg=2*P*29.833*FT/9;V=1200*68*(38-25.5)*H/12;Mw=V/6*H/2*2   # exterior joint: column moments above and below
    need=max(Mg/165e6,(Mg+Mw)/(1.333*165e6));return Mg,Mw,need/IN**3
def build(path,simple=False,girder='W24x62',tied=False):
    X=[];ix={};fl=[]
    def nd(x,y,f):
        k=(round(x,3),round(y,3),f)
        if k not in ix: ix[k]=len(X);X.append((x,y,f*H));fl.append(f)
        return ix[k]
    E=[];colpos=[(i,j) for i in range(1,11) for j in(0,3,6,9)]+[(i,j) for i in(0,11) for j in(2,3,6,7)]
    hot=range(21,32)
    def line(p,q,f,n,sec,kind):
        P=[nd(p[0]+(q[0]-p[0])*t,p[1]+(q[1]-p[1])*t,f) for t in np.linspace(0,1,n+1)]
        for m,(a,b) in enumerate(zip(P,P[1:])):E.append([a,b,SN.index(sec),1,kind,m==0,m==n-1])
    for f in range(1,NF+1):
        fine=f in hot
        for j,y in enumerate(ys):
            for i in range(11):
                x0,x1=xs[i],xs[i+1]
                if j in(0,9) and i==0:x0=xs[0]+CH
                if j in(0,9) and i==10:x1=xs[-1]-CH
                oc=j in(0,3,6,9);line((x0,y),(x1,y),f,3,'W18x40' if oc else 'W16x26','spandrel' if j in(0,9) else 'colbeam' if oc else 'beam')
        for i,x in enumerate(xs):
            for j in range(9):
                if i in(0,11) and j in(0,8): continue
                line((x,ys[j]),(x,ys[j+1]),f,2 if fine else 1,girder,'endframe' if i in(0,11) else 'girder')
        for x,s in((xs[0],1),(xs[-1],-1)):
            for y,y2 in((ys[1],ys[0]),(ys[8],ys[9])): line((x,y),(x+s*CH,y2),f,2,'W18x40','spandrel')
        if fine:
            for j in range(9):
                for i in range(11):
                    for t in(1/3,2/3):
                        if not(i in(0,10) and j in(0,8)): nd(xs[i]+(xs[i+1]-xs[i])*t,(ys[j]+ys[j+1])/2,f)
    for i,j in colpos:
        per=j in(0,9) or i in(0,11)
        for f in range(NF):
            s=('W14x398' if f<12 else 'W14x314' if f<30 else 'W14x193') if per else('W14x605' if f<14 else 'W14x398' if f<30 else 'W14x193')
            E.append([nd(xs[i],ys[j],f),nd(xs[i],ys[j],f+1),SN.index(s),0,'pcol' if per else 'icol',0,0])
    X=np.array(X);fl=np.array(fl);N0=len(X);W=np.zeros(N0);Ws=np.zeros(N0);tri=[];w=2430+1000+600
    from scipy.spatial import Delaunay
    for f in range(1,NF+1):
        s=np.where(fl==f)[0];D=Delaunay(X[s,:2]+1e-5*np.random.default_rng(f).normal(size=(len(s),2)));T=s[D.simplices];q=X[T][:,:,:2];u=q[:,1]-q[:,0];v=q[:,2]-q[:,0];A=.5*abs(u[:,0]*v[:,1]-u[:,1]*v[:,0])
        for t,a in zip(T,A):
            if a>.05: W[t]+=a*w/3;tri.append((*t,0,1,TS,MESH,DECK,-WU if f in hot else WU,FC))      # ribs north-south, across the secondary beams
    cols={e[0] for e in E if e[3]==0}|{e[1] for e in E if e[3]==0};Xn=list(X);fln=list(fl);cn=[];el=[];stat=C.Counter()
    for e in E:
        l=np.linalg.norm(X[e[0]]-X[e[1]]);sw=secs[e[2],0]*l*77010/2;Ws[e[0]]+=sw;Ws[e[1]]+=sw
        if e[4] in('spandrel','endframe'): Ws[e[0]]+=3500*l;Ws[e[1]]+=3500*l
    for i,(a,b,s,role,kind,s0,s1) in enumerate(E):
        sc=secs[s];L=np.linalg.norm(X[a]-X[b]);rig=[1,1];cap=[0,0];nb=max(2,int((sc[6]/IN-4)/3));ab=[a,b];weld=[0,0]
        if role==1:
            for k,(nn,end) in enumerate(((a,s0),(b,s1))):
                oc=nn in cols
                if not end: continue
                if kind=='beam': rig[k]=0;cap[k]=nb*BOLT;stat['beam to girder, bolted']+=1
                elif oc and simple and kind in('girder','colbeam'):
                    j=len(Xn);Xn.append(X[nn].copy());fln.append(-1);ab[k]=j;rig[k]=0;cn.append((nn,j,i,0,fl[nn],nb*BOLT*1.2,.114,.14));stat['girder to column, simple']+=1
                elif oc: weld[k]=1.;stat['girder to column, welded']+=1
        lam=L/np.sqrt(sc[2]/sc[0]) if role==1 else .8*L/np.sqrt(min(sc[1],sc[2])/sc[0]);e2=(0,0,1.) if role==1 else (0,1.,0)
        el.append((*ab,role,fl[a],*rig,sc[0],sc[1],sc[2],sc[3],sc[4],sc[5],lam,FY_36,*cap,*e2,sc[6]*sc[9],0,0,*weld))
    fix=np.zeros(len(Xn),int);fix[:N0]=X[:,2]<.01;ic=np.zeros(len(Xn),bool);ic[list(cols)]=1
    A_=loosen(np.array(Xn),np.r_[W,np.zeros(len(Xn)-N0)],np.r_[Ws,np.zeros(len(Xn)-N0)],fix,fln,el,tri,cn,N0,[] if tied else hot,ic,lambda e:(29e3,.005));write(path,*A_[:8]);Wn=A_[1]
    np.savez(path.replace('.mesh','.npz'),X=X,fl=fl,em=np.array([(e[0],e[1]) for e in E]),es=np.array([e[2] for e in E]),role=np.array([e[3] for e in E]),kind=np.array([e[4] for e in E]),tri=np.array([t[:3] for t in tri]),W=Wn,S=A_[8]);print(path,dict(stat),'nodes',len(Xn),'el',len(el),'tri',len(tri),'MN',round(sum(Wn)/1e6,1))
# 40 random fires; the "hinge" draw sets weld ductility and joint fixity
RO=dict(T_near=(850,1150),burn_min=(25,60),T_far=(300,600),lag=(1.25,1.9),spread=(.75,3.),sfrm=(.7,1.3),k_sfrm=(.08,.24),bare=(0,.25),conn=(.7,2.0),fy=(.93,1.12),load=(.93,1.08),slab=(.5,3.0),hinge=(.2,.45))
def extra(d): u=(d['hinge']-.2)/.25;d['weld']=.02+.13*u;d['flb']=.5*((d['seed']*7919%1000)/1000);return d
def ens(n=40,seed=91):
    r=np.random.default_rng(seed);U=np.stack([(r.permutation(n)+r.random(n))/n for _ in RO],1);o={}
    for i in range(n):
        d={k:float(a+(b-a)*u) for (k,(a,b)),u in zip(RO.items(),U[i])};d.update(seed=900+i,thick=.039,mesh='omp_l' if i%2 else 'omp_h');extra(d);o[f'O{i:02d}']=d
        if i<16: o[f'P{i:02d}']=dict(d,thick=.0127);o[f'Q{i:02d}']=dict(d,thick=.0127,mesh=d['mesh']+'s');o[f'R{i:02d}']=dict(d,rate=15)
        if i%2: o[f'G{i:02d}']=dict(d,mesh='omp_g')
    o['O_mid']=dict(extra({k:(a+b)/2 for k,(a,b) in RO.items()}|{'seed':1}),thick=.039,mesh='omp_l',outdt=.2,slab=1.,conn=1.,flb=.25);o['Q_mid']=dict(o['O_mid'],thick=.0127,mesh='omp_ls');o['O_worst']=dict(T_near=1150,burn_min=60,T_far=600,lag=1.25,spread=3.,sfrm=.7,k_sfrm=.24,bare=.25,conn=.7,fy=.93,load=1.08,slab=.5,hinge=.2,weld=.02,flb=0.,seed=7,thick=.039,mesh='omp_l');return o
DT=10.;TEND=24.
def make(path,s,m):
    r=np.random.default_rng(s['seed']);X,em,role,es,kind,tri=m['X'],m['em'],m['role'],m['es'],m['kind'],m['tri'];ctr=.5*(X[em[:,0]]+X[em[:,1]]);scn=X[tri].mean(1);fl=m['fl'];tt=np.arange(0,TEND*3600+1,60.);sk=int(DT);out=[]
    member=np.unique(np.stack([np.round(ctr[:,2],1),np.where(kind=='beam',np.floor(np.searchsorted(xs,ctr[:,0])),np.round(ctr[:,0],1)),np.where((kind=='girder')|(kind=='endframe'),np.digitize(ctr[:,1],[ys[3],ys[6]]),np.round(ctr[:,1],1))],1),axis=0,return_inverse=True)[1].ravel();bare=r.random(member.max()+1)<s['bare']
    h=tt[:,None]/3600;tb=s['burn_min']/60
    for f in range(22,30):
        b=np.where((role==1)&(fl[em[:,0]]==f+1))[0];c=np.where((role==0)&(fl[em[:,0]]==f))[0];q=np.r_[b,c];sl=np.where(fl[tri[:,0]]==f+1)[0];p=np.r_[ctr[q,:2],scn[sl,:2]]
        ig=np.array([r.uniform(.2,.8)*Lx,r.choice([.1,.9])*Ly]);d=np.hypot(p[:,0]-ig[0],p[:,1]-ig[1]);ta=.3+(f-22)*s['lag']+s['spread']*d/d.max()+.1*np.cos(p[:,0]/7+r.uniform(0,6))
        core=(p[:,0]>Lx/2-19)&(p[:,0]<Lx/2+19)&(p[:,1]>ys[3]+.3)&(p[:,1]<ys[6]-.3);D=h-ta
        near=np.where(D<0,0,np.where(D<tb,np.minimum(D/.05,1),np.exp(-np.maximum(D-tb,0)/.35)))*(s['T_near']-20);far=(s['T_far']-20)*np.where(D<0,np.exp(D/.4),np.where(D<tb,1,np.exp(-np.maximum(D-tb,0)/.8)));Tg=np.maximum(20,20+np.where(core,.6*far,np.maximum(near,far))).astype('f4')
        n=len(q);isb=np.arange(n)<len(b);dp=np.where(isb,s['thick'],.039+.019)*s['sfrm'];dp=np.where(isb&bare[member[q]],0,dp);ex=np.where(np.isin(kind[q],['spandrel','endframe','pcol']),.5,1)
        i0,i1=max(0,int((ta.min()-1.5)*60)),min(len(tt),int((ta.max()+tb+5.5)*60));S_=heat.slab_run(Tg[i0:i1,n:],TS,dfp=.0095*s['sfrm'],kfp=s['k_sfrm'],sub=3);St=heat.steel_run(Tg[i0:i1,:n],secs[es[q]][:,6:10],dp,s['k_sfrm'],isb,expo=ex,sub=4)
        k=np.argmin(np.hypot(scn[sl][:,None,0]-ctr[b][:,0],scn[sl][:,None,1]-ctr[b][:,1]),0);TE=np.full((len(tt),n,4),20.,'f4');TE[i0:i1,:,:3]=St;TE[i0:i1,:len(b),3]=S_[:,k,0];TS_=np.full((len(tt),len(sl),5),20.,'f4');TS_[:,:,2]=0;TS_[i0:i1]=S_
        for A in(TE,TS_): A[i1:]=A[i1-1]
        out.append((q,TE[::sk],sl,TS_[::sk]))
    HE=np.concatenate([o[0] for o in out]);TE=np.concatenate([o[1] for o in out],1);HS=np.concatenate([o[2] for o in out]);T_=np.concatenate([o[3] for o in out],1);mon=[int(np.argmin(abs(X-np.array([xs[i],ys[j],NF*H])).sum(1))) for i,j in((1,0),(1,3),(5,0),(5,3),(5,6),(5,9),(10,3),(10,9),(8,3),(0,3),(11,6))]
    rt=s.get('rate',30);case(path,TE=TE,TS=T_,he=HE,hs=HS,mon=mon,dTs=DT,rate=rt,conn=s['conn'],fy=s['fy'],load=s['load'],slab=s['slab'],tEnd=5+1440/rt+200,dynmax=20,ground=-.5,outdt=s.get('outdt',0),weld=s['weld'],flb=s['flb'],aG=2.);return TE,HE
if __name__=='__main__':
    Mg,Mw,need=girder_design();print('girder: gravity kNm',Mg/1e3,'wind',Mw/1e3,'needs S in3',need,{n:round(S[n][1]*2/S[n][6],1) for n in('W21x50','W24x62','W24x76')})
    for n,g in(('omp_h','W24x76'),('omp_l','W24x62')): build(f'data/{n}.mesh',girder=g)      # heavier and lighter girders: half the fires each
