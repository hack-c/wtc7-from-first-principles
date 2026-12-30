"""WTC 7 fires (paths and timings from fire.py) -> three-zone steel and layered slab temperatures -> solver case."""

import numpy as np,heat
from fire import A,T0,T1,DT,arrival
from mesh_io import case
def diesel(how,tt,sk,X,em,es,secs,role,flo,per,tri,ctr,cs_,p,s):
    """A fuel fire in the double-height mechanical room on Floor 5 (after Orabi, Jiang, Usmani and Torero, 2022): the standard hydrocarbon
    curve for three hours from 3:30 pm, when dark smoke was reported. It heats Truss 2, girder MG-23, columns 77 and 80 inside the room, and Floors 6 and 7 above it.
    how: 'protected' (22 mm of spray on the truss and columns, 13 mm on the rest), 'bare' (none on the truss diagonals), 'trussgirder' (none on the diagonals or the girder), 'allbare' (none anywhere)"""
    room=lambda c:(c[:,0]>61)&(c[:,0]<82.5)&(c[:,1]>99)&(c[:,1]<118);z0,z1=p['planes'][2],p['planes'][4];name=p['names'][es].astype(str)
    beam=np.where((role==1)&np.isin(flo[em[:,0]],(3,4))&room(ctr))[0];col=np.where((role!=1)&(ctr[:,2]>z0+.1)&(ctr[:,2]<z1+.1)&room(ctr))[0];q=np.r_[beam,col];sl=np.where(np.isin(flo[tri[:,0]],(3,4))&room(cs_))[0]
    m=np.maximum(tt/60-210,0);gas=20+1080*(1-.325*np.exp(-.167*m)-.675*np.exp(-2.5*m));gas=np.where(m>180,20+(gas-20)*np.exp(-(m-180)/21),gas).astype('f4');n=len(q)      # minutes since noon: 210 = 3:30 pm
    sc=secs[es[q]][:,6:10].copy()
    for k,v in enumerate((.3,.2,.02,.012)): sc[:,k]=np.where(sc[:,k]>0,sc[:,k],v)
    big=np.isin(name[q],['TRUSS-DIAG'])|np.char.startswith(name[q],'W14X');dp=np.where(big&(np.arange(n)>=len(beam)),.0222,.0127)*s['sfrm']
    if how=='bare': dp=np.where(name[q]=='TRUSS-DIAG',0,dp)
    if how=='trussgirder': dp=np.where(np.isin(name[q],['TRUSS-DIAG','TRANSFER-GIRDER']),0,dp)
    if how=='allbare': dp=dp*0
    isb=np.arange(n)<len(beam);St=heat.steel_run(np.repeat(gas[:,None],n,1),sc,dp,s['k_sfrm'],isb,sub=6);S1=heat.slab_run(gas[:,None],.1016,dfp=0. if how=='allbare' else .0095*s['sfrm'],kfp=s['k_sfrm'],sub=6)
    TE=np.full((len(tt),n,4),20.,'f4');TE[:,:,:3]=St;TE[:,:len(beam),3]=S1[:,:,0];return q,TE[::sk],sl,np.repeat(S1,len(sl),1)[::sk].astype('f4')
def make(path,s,p,mon):
    rng=np.random.default_rng(s.get('seed',0));X=p['X'];em=p['em'];role=p['role'];es=p['es'];secs=p['secs'];flo=p['flo'];per=p['per'];tri=p['tri']
    tt=np.arange(0,(T1-T0)*3600+1,60.);sk=int(DT);out=[];ctr=.5*(X[em[:,0]]+X[em[:,1]]);cs_=X[tri].mean(1);floors=s.get('floors',[7,8,9,11,12,13]) if s.get('fire',1) else [];TB=float(s.get('thick',.0127))
    for fl in floors:
        i=fl-3;beam=np.where((role==1)&(flo[em[:,0]]==i+1))[0];zlo,zhi=p['planes'][i],p['planes'][i+1];col=np.where((role!=1)&(ctr[:,2]>zlo)&(ctr[:,2]<zhi))[0];sl=np.where(flo[tri[:,0]]==i+1)[0]
        q=np.r_[beam,col];pts=np.r_[ctr[q][:,:2],cs_[sl][:,:2]];ta=arrival(fl,pts[:,0],pts[:,1],s['jitter'],rng);core=(pts[:,0]>29.5)&(pts[:,0]<72)&(pts[:,1]>103.5)&(pts[:,1]<118.5)
        h=T0+tt[:,None]/3600;tb=s['burn_min']/60;d=h-ta;near=np.where(d<0,0,np.where(d<tb,np.minimum(d/.05,1),np.exp(-np.maximum(d-tb,0)/.35)))*(s['T_near']-20);far=(s['T_far']-20)*np.where(d<0,np.exp(d/.4),np.where(d<tb,1,np.exp(-np.maximum(d-tb,0)/.8)))
        Tg=np.maximum(20+np.where(core,.6*far,np.maximum(near,far)),20).astype('f4');nq=len(q);sc=secs[es[q]][:,6:10].copy();sc[:,0]=np.where(sc[:,0]>0,sc[:,0],.3);sc[:,1]=np.where(sc[:,1]>0,sc[:,1],.2);sc[:,2]=np.where(sc[:,2]>0,sc[:,2],.02);sc[:,3]=np.where(sc[:,3]>0,sc[:,3],.012)
        isb=np.arange(nq)<len(beam);dp=np.where(isb,TB,.0222)*s['sfrm'];expo=np.where(per[em[q][:,0]]&per[em[q][:,1]],.5,1)
        S_=heat.slab_run(Tg[:,nq:],.1016,dfp=.0095*s['sfrm'],kfp=s['k_sfrm'],sub=3);St=heat.steel_run(Tg[:,:nq],sc,dp,s['k_sfrm'],isb,expo=expo,sub=3)
        c=ctr[beam];k=np.concatenate([np.argmin(np.hypot(cs_[sl][:,None,0]-c[j:j+500,0],cs_[sl][:,None,1]-c[j:j+500,1]),0) for j in range(0,len(c),500)]);TE=np.full((len(tt),nq,4),20.,'f4');TE[:,:,:3]=St;TE[:,:len(beam),3]=S_[:,k,0];TE=TE[::sk];keep=TE.max((0,2))>30;out.append((q[keep],TE[:,keep],sl,S_[::sk].astype('f4')))
    if s.get('diesel'): out.append(diesel(s['diesel'],tt,sk,X,em,es,secs,role,flo,per,tri,ctr,cs_,p,s))
    n1=len(tt[::sk]);HE=np.concatenate([o[0] for o in out]) if out else [];HS=np.concatenate([o[2] for o in out]) if out else [];TE=np.concatenate([o[1] for o in out],1) if out else np.full((n1,0,4),20.);TS=np.concatenate([o[3] for o in out],1) if out else np.full((n1,0,5),20.)
    rem=[];remt=[];cx=ctr
    if s.get('damage'):
        zl,zh=p['planes'][5],p['planes'][15];m1=(role!=1)&per[em[:,0]]&(cx[:,1]<106)&(cx[:,0]<20.5)&(cx[:,2]>zl)&(cx[:,2]<zh);m2=(role==1)&(cx[:,1]<104)&(cx[:,0]<22)&(cx[:,2]>zl-.5)&(cx[:,2]<zh-.5)
        for m in(m1,m2): k=np.where(m)[0];rem+=list(k);remt+=list(rng.uniform(0,1.5,len(k)))
    if s.get('cut_truss2'): k=[e for e in np.where(role==2)[0] if p['names'][es[e]]=='TRUSS-DIAG' and 105<ctr[e,1]<113];assert len(k)==2;rem+=k;remt+=[0,0]
    for r in s.get('remove',[]):
        zl,zh=p['planes'][r[1]-3],p['planes'][r[2]-2];v=(role!=1)&(cx[:,2]>zl)&(cx[:,2]<zh);nr=lambda *c:np.min([np.hypot(cx[:,0]-a,cx[:,1]-b) for a,b in c],0)<.7;pr=per[em[:,0]]
        sel={'79':nr((83.836,121.51)),'79-81':nr((83.836,121.51),(81.6,111.4),(79.9,103.2)),'core':~pr,'exterior':pr,'all':np.ones(len(em),bool)}[r[0]];k=np.where(v&sel)[0];rem+=list(k);remt+=[r[3]]*len(k)
    for lv,tm in s.get('lose',[]):     # girder A2001-type (columns 79-44) loses its Column 79 seat on level lv at fire minute tm
        k=np.where((role==1)&(flo[em[:,0]]==lv)&(p['names'][es]=='W33X130')&(np.hypot(cx[:,0]-83.96,cx[:,1]-121.94)<.6))[0];assert len(k),lv;rem+=list(k);remt+=[tm/s.get('rate',30)]*len(k)
    u=(s.get('hinge',.325)-.2)/.25
    case(path,TE=TE,TS=TS,he=HE,hs=HS,rem=rem,remt=remt,mon=mon,fmin=0,dTs=DT,rate=s.get('rate',30),conn=s.get('conn',1),seat=s.get('seat',1),fy=s.get('fy',1),load=s.get('load',1),slab=s.get('slab',1),tEnd=s.get('tEnd',260),dynmax=s.get('dynmax',20),force=s.get('force',0),dt=s.get('dt',5e-4),ground=-36.5,outdt=s.get('outdt',.2),aH=s.get('aH',1.),aD=s.get('aD',.03),bear=s.get('bear',1),weld=.02+.13*u,flb=s.get('flb',.5*((s.get('seed',0)*7919%1000)/1000)),aG=2.)
    return TE,HE,rem
