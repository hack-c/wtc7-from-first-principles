"""Every fire and test on the page, by name. python3 scenarios.py lists them.

The dial: 0% is the middle day (our best guess), 100% the nightmare day (every uncertain input at its worst)."""
import numpy as np
MIDDLE=dict(jitter=.15,burn_min=25,T_near=1000,T_far=400,sfrm=1.,k_sfrm=.16,conn=1.,seat=1.,fy=1.,load=1.,slab=1.,damage=1,seed=1,flb=.25)
WORST=dict(jitter=.15,burn_min=40,T_near=1100,T_far=550,sfrm=.6,k_sfrm=.24,conn=.7,seat=.75,fy=.93,load=1.08,slab=.5,damage=1,seed=1,flb=0.,hinge=.2)
# burn_min   minutes each spot burns            T_near, T_far  gas temperature at the flames and away from them, C
# sfrm       fireproofing thickness, x design   k_sfrm         its conductivity, W/m/K
# conn, seat strength of bolts; size of shelves fy, slab, load strength of steel; of floors; weight of the building (all x design)
# flb, hinge how stiff a hot beam end stays; how far a joint can turn
# jitter     hours of scatter in when the fire reaches places nobody photographed; seed picks one pattern
DIAL=('T_near','T_far','burn_min','k_sfrm','sfrm','slab','conn','seat','fy','load','flb','hinge')
mid=lambda k:MIDDLE.get(k,.325)
def dial(pct,**change):
    d={k:mid(k)+(WORST[k]-mid(k))*pct/100 if k in DIAL else v for k,v in WORST.items()} if pct<100 else dict(WORST);d.update(change);return d
def only(*names): return {k:WORST[k] if k in names or k not in DIAL else mid(k) for k in WORST}
def random_wide(n=100,seed=26):
    """random fires 00 to 31: ranges that reach further toward mild days"""
    R=dict(jitter=(.05,.4),burn_min=(10,40),T_near=(700,1100),T_far=(150,550),sfrm=(.6,2.0),k_sfrm=(.08,.24),conn=(.7,2.0),seat=(.75,1.5),fy=(.93,1.12),load=(.93,1.08),slab=(.5,3.0),hinge=(.2,.45))
    r=np.random.default_rng(seed);U=np.stack([(r.permutation(n)+r.random(n))/n for _ in R],1);o=[]
    for i in range(32):
        d={k:float(a+(b-a)*u) for (k,(a,b)),u in zip(R.items(),U[i])};d.update(damage=int(i%2),seed=500+i,outdt=0);o.append(d)
    return o
def random_centred(n=32,seed=2027):
    """random fires 32 to 63: centred on the middle day, reaching the worst value on one side and as far the other way"""
    r=np.random.default_rng(seed);U=np.stack([(r.permutation(n)+r.random(n))/n for _ in range(len(DIAL)+1)],1);o=[]
    W={k:WORST[k] for k in('T_near','T_far','burn_min','k_sfrm','sfrm','slab','conn','seat','fy','load','flb','hinge')}
    for i in range(n):
        u=2*U[i,:-1]-1;d=dict(MIDDLE,seed=2000+i,outdt=0,jitter=float(.05+.35*U[i,-1]))
        for k,q in zip(W,u): d[k]=float(mid(k)+q*(W[k]-mid(k)))
        o.append(d)
    return o
def all_scenarios():
    S={'middle':dict(MIDDLE)}
    for p in(40,45,50,55,60,90,100): S[f'dial-{p}']=dial(p)
    S['dial-60-1']=dial(60,load=dial(60)['load']*1.001)
    for p,have in((65,2),(70,2),(75,1),(80,2),(85,1)):          # ten near-identical runs: only the weight changes, by 0.1% or less
        S[f'dial-{p}-0']=dial(p)
        if have==2: S[f'dial-{p}-1']=dial(p,load=dial(p)['load']*1.001)
        e=np.random.default_rng(7000+p).uniform(-.001,.001,10)
        for i in range(10-have): S[f'dial-{p}-{i+have}']=dial(p,load=dial(p)['load']*(1+float(e[i])))
    j=np.random.default_rng(2000).uniform(.05,.4,10)
    for p in(70,75):                                             # ten new fire patterns
        for i in range(10): S[f'newfire-{p}-{i}']=dial(p,seed=2000+i,jitter=float(j[i]),tEnd=600)
    for i,d in enumerate(random_wide()+random_centred()): S[f'random-{i:02d}']=d
    S['only-fire']=only('T_near','T_far','burn_min');S['only-fireproofing']=only('k_sfrm','sfrm')
    S['fire-and-fireproofing']=only('T_near','T_far','burn_min','k_sfrm','sfrm');S['only-structure']=dict(only('slab','conn','seat','fy','load','flb','hinge'),rate=15)      # heated half as fast as the rest, which changes nothing we measure
    Q=dict({k:v for k,v in MIDDLE.items() if k!='flb'},fire=0,force=1,damage=0,dynmax=16)                                             # no fire: columns cut over two storeys
    S['cut-79']=dict(Q,remove=[('79',12,13,0)]);S['cut-79-80-81']=dict(Q,remove=[('79-81',12,13,0)])
    S['girder-lost-floor-13']=dict(MIDDLE,lose=[(10,300)]);S['girder-lost-six-floors']=dict(MIDDLE,lose=[(q,300) for q in(5,6,7,9,10,11)])
    for how in('protected','bare','allbare'): S[f'diesel-{how}']=dict(MIDDLE,diesel=how,tEnd=600)           # best-guess day plus a fuel fire on Floor 5
    for how in('protected','bare'): S[f'diesel-only-{how}']=dict(MIDDLE,diesel=how,floors=[],tEnd=600);S[f'diesel-dial-60-{how}']=dial(60,diesel=how,tEnd=600)
    for i,e in((1,1.001),(2,.999),(3,1.0005)): S[f'diesel-allbare-{i}']=dict(MIDDLE,diesel='allbare',load=e,tEnd=600)          # the same again, with the weight changed by 0.1% or less
    S['diesel-only-allbare']=dict(MIDDLE,diesel='allbare',floors=[],tEnd=600);S['diesel-truss-girder-bare']=dict(MIDDLE,diesel='trussgirder',tEnd=600)
    for i,e in((1,1.001),(2,.999),(3,1.0005)):
        for h in('bare','protected'): d=S[f'diesel-dial-60-{h}'];S[f'diesel-dial-60-{h}-{i}']=dict(d,load=d['load']*e)
    S['cut-truss-2']=dict(Q,cut_truss2=1)                        # no fire: both diagonals of the truss under columns 77 and 78 taken away
    return S
if __name__=='__main__':
    for n,d in all_scenarios().items(): print(n)
    print('meridian-00 to meridian-39')
