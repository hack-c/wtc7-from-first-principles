"""Member and slab heating. Steel sections: bottom flange, web, top flange as separate lumps with conduction between them; top flange loses heat to the slab.
Slab: one-dimensional conduction through its average thickness with moisture. EN 1993-1-2 / EN 1992-1-2 / EN 1994-1-2 properties."""
import numpy as np
SB=5.67e-8;TE_=[20,100,200,300,400,500,600,700,800,900,1000,1200];KE_=[1,.625,.432,.304,.188,.10,.045,.022,.009,.004,.0015,.0005]
def cs(T): return np.where(T<600,425+.773*T-1.69e-3*T**2+2.22e-6*T**3,np.where(T<735,np.minimum(666+13002/np.maximum(738-T,2.7),3000),np.where(T<900,np.minimum(545+17820/np.maximum(T-731,3.6),3000),650)))
def ks(T): return np.where(T<800,54-3.33e-2*T,27.3)
def kins(k,T): return k*(.55+.9*np.clip(T,20,1100)/1100/.55*.55)   # spray insulation conducts better hot: about 0.55k cold, 1.4k at 1100 C, k near 550 C
def slab_run(Tg,t,dts=60.,light=False,dfp=0.,kfp=.1,nl=6,sub=6):
    """Tg [time, n] gas under the slab; returns mean concrete, deck, stiffness-weighted bottom-top difference, mesh temperature (three quarters up), stiffness-weighted mean"""
    nt,n=Tg.shape;dz=t/nl;T=np.full((nl,n),20.);out=np.full((nt,n,5),20.);out[:,:,2]=0;z=(np.arange(nl)+.5)/nl-.5;rho=1850 if light else 2300;dt=dts/sub
    for j in range(1,nt):
        for _ in range(sub):
            k=np.where(T<800,1.0-T/1600,.5) if light else np.maximum(1.36-.136*T/100+.0057*(T/100)**2,.55)
            c=(840 if light else 950)+np.where((T>100)&(T<200),1400*(1-abs(T-140)/60).clip(0),0)
            g=Tg[j];Ts=T[0];h=25+.7*SB*((g+273)**2+(Ts+273)**2)*(g+Ts+546)
            if dfp: h=1/(1/h+dfp/kins(kfp,.5*(g+Ts)))
            qi=(g-Ts)/(1/h+dz/2/k[0]);q=2*k[:-1]*k[1:]/(k[:-1]+k[1:])*(T[:-1]-T[1:])/dz;qo=9*(T[-1]-20)+.8*SB*((T[-1]+273)**4-293.**4)
            f=np.vstack([qi[None],q,qo[None]]);T=T+dt*(f[:-1]-f[1:])/(rho*c*dz)
        w=(Ts:=T[0]+(qi*dz/2/k[0]));E=np.interp(T,TE_,KE_);S0,S1,S2=E.sum(0),(E*z[:,None]).sum(0),(E*z[:,None]**2).sum(0);B0,B1=(E*T).sum(0),(E*T*z[:,None]).sum(0);kp=(S0*B1-S1*B0)/(S0*S2-S1**2);e0=(B0-kp*S1)/S0
        out[j]=np.stack([T.mean(0),np.minimum(w,np.maximum(g,T[0])),-kp,T[nl-2],e0],1)
    return out
def steel_run(Tg,dim,dp,k,beam,expo=1.,dts=60.,light=False,tslab=.1,sub=6,slabT=None):
    """dim [n,(d,bf,tf,tw)]; dp insulation thickness [n], 0 = bare. returns [time,n,(bf,web,tf)]"""
    d,b,tf,tw=np.maximum(np.asarray(dim,float).T,np.array([.1,.08,.006,.005])[:,None]);nt,n=Tg.shape;out=np.full((nt,n,3),20.);T=np.full((3,n),20.);dt=dts/sub
    A=np.stack([b*tf,(d-2*tf)*tw,b*tf]);P=np.stack([2*b+2*tf,2*(d-2*tf),np.where(beam,b+2*tf,2*b+2*tf)])*expo;dp=np.asarray(dp,float)*np.ones(n);ins=dp>0;sh=.9*np.minimum(1,(b+2*d)/(P.sum(0)/np.maximum(expo,1e-3)))
    for j in range(1,nt):
        g=Tg[j];Tsl=slabT[j] if slabT is not None else 20+.45*(T[2]-20)
        for _ in range(sub):
            hr=sh*(25+.7*SB*((g+273)**2+(T+273)**2)*(g+T+546));h=np.where(ins,kins(k,.5*(g+T))/np.maximum(dp,1e-4),hr);q=P*h*(g-T)
            c=ks(T[1])*tw/(d/4+.0);q01=c*(T[0]-T[1]);q12=c*(T[1]-T[2]);q[0]-=q01;q[1]+=q01-q12;q[2]+=q12;q[2]-=np.where(beam,60*b*(T[2]-Tsl),0)
            T=T+np.clip(dt*q/(A*cs(T)*7850),-150,150);T=np.clip(T,20,np.maximum(g,T)*0+1250)
        out[j]=T.T
    return np.where(beam[None,:,None],out,out.mean(2,keepdims=True))
if __name__=='__main__':
    t=np.arange(0,131*60,60.);iso=20+345*np.log10(8*t/60+1);Tg=np.repeat(iso[:,None],4,1)
    dim=[(.403,.140,.0112,.007)]*2+[(.303,.165,.0102,.006),(.35,.17,.0115,.0073)]
    o=steel_run(Tg,dim,[.014,.021,0,0],.13,np.array([1,1,1,1],bool));s=slab_run(Tg[:,:1],.12,light=True)
    for m in(30,60,90,107,130):print(m,o[m].round().tolist(),s[m,0].round())
