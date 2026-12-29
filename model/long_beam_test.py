"""Held-out check: NIST 12.8 m composite beam fire (Choe et al. 2020): about 550 mm sag at 65 min; one test lost its ends at 65 min."""
import numpy as np,subprocess
from mesh_io import *
from fire_tests import S
s=S['W18x35'];n=8;Lb=12.8;Xs=np.c_[np.linspace(0,Lb,n+1),np.zeros(n+1),np.zeros(n+1)];X=np.vstack([Xs,Xs[0],Xs[-1]]);W=np.r_[np.full(n+1,160e3/n),0,0];W[[0,n]]=1;fix=np.zeros(n+3,int);fix[[0,n]]=1
ids=[n+1,*range(1,n),n+2];tm=np.array([0,45,70,94,150,250,400]);Tt=np.array([20,600,760,780,400,150,40]);T=np.interp(np.arange(0,401,5),tm,Tt)[:,None]*np.ones(n);TE=np.stack([T,T,20+(T-20)*.62,20+(T-20)*.35],2)
for flb in(0,.25,.5):
    el=[(ids[i],ids[i+1],1,0,int(i>0),int(i<n-1),s[0],s[1],s[2],s[3],s[4],s[5],1,360e6,0,0,0,0,1,s[6]*s[9],1.3e6,s[6]/2+.115,0,0) for i in range(n)]
    write('vt/lb.mesh',X,W,fix,[0]*(n+1)+[-1]*2,el,[],[(0,n+1,0,0,0,390e3,.1,.1),(n,n+2,n-1,0,0,390e3,.1,.1)],n+1)
    case('vt/lb.case',TE=TE,he=range(n),mon=[n//2],tHeat=4,tEnd=30,aG=3,aH=1,rate=20,dTs=5,outdt=0,flb=flb)
    subprocess.run(['./solver','vt/lb.mesh','vt/lb.case','vt/lb'],capture_output=True);h=np.genfromtxt('vt/lb.hist.csv',delimiter=',',skip_header=1);print('fixity',flb,'sag mm at 45/65/90 min',[round(-1e3*np.interp(m,h[:,2],h[:,7])) for m in(45,65,90)],open('vt/lb.events.csv').read().split('\n')[1:3])
