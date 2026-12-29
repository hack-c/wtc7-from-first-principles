"""python3 pack_run.py NAME OUT.json     (NAME must have been run with: run.py --record NAME)
Raw solver frames -> compact viewer files (zlib+base64 in JSON). Every displayed position is a saved solver state (5 cm quantised)."""
import numpy as np,sys,zlib,base64,json,os
HERE=os.getcwd();os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../model'))
Q=5 # cm
p=np.load('data/prep.npz',allow_pickle=True);S_=p['S'];X=np.vstack([p['X'],p['X'][S_]]);NM=len(X);NE=len(p['em'])
z64=lambda a:base64.b64encode(zlib.compress(a.tobytes(),9)).decode()
def frames(n):
    rec=np.dtype([('h','f4',4),('d','i2',3*NM),('e','u1',NE)]);return np.memmap(f'runs/{n}.frames.bin',rec,'r')
def case_temps(n):
    raw=open(f'runs/{n}.case','rb').read();g=np.frombuffer(raw[224:248],'i4');o=248;he=np.frombuffer(raw[o:o+4*g[1]],'i4');o+=4*(g[1]+g[2]+g[3]+g[4]);TE=np.frombuffer(raw[o:o+16*g[0]*g[1]],'f4').reshape(g[0],g[1],4)[:,:,0];return he,TE
def pack(n,out,nmax=100):
    F=frames(n);h=np.array(F['h']);ph=h[:,2];e=np.where((ph[1:]==2)&(ph[:-1]!=2))[0]
    if len(e): ph[:e[-1]+1][ph[:e[-1]+1]==2]=1      # only the last fast phase is shown in real time
    ph=h[:,2];t=h[:,0]
    # reference: settled gravity state just before heating starts
    ref=max(0,np.argmax(ph>0)-1);lastdyn=len(h)
    idx=list(range(ref,len(h)))
    if len(idx)>nmax:
        # keep all frames of the final dynamic phase, thin the rest
        ds=np.where((ph[1:]==2)&(ph[:-1]!=2))[0];s=ds[-1] if len(ds) else len(h)
        a=[i for i in idx if i<s];b=[i for i in idx if i>=s]
        if len(b)>nmax*.8: b=b[:: int(np.ceil(len(b)/(nmax*.8)))]
        k=max(1,nmax-len(b));a=[a[int(j)] for j in np.linspace(0,len(a)-1,min(k,len(a)))] if a else [];idx=sorted(set(a+b))
    D=np.array(F['d'][idx]).reshape(len(idx),NM,3).astype('i4')-np.array(F['d'][ref]).reshape(NM,3);D=np.round(D/Q).astype('i2');D=np.clip(D,-4500,4500)
    pred=np.zeros_like(D);pred[1:]=D[:-1];pred[2:]+=D[1:-1]-D[:-2];R=(D-pred).astype('i2')
    R=R.transpose(0,2,1).reshape(len(idx),-1);lo=(R&255).astype('u1');hi=((R>>8)&255).astype('u1')
    dead=np.full(NE,255,'u1')
    for k,i in enumerate(idx):
        m=(F['e'][i]==255)&(dead==255);dead[m]=k
    he,TE=case_temps(n);tb=np.clip(TE/5,0,255).astype('u1');tb=np.diff(tb,axis=0,prepend=np.zeros((1,tb.shape[1]),'u1')).astype('u1')
    o=dict(name=n,q=Q/100,nf=len(idx),t=[round(float(v),2) for v in t[idx]],clock=[round(float(v),1) for v in h[idx,1]],phase=[int(v) for v in ph[idx]],lo=z64(lo),hi=z64(hi),dead=z64(dead),he=z64(he.astype('u2')),nT=int(TE.shape[0]),T=z64(tb))
    s=json.dumps(o);open(out,'w').write(s);print(n,len(idx),'frames',round(len(s)/1e6,2),'MB')
if __name__=='__main__': pack(sys.argv[1],os.path.join(HERE,sys.argv[2]))
