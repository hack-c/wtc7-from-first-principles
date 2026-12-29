"""python3 run.py NAME...            run scenarios (see scenarios.py), one per core
   python3 run.py --record NAME...   also save the movement of the whole building, for page/pack_run.py (up to about 200 MB a run)
A stopped run picks up from its last checkpoint. Results land in runs/; read them with results.py."""
import sys,os,subprocess,concurrent.futures as F,numpy as np
import scenarios,fire_case,meridian
def build(n,record):
    out=.2 if record else 0
    if n.startswith('meridian-'):
        d=dict(meridian.ens()[f'O{int(n[-2:]):02d}'],outdt=.1 if record else 0);mesh=f"data/{d['mesh']}.mesh";meridian.make(f'runs/{n}.case',d,dict(np.load(mesh.replace('.mesh','.npz'))));return mesh
    from monitors import mon
    fire_case.make(f'runs/{n}.case',dict(S[n],outdt=out),dict(np.load('data/prep.npz',allow_pickle=True)),mon);return mesh_of(n)
def mesh_of(n):
    if n.startswith('meridian-'): return f"data/{'omp_l' if int(n[-2:])%2 else 'omp_h'}.mesh"
    return 'data/wtc7_short_seat.mesh' if n.startswith('random-') and int(n[-2:])<32 else 'data/wtc7.mesh'
def one(n):
    if os.path.exists(f'runs/{n}.done'): return n,'already done'
    if not os.path.exists(f'runs/{n}.case'): subprocess.run([sys.executable,'run.py','--build',str(int(record)),n],check=True)
    while True:
        with open(f'runs/{n}.log','a') as log: r=subprocess.run(['./solver',mesh_of(n),f'runs/{n}.case',f'runs/{n}'],env={**os.environ,'WALL':'600'},stderr=log).returncode
        if r==9: continue                      # checkpoint written, carry on
        if r!=0: return n,f'failed ({r}), see runs/{n}.log'
        open(f'runs/{n}.done','w').write(str(r))
        for x in('case','ckpt'):
            if os.path.exists(f'runs/{n}.{x}') and not(record and x=='case'): os.remove(f'runs/{n}.{x}')
        return n,'finished'
if __name__=='__main__':
    os.makedirs('runs',exist_ok=True);S=scenarios.all_scenarios();a=sys.argv[1:]
    if a[:1]==['--build']: build(a[2],a[1]=='1');sys.exit()
    record=a[:1]==['--record'];names=a[1:] if record else a
    bad=[n for n in names if n not in S and not(n.startswith('meridian-') and n[9:].isdigit() and int(n[9:])<40)]
    if bad or not names: sys.exit(__doc__+(f'\nUnknown: {bad}' if bad else ''))
    with F.ThreadPoolExecutor(int(os.environ.get('CORES',os.cpu_count()))) as ex:
        for n,m in ex.map(one,names): print(n,m,flush=True)
