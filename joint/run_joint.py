"""python3 run_joint.py [NAME...]   the girder at column 79 on Floor 13: 3,200 shell pieces and 39 separate bolts, heated three ways
   official   the temperatures in the official account: beams 600 C, girder 500 C
   hot        the fire with the dial at 70%
   neighbours the same fire, but the girder itself never passes 500 C"""
import sys,os,subprocess
sys.path.insert(0,'../model');os.makedirs('r',exist_ok=True)
import scenarios,joint_model as J
fire=dict(scenarios.dial(70),move='mv_x70.npy')              # mv_x70.npy: how the floors above and below moved in the whole-building run
CASES={'official':dict(nist=True,walls='rigid'),'hot':dict(s=fire,rate=30.),'neighbours':dict(s=dict(fire,gcap=500.),rate=45.)}
def run(n):
    J.build(n,**CASES[n]);e={**os.environ,'SHELL_':f'r/{n}.sh'}
    if os.path.exists(f'r/{n}.mv') and os.path.getsize(f'r/{n}.mv'): e['MOVE_']=f'r/{n}.mv'
    return subprocess.run(['./joint_solver',f'r/{n}.mesh',f'r/{n}.case',f'r/{n}'],env=e,stderr=open(f'r/{n}.log','w')).returncode
if __name__=='__main__':
    names=sys.argv[1:] or list(CASES)
    for n in names: print(n,'finished' if run(n)==0 else f'failed, see r/{n}.log',flush=True)
    subprocess.run([sys.executable,'read_joint.py',*names])
