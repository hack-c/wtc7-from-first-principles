"""python3 results.py [NAME...]   what each finished run did, next to what ours did (../expected/results.csv)"""
import sys,glob,os,csv,numpy as np
def read(n):
    h=np.genfromtxt(f'runs/{n}.hist.csv',delimiter=',',skip_header=1,invalid_raise=False);t=h[:,0];d=-(h[:,7:18]-h[np.argmin(abs(t-5)),7:18]);r=dict(run=n,falls='yes' if d[-1].mean()>15 else 'no',clock='',first='',wait_s='')
    if r['falls']=='yes' and not n.startswith('meridian'):
        a=np.array([t[np.argmax(d[:,m]>.5)] for m in range(11)]);m=float(h[-1,2]);first=int(np.argmin(a[:6]))
        r.update(clock=f'{int(12+m//60)}:{int(m%60):02d}' if m else '',first='east' if first<3 else 'middle or west',wait_s=f'{a[7]-a[:6].min():.1f}')      # wait: from the first interior column to the north face
    return r
if __name__=='__main__':
    E={r['run']:r for r in csv.DictReader(open('../expected/results.csv'))};names=sys.argv[1:] or sorted(os.path.basename(f)[:-5] for f in glob.glob('runs/*.done'))
    print(f"{'run':26s}{'falls':8s}{'clock':8s}{'starts':16s}{'wait s':8s}ours")
    for n in names:
        r=read(n);e=E.get(n);print(f"{n:26s}{r['falls']:8s}{r['clock']:8s}{r['first']:16s}{r['wait_s']:8s}"+(f"{'falls '+e['clock'] if e['falls']=='yes' else 'stands'}" if e else ''))
