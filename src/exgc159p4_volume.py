"""GC159 P4 volume sensitivity only. Run in a new directory next to the main output.
Each geometry is rebuilt, then just its mass-cell volumes are normalized.
"""
import exgc159p4 as P
import time,json,sys
from pathlib import Path
jobs=[(5,0),(5,1),(5,2)]+[(4,s) for s in range(6)]
def run():
    import psutil,subprocess
    root=Path(__file__).resolve()
    assert not Path('p4_ledger.json').exists()
    queue=jobs.copy(); active={}; finished=[]; total=0.
    while queue or active:
        used=total+sum(t for _,t in active.values())
        while queue and len(active)<4 and used<3500:
            l,i=queue.pop(0)
            p=subprocess.Popen([sys.executable,'-u',str(root),str(l),str(i)])
            active[p]=((l,i),0.)
        if not active: break
        time.sleep(2)
        for p,(j,t) in list(active.items()):
            try:
                a=psutil.Process(p.pid).cpu_times()
                t=max(t,a.user+a.system)
            except psutil.NoSuchProcess: pass
            active[p]=(j,t)
            if p.poll() is not None:
                f=Path('L%d_s%d.json'%j)
                t=max(t,json.loads(f.read_text())['cpu_s'] if f.exists() else 0.)+3
                finished.append(dict(job=j,exit=p.returncode,upper_s=t))
                total+=t
                del active[p]
        used=total+sum(t for _,t in active.values())
        if used>=3850:
            for p in active: p.terminate()
            for p in active: p.wait()
            print('CPU stop',used,flush=True)
        Path('p4_ledger.json').write_text(json.dumps(dict(finished=finished,remaining=queue,active=list(active.values()),charged_s=used),indent=1))
        if used>=3850: break



def worker(L,s):
    raw=[]
    class Scaled(P.F.Geo):
        def __init__(self,*args,**kw):
            super().__init__(*args,**kw)
            raw.append(float(self.V.sum()))
            self.V*=L**4/self.V.sum()
    P.F.Geo=Scaled
    P.worker(L,s)
    path=Path('L%d_s%d.json'%(L,s))
    data=json.loads(path.read_text())
    assert len(raw)==len(data['cases'])==19
    for c,v in zip(data['cases'].values(),raw): c['raw_volume']=v
    path.write_text(json.dumps(data,indent=1))
if __name__=='__main__':
    if sys.argv[1]=='run': run()
    else: worker(int(sys.argv[1]),int(sys.argv[2]))
