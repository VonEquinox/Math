from pathlib import Path
import sys,json,numpy as np
from seven19_survivor_conflicts import data
def do(ty,dr,gg,mm,out,want,override=None):
 r=Path(dr);g=int(gg);m=int(mm);d=r/(f'{ty}-back-g{g}-m{m}'if override is None else override);A,I,E,U,lab=data(ty,r);ys=[np.array(json.loads(f.read_text()),dtype='i')for f in sorted(d.glob('y*.json'))];p=Path(out);f=p.open('w');print(int(ty=='P'),g,m,len(ys),int(want),file=f)
 for y in ys:
  es=[(k,sum(1<<s for s in ss),int(v))for (k,ss),v in zip(lab,y[142:])if v];print(*y[:142],len(es),file=f)
  for a in es:print(*a,file=f)
 f.close();print('exported',p,len(ys),flush=True)
if __name__=='__main__':do(*sys.argv[1:])
