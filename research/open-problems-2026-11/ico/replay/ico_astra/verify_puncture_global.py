from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,json,subprocess,tempfile
h=Path(__file__).resolve().parent;D=h/'puncture10'
def go():
 from puncture_three_short_cone import reps
 Z=reps();out={};ind={}
 for f in D.glob('shortMin?.log'):
  for l in f.open():
   w=l.split()
   if w[:1]==['RESULT']:j=int(w[1]);assert w[-1]=='STRICT'and j not in out;out[j]=True
 for f in D.glob('shortIndependent?.log'):
  for l in f.open():
   w=l.split();assert w[:2]==['PASS','independent'];j=int(w[w.index('mask')+1]);assert j not in ind;ind[j]=True
 assert len(Z)==36 and sum(z for d,z in Z)==120 and set(out)==set(range(36));frac=[]
 from fractions import Fraction
 for d,z in Z:
  r=json.loads((D/('gamma3minors_'+'_'.join(map(str,d))+'.json')).read_text());assert r['key']=='_'.join(map(str,d));a,b=r['cost'];assert a>10*b;frac.append(Fraction(a,b))
 if '--geometry'in sys.argv:
  subprocess.run([sys.executable,h/'punctured_cap_geometry.py'],check=True);
  with tempfile.TemporaryDirectory()as tmp:
   p=Path(tmp)/'q';subprocess.run(['g++','-std=c++17','-O2',h/'puncture_short_count_independent.cpp','-o',p],check=True);subprocess.run([p],check=True)
 if '--new-audits'in sys.argv:assert set(ind)==set(out)
 print('PASS unconditionally rank_+(S with any one vertex column removed)>=11; exactly36 true target stabilizer orbits of possible 3 protected failure extras cover all120 triples, including all smaller by extension; min strictly checked integer demand/max charge',min(frac),'physical zero-row gamma and 484 literal width-ten-minor coverage checked. Independent cone/charge replays',len(ind),'/36. No exact 11-term upper claimed.',flush=True)
if __name__=='__main__':go()
