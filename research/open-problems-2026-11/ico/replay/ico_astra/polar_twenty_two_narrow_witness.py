"""The unique projective four-dimensional 22-vertex section-extension of P° with at most two vertices on one open shore (proof of uniqueness: saturated 12 native double-chords at a true ideal 2-fold pole). Export a full literal model and study its OWN xc, not to be confused with native xc."""
from original16_exact_finish import P,E,O,ONE,sign,div,mul,sub,add,neg,plus,minus,scale,sumq,Q
from original19_contact_models import en,num
from pathlib import Path
from itertools import combinations
import json,sys
h=Path(__file__).resolve().parent;out=h/'polar_22_two_shore'
def build():
 X=[tuple(div(z,v[3])for z in v)for v in E];AX=(ONE,O,O,O);pairs=[];B=[]
 for x,y in combinations(range(32),2):
  w=minus(X[y],X[x])
  if any(t!=O for t in w[1:]):continue
  if sign(w[0])<0:x,y=y,x;w=minus(X[y],X[x])
  a=div(ONE,w[0]);b=scale(a,X[x]);assert plus(b,AX)==scale(a,X[y]);pairs.append([x,y]);B.append(b)
 assert len(pairs)==12;G={v for u in pairs for v in u};assert len(G)==24;missing=sorted(set(range(32))-G)
 tau=div(min((b[3]for b in B),key=lambda z:Order(z)),(2,0));S=[];A=[(O,O,O,tau),(ONE,O,O,tau)]
 BB=[tuple(x[:3])+(sub(x[3],tau),)for x in B];assert all(sign(w[3])>0 for w in A+BB)
 V=[tuple(div(z,w[3])for z in w[:3])+(div((l,0),w[3]),)for w,l in [(a,1)for a in A]+[(b,-1)for b in BB]]+[X[i][:3]+(O,)for i in missing]
 for x,y in pairs:assert X[x][1:]==X[y][1:] and X[x][0]==neg(X[y][0])
 assert all(X[j][0]==O for j in missing);assert len(V)==22
 od=dict(vertices=en(V),pairs=pairs,missing=missing);out.mkdir(exist_ok=True);(out/'witness.json').write_text(json.dumps(od,separators=(',',':'))+'\n')
 print('PASS exact 2+12+8 narrow equality witness: all12 columns cross to two distinct true natives. Eight missing natives on the mirror plane and no cross outside; all 32 physical vertices, data',pairs,missing,flush=True);return V
class Order:
 def __init__(self,x):self.x=x
 def __lt__(self,y):return sign(sub(self.x,y.x))<0
def hull():
 import inspect
 from original17_facets import facets
 f=out/'facets.json';c=inspect.getsource(facets).replace("h/'original_seventeen_facets.json'","of").replace('all 17 are extreme','all 22 are extreme');ns={};exec(c,dict(facets.__globals__,of=f),ns);V=build();ns['facets']([r+(ONE,)for r in V])
def prove(rep=False):
 import polar_b17_last_joint as hp
 from original19_contact_models import num
 f=out/'facets.json'
 if not f.exists():hull()
 B=num(json.loads(f.read_text())['S']);hp.get=lambda _:B;hp.run(1,1800,rep,0,0,'polar_22_two_shore_intrinsic')
if __name__=='__main__':
 if '--hull'in sys.argv:hull()
 elif '--prove'in sys.argv:prove('--replay'in sys.argv)
 else:build()
