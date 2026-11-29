from refined_cnf import *
from reflection_search import Gtab,action
from itertools import combinations
import shutil

def make28():
 S0=load(False);J=list(range(2,30));S=[[r[j] for j in J]for r in S0];base='/tmp/ico_28base.cnf';out='/tmp/ico_28w10.cnf';L=range(10);encode(S,10,base,best_fooling(S,3));B,C=393967375,72931325;cuts=set();
 for z in (here/'half_delete').glob('*.json'):
  src=json.loads(z.read_text());
  if not src.get('verified'):continue
  t=src['type'];i=src['deleted'];b,c=(B^(1<<i),C) if t=='r' else(B,C^(1<<i))
  for x,y in Gtab:
   p,q=action(x,b),action(y,c)
   if q&3==0:cuts.add((p,q))
 # Require every label's rectangle hit every included rank-ten core.
 cs=[]
 for b,c in sorted(cuts):
  for l in L:
   cs.append([1+i*10+l for i in range(32) if b>>i&1]);cs.append([1+32*10+j*10+l for j,v in enumerate(J) if c>>v&1]);
 with open(base,'rb') as r,open(out,'wb') as w:
  a=r.readline().split();nv,oc=map(int,a[2:]);w.write(f'p cnf {nv} {oc+len(cs)}\n'.encode());shutil.copyfileobj(r,w)
  for z in cs:w.write((' '.join(map(str,z))+' 0\n').encode())
 print('contained certified rank-ten minors',len(cuts),'extra direct shore clauses',len(cs),flush=True)
if __name__=='__main__':make28()
