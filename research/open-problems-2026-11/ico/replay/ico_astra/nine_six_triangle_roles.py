"""Exact genuine 11-label quotas from three nonconcurrent rich lines: two each in Gamma_L1,L2 (the opposite light antipodal pair only), two in Gamma_(L1+L2) forced onto their own heavy block, five others forbidden all actual heavy marks. Covers additional unmarked/nonfailed source circuits conservatively. Optimization merely PROPOSES nonnegative rational weights, audited on every exact admissible rectangle."""
from ten_seven_role_quota import cat,weight,audit,F
from itertools import combinations
from pathlib import Path
import sys,json
h=Path(__file__).resolve().parent;O=h/'nine_intersect';db=O/'triangle_pencil_candidates.json'
def H(t):return sum(1<<j for j in t)
def menu(U,must,no):
 return sorted({(r,c&~no)for r,c in U if not(must&~c)and c&~no})
def build(a,b,q,t):
 d=tuple(sorted((*a,*b,*q,*t)));A,B,Q,T=map(H,(a,b,q,t));l=tuple(sorted((*a,*b)))
 # The two doubles on a own no antipodal marks on b, conversely for b; each of the c,d owns all marks in its own heavy block, and none in the other three blocks. Other five cannot belong to any heavy 3-slot circuit.
 return [menu(cat(b),0,B),menu(cat(a),0,A),menu(cat(l),Q,A|B|T),menu(cat(l),T,A|B|Q),menu(cat(d),0,Q|T)],[2,2,1,1,5]
def run(k,step):
 X=json.loads(db.read_text());rows=X['T11']+X['T12'];res={};fd=O/'triangle_quota';fd.mkdir(exist_ok=True)
 for i,row in enumerate(rows):
  if i%step!=k:continue
  a,b,q,t=map(tuple,row);G,M=build(a,b,q,t);f=fd/f'{i}.json'
  if f.exists():
   data=json.loads(f.read_text());assert data['row']==list(map(list,row));st=data['st'];w=[(j,F(z))for j,z in data['w']]
  else:w,st=weight(G,M)
  if st=='strict':
   d,c,caps=audit(G,M,w);assert d>c
  if st=='none':assert not all(G)
  if not f.exists():f.write_text(json.dumps({'row':row,'st':st,'w':[(j,str(z))for j,z in w]},separators=(',',':'))+'\n')
  print('row',i,'arity',sum(map(len,row)),'status',st,'menu sizes',list(map(len,G)),flush=True);res[st]=res.get(st,0)+1
 print('PASS exact quantitative three independent planes native 11-source role capacities',res,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
