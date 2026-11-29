"""Add genuinely joint rank-one capacity constraints to the maximal-refined-cover relaxation.
Uses only entries private after maximal inflation (and hence private before it). No heuristic cut.
"""
import argparse,hashlib,sys,json
from pathlib import Path
from refined_cnf import load,sign,sub,mul,O,combinations

def augment(S,base,k,out,mode='all'):
 n,m=len(S),len(S[0]);P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O]; D=set(P); lab=range(k)
 # Independent DIMACS numbering of a,b,z,t. Rebuild exactly the generator's first IDs.
 next_id=(n+m)*k;tv={};zmap={}
 for i,j in P:
  for l in lab:next_id+=1;zmap[i,j,l]=next_id
  for l in lab:next_id+=1;tv[i,j,l]=next_id
 first=Path(base).open('rb').readline().split();oldn,oldc=map(int,first[2:]);assert oldn>=next_id;prev=next_id;next_id=oldn;vars={};
 def V(*q):
  nonlocal next_id
  if q not in vars:next_id+=1;vars[q]=next_id
  return vars[q]
 tmp=Path(out+'.append');cc=0
 with tmp.open('wb') as put:
  def add(*xs):
   nonlocal cc;put.write((' '.join(map(str,xs))+' 0\n').encode());cc+=1
  cases=[0,0];bucket={}
  def heavy(i,j,l):return V('h',i,j,l)
  def full(i,j,l):return V('f',i,j,l)
  for i,j in P:
   for l in lab:
    # actual factor nonzero for every row and col having a private positive in that component
    t=tv[i,j,l]; add(-t,V('r',i,l));add(-t,V('c',j,l));add(-t,full(i,j,l)); add(-full(i,j,l),heavy(i,j,l));
   for a,b in combinations(lab,2):add(-heavy(i,j,a),-heavy(i,j,b))
   for a in lab:
    for b in lab:
     if b!=a:add(-full(i,j,a),-V('r',i,b),-V('c',j,b))
  for (i,j),(a,b) in combinations(P,2):
   if i==a or j==b or (i,b) not in D or (a,j) not in D:continue
   A=mul(S[i][j],S[a][b]);B=mul(S[i][b],S[a][j]);sg=sign(sub(A,B))
   if sg>0:continue
   if sg==0:fn=full;cases[0]+=1
   elif mode!='equal' and sign(sub(mul((2,0),A),B))>0:fn=heavy;cases[1]+=1
   else:continue
   for l in lab:
    # full can recursively propagate equalities, also seeds actual potentially expanded edges
    x=-full(i,j,l);y=-full(a,b,l);add(x,y,fn(i,b,l));add(x,y,fn(a,j,l))
  # Whenever a cell is fully forced, its two shores must in fact be nonzero (including newly inferred full cells).
  for i,j in P:
   for l in lab:add(-full(i,j,l),V('r',i,l));add(-full(i,j,l),V('c',j,l))
 with open(base,'rb') as f,open(out,'wb') as g,tmp.open('rb') as f2:
  import shutil
  f.readline();g.write(f'p cnf {next_id} {oldc+cc}\n'.encode());shutil.copyfileobj(f,g);shutil.copyfileobj(f2,g)
 tmp.unlink();print('vars and clauses',next_id,oldc+cc,'added',next_id-oldn,cc,'equal and >half cases',cases,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('out');p.add_argument('--mode',choices=['all','equal'],default='all');p.add_argument('--width',type=int,default=11);p.add_argument('--fold',action='store_true');t=p.parse_args();augment(load(t.fold),t.base,t.width,t.out,t.mode)
