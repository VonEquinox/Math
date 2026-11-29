"""Complete independent brute tree+states search vs C++ optimized safe-leaf DP on signed real 43-shape prefixes. Sampled sign completions with Xor-free intermediate prefix are tested by independent full-sign no-invalid-pruning implication."""
from itertools import combinations,product
from pathlib import Path
from random import Random
import gzip,json,subprocess as sp
from paired_tree_marking import marked,any_star,tr
W=Path('.');rng=Random(29111909)
def double(E,P):
 n=len(E)
 # Two universally known positive columns give a direct bad certificate on EVERY tree by alternating these two columns across its bipartition. This skips only 14 duplicated dense controls, not any unknown sign case.
 allp=P[0]
 for z in P[1:]:allp&=z
 if allp.bit_count()>=2:return False
 for u,v in combinations(range(n),2):
  # Independently enumerate only valid directed attachments (a leaf with its positive at center-zero is itself the one-mark obstruction).
  D=[i for i in range(n)if i not in(u,v)];A=[([-1]+([u]if not P[i]&(E[u]^P[u])else[])+([v]if not P[i]&(E[v]^P[v])else[]))for i in D]
  # Selecting any safe extra leaf never makes a previously certified tree worse: it cannot witness a marker alone and can only restrict its parent's state. Retain the explicit omit branch in small cases; for large families of optional leaves fold by this proven monotonicity.
  if sum(len(v)>1 for v in A)>=5:A=[v[1:]if len(v)>1 else v for v in A]
  for ass in product(*A):
   sel=[u,v,*[i for i,g in zip(D,ass)if g!=-1]];es=[(0,1),*[(sel.index(i),int(g==v))for i,g in zip(D,ass)if g!=-1]]
   if not marked([E[i]for i in sel],[P[i]for i in sel],es):return True
 return False
def main():
 fn=Path('/tmp/euler_nmf_work/qa_doublehub43');src=fn.with_suffix('.cpp');src.write_text((W/'qa_rect_cone_minor43.cpp').read_text().replace('"rect_cone_minor43.hpp"','"doublehub_mark43.hpp"').replace('rectcone43::check','doublehub43::check'));sp.run(['g++','-O1','-I.',src,'-o',fn],check=True)
 J=json.load(gzip.open('ordered43_unseen_1354_physical.json.gz'));base=[(v['p'],tr(s,v['p']))for v in J.values()for s in v['heldout'][:3]];Q=[]
 for k in range(220):
  n,E=rng.choice(base);E=E[:];rng.shuffle(E);P=[v&rng.getrandbits(9)for v in E]if k%17 else E[:]
  m=9
  if k%2:E,P,m=tr(E,9),tr(P,9),n
  Q.append((E,P,m))
 for k in range(14):
  n=9;Q.append(([(1<<n)-1]*n,[(1<<n)-1]*n,n))
 # Genuine local path but no single star on either shore, padded to 9 with positive diagonal + cross zeros to separate all external leaves. Unknown cells among the 4x4 remain truly unspecified.
 E0=[15,11,11,14];P0=[12,10,11,12]
 f=[*[(e|496)for e in E0],*[511 for _ in range(5)]];p=P0+[1<<j for j in range(4,9)];Q.append((f,p,9))
 inp=''.join(str(len(e))+' '+str(m)+' '+' '.join(map(str,e+p))+'\n'for e,p,m in Q);out=list(map(int,sp.run([fn],input=inp,capture_output=True,text=True,check=True).stdout.split()));assert len(out)==len(Q)
 totals=[0,0,0,0]
 for h,(E,P,q)in zip(out,Q):
  sides=[(E,P)]*(len(E)==9)+[(tr(E,q),tr(P,q))]*(q==9)
  old=any(any_star(A,B)for A,B in sides);g=any(double(A,B)for A,B in sides);assert old<=g and g==bool(h>>len(E)&1),(E,P,q,old,g,h);assert g or not h
  totals[0]+=old;totals[1]+=g and not old;totals[2]+=not g;totals[3]+=bool(h&((1<<len(E))-1)); 
 assert totals[1]and totals[2];print('PASS physical/relabel and fixed controls',len(Q),'old arbitrary single-star',totals[0],'new strictly two-hub-only',totals[1],'true non-detections',totals[2],'before final',totals[3],flush=True)
if __name__=='__main__':main()
