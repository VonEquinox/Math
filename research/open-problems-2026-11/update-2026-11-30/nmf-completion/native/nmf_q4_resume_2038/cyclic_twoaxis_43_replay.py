"""Known physical unsigned 9x9 shapes only. Bounded proof of how much the new two-axis signed certificate covers. A signed obstruction to the method is not a nonnegative-rank counterexample; no degree counted."""
from itertools import combinations,permutations
from pathlib import Path
from functools import cache
import time,re,json,sys,os
from actual_hub43_labels import base,witness,tr
from last112_forest_protocol import And,Or,ctx,L,ev
U=lambda x:[j for j in range(x.bit_length())if x>>j&1]
def lay():
 for a0 in combinations(range(1,6),2):
  a=(0,*a0);b=tuple(sorted(set(range(6))-set(a)))
  for bb in permutations(b):
   A=[sum(1<<j for j in a),sum(1<<j for j in b)];B=[1<<i|1<<j for i,j in zip(a,bb)]
   x=lambda L:tuple(sum(x&s for s in L if (x&s).bit_count()==1)for x in range(64))
   yield a,bb,x(A),x(B)
G=tuple(lay())
def drop(E,P):
 for I in combinations(range(9),6):
  red=lambda v:sum(((v>>j)&1)<<i for i,j in enumerate(I))
  A=tuple(map(red,E));V=tuple(map(red,P));Z=[a^b for a,b in zip(A,V)]
  for a,b in permutations(range(9),2):
   w=63^Z[a];x=63^Z[b]
   J=[i for i in range(9)if i not in(a,b)and V[i]]
   if any(V[j]&Z[a]&Z[b]for j in J):continue
   info=[(A[j]&w,A[j]&x,V[j])for j in J]
   for p,r,c,d in G:
    if not any(t&~(c[i]|d[j])for i,j,t in info):return I,a,b,p,r
def clause(E,X,side,w):
 I,a,b,u,v=w
 F=lambda i,j:X[j,i]if not side else X[i,j] # E input is column mask oriented this way
 cols=set(range(9))-{a,b};gA=[{I[i]for i in u},set(I)-{I[i]for i in u}];gB=[{I[i],I[j]}for i,j in zip(u,v)]
 group=lambda i,g:next(s for s in g if i in s)
 act=lambda i,j:F(i,j)if(E[j]>>i&1)else'true'
 neg=lambda x:'(not '+x+')'
 def fail(i,j,t,g):
  return Or([neg(act(i,t)),*[act(h,t)for h in group(i,g)-{i}if E[j]>>h&1]])
 return Or([And([F(i,j),fail(i,j,a,gA),fail(i,j,b,gB)])for j in sorted(cols)for i in I if E[j]>>i&1])
def private_anchor_bound(raw,F):
 out=[]
 for side,E in [(0,raw),(1,tr(raw,9))]:
  v=lambda i,j:F[i,j]if side==0 else F[j,i]
  not_=lambda x:'(not '+x+')'
  for i in range(9):
   poison={h:Or([And([not_(v(i,j)),v(h,j)])for j in U(E[i]&E[h])])for h in range(9)if h!=i}
   p=[]
   for j in U(E[i]):
    w=[v(i,j)]
    for h,o in poison.items():
     if not (E[h]>>j&1):w.append(o)
     else:
      shared=Or([And([v(i,t),v(h,t)])for t in U((E[i]&E[h])&~(1<<j))]);w.append(Or([o,not_(v(h,j)),shared]))
    p.append(And(w))
   out.append('(assert '+Or(p)+')')
 return '\n'.join(out)+'\n'
def exact(raw,limit=100):

 # actual_hub43_labels.base normally interprets raw as the row shore. When raw represents columns
 # of E, P is transposed and formula F invokes that same actual variable on transposed positions.
 st=time.monotonic();g,V=base(raw);g+='\n'+private_anchor_bound(raw,V);C=ctx();ev(C,'(set-option :timeout 10000)\n(set-option :memory_max_size 100)\n'+g)
 sz=0;refs=[];forb=set();stop=None
 for k in range(limit+1):
  ans=ev(C,'(check-sat)');assert ans in ('sat','unknown','unsat'),ans
  if ans!='sat':stop=ans;break
  vv=ev(C,'(get-value ('+' '.join(V.values())+'))');vv={k:a=='true'for k,a in re.findall(r'\((p\d+_\d+) (true|false)\)',vv)}
  X=[sum(1<<j for j in U(m)if vv[V[i,j]])for i,m in enumerate(raw)];root=None
  for s,E,P in ((0,raw,X),(1,tr(raw,9),tr(X,9))):
   w=drop(E,P)
   if w is not None:
    root=(s,w);t=clause(E,V,s,w);assert root not in forb;forb.add(root);refs.append(root);assert not ev(C,'(assert '+t+')');sz+=len(t)
    break
  if root is None:
   stop='no two-axis layout';refs.append(('unresolved signed',X,'older tree exists',bool(witness(raw,X)or witness(tr(raw,9),tr(X,9)))));break
 else:stop='limit'
 L.Z3_del_context(C);return stop,refs,round(time.monotonic()-st,2),sz
if __name__=='__main__':
 p=Path(sys.argv[1]);N=list(map(int,sys.argv[2:]))or[0];data=p.read_text().splitlines()
 for i in N:
  z=list(map(int,data[i].split()));assert len(z)==9 and sum(k.bit_count()for k in z)==43
  r,w,sec,sz=exact(z,int(os.getenv('AXIS_CASE_LIMIT','450')));print('real',p.name,i,'status',r,'witnesses',len(w),'seconds',sec,'SMT chars',sz,flush=True)
  print('replay choices',json.dumps(w,separators=(',',':')),flush=True)
