"""Independent finite SAT cross-check for a fixed 12-responder minimum (five-cut case). Remaining two anonymous real original hyperplanes get GLOBAL membership variables. For each colour forbid the actual minimal nonflat triples and quadruples induced on every 3D Boolean section. A real cover yields a satisfying assignment; UNSAT excludes the branch, UNKNOWN never does. Primary publication proof does not trust a black-box status."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys,os
from seven19_z3_native_probe import SMT
from seven19_backbone_local import parts,faces
from seven19_trigger_sources import E7
@lru_cache(None)
def circuits():
 F=faces();bad={m for m in range(128)if not any((m&q)==m for q in F)};sm=[m for m in bad if all((m^(1<<j))not in bad for j in range(7)if m>>j&1)];U=set()
 for B in parts(4):
  idx=[min((t:=sum(B[j]for j in range(3)if s>>j&1)),255^t)for s in range(1,8)]
  for m in sm:U.add(tuple(sorted(idx[j]for j in range(7)if m>>j&1)))
 return sorted(U,key=lambda x:(len(x),x))
def parse(inp):
 l=Path(inp).read_text().splitlines();g,L,N,nA,*old=map(int,l[0].split());assert L==2;D=list(map(int,l[1].split()));X=[];V=[]
 for z in l[2:2+N]:
  a,b,*v=map(int,z.split());X.append(a+(b<<64));V.append(v)
 return g,old,D,X,V
def sc(x,y):return 'false'if x else 'true'
def card(q,k,op):
 if op=='at-least':
  if k<=0:return 'true'
  if k>len(q):return 'false'
 else:
  if k<0:return 'false'
  if k>=len(q):return 'true'
 return '((_ '+op+' '+str(k)+') '+' '.join(q)+')'
def make(inp,m,both=True):
 g,old,D,H,V=parse(inp);du=[j for j,v in enumerate(V)if sum(t>=0 for t in v)==2];sel=[du[j]for j in range(len(du))if m>>j&1];sg=[f'x{i}'for i in range(len(H))];cls=[old[e]|sum(1<<V[j][e]for j in sel if V[j][e]>=0)for e in range(5)];tri=[sum(1<<E7.index(pair)for pair in combinations(t,2))for t in combinations(range(7),3)]; asserts=[];inds=[]
 for e in range(5):
  single=[j for j,v in enumerate(V)if v[e]>=0 and sum(a>=0 for a in v)==1 and not(cls[e]>>v[e]&1) and not any((t&(cls[e]|1<<v[e]))==t for t in tri)];r=max(0,7-cls[e].bit_count())
  if not r:continue
  inds+=single;X=[sg[j]for j in single];asserts+=[card(X,r,'at-least'),card(X,r,'at-most')]
  for b in range(21):asserts+=[card([sg[j]for j in single if V[j][e]==b],1,'at-most')]
  for t in tri:asserts+=[card([sg[j]for j in single if t>>V[j][e]&1],2-(t&cls[e]).bit_count(),'at-most')]
 free=lambda c,s:f'y{c}_{s}';Z=circuits()if both else[c for c in circuits()if len(c)==3]
 for c in (0,1):
  for Q in Z:asserts.append('(not (and '+' '.join(free(c,s)for s in Q)+'))')
 for s in range(1,128):
  req=D[s-1]-sum(H[j]>>s&1 for j in sel);a=[sg[j]for j in inds if H[j]>>s&1]+[free(c,s)for c in(0,1)];asserts.append(card(a,req,'at-least'))
 dec=[sg[j]for j in inds]+[free(c,s)for c in(0,1)for s in range(1,128)]
 return '\n'.join([f'(declare-const {v} Bool)'for v in dec]+['(assert '+v+')'for v in asserts if v!='true'])
def go(d,mm,out,ms):
 d=Path(d);out=Path(out);out.mkdir(parents=True,exist_ok=True);ms=int(ms)
 masks=list(map(int,Path(mm).read_text().split()));import random;random.Random(127831).shuffle(masks)
 for m in masks:
  f=out/str(m)
  if f.exists():continue
  r=SMT();txt=make(d/'input',m);v=r.call(f'(set-option :timeout {ms})\n(set-logic QF_FD)\n'+txt+'\n(check-sat)');f.write_text(v);print(m,v.strip(),flush=True);import ctypes as cc;r.lib.Z3_del_context.argtypes=[cc.c_void_p];r.lib.Z3_del_context(r.ctx)
if __name__=='__main__':go(*sys.argv[1:])
