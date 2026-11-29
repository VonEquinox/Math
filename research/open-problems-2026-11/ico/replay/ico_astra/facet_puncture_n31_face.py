"""When a ten-source, 6D proper cap W between P and deletion of one triangular facet has exactly 31 distinct source circuits on the native slice, W=conv(30 old vertices,x) for a single cap point strictly beyond that facet. Exact whole-support face SAT; free optional sources or positivity never supplied. First produce exact circuit masks directly from brackets. Return either a bijection or UNSAT. No clockouts, via Glucose."""
from pathlib import Path
from collections import Counter
from itertools import permutations,combinations
from functools import cache
import sys
import tempfile,subprocess,os
from itertools import count
from refined_cnf import load
from reflection_search import fs
h=Path(__file__).resolve().parent;D=h/'puncture10';R=range(10)
def circuits(t):
 tag,ci,g,_,N,*v=t;sg=lambda i:1-2*(g>>i&1);A={p:s*(-1)**sum(p[a]>p[b]for a in range(3)for b in range(a+1,3))*sg(p[0])*sg(p[1])*sg(p[2])for j,s in zip(combinations(R,3),v)for p in permutations(j)};C=[]
 for i,j,k in combinations(R,3):
  q=A[i,j,k];Q=(1<<i)|(1<<j)|(1<<k)
  if not q:
   z=next(x for x in R if x!=i and x!=j and A[i,j,x]);
   if A[j,k,z]==A[k,i,z]==A[i,j,z]:C.append(Q)
  else:
   for l in range(k+1,10):
    if -q==A[j,k,l]==A[k,i,l]==A[i,j,l]:C.append(Q|1<<l)
 assert len(C)==len(set(C))==N-1==31 and sum(i.bit_count()==3 for i in C)==8;return tuple(sorted(C))
def targets():
 # All lateral-face subsets modulo the ACTUAL triangle stabilizer, which is full dihedral D3. For independent safety test every physical subset, not modulo symmetry.
 j=next(i for i,v in enumerate(fs)if len(v)==3);F=set(fs[j]);A=[i for i,f in enumerate(fs)if len(F&set(f))==2];assert len(A)==3
 for ia in range(8):
  X={A[i]for i in range(3)if ia>>i&1};Q=[]
  for i,f in enumerate(fs):
   if i==j:continue
   Q.append(frozenset(set(f)|({30}if i in X else set())))
   if i in A and i not in X:Q.append(frozenset(F&set(f)|{30}))
  yield ia,tuple(sorted(tuple(sorted(z))for z in Q))
def cmp(c,F):
 n=len(c);src={frozenset(i for i,s in enumerate(c)if not(s&~a))for a in range(1024)};es=set(s for s in src if len(s)==2);mod=[[r for r in src if len(r)==len(f)]for f in F];T=[set(f)for f in F]
 while True:
  old=sum(map(len,mod));mod=[[a for a in m if all(any(len(a&b)==len(T[i]&T[j])for b in mod[j])for j in range(len(F))if j!=i)]for i,m in enumerate(mod)]
  if not all(mod):return 'ARC_NO',0
  if sum(map(len,mod))==old:break
 mask=(1<<n)-1;ix=range(n);domains=[set(ix)for x in ix];FN=[{i for i,t in enumerate(F)if v in t}for v in ix]
 for rd in range(3):
  new=[set()for _ in ix];ALLOW=[set()for _ in F];cache={}
  for v in ix:
   inc=sorted(FN[v],key=lambda fi:len(mod[fi]));walls=[];extra=[]
   for ss in domains[v]:
    opt=[[o for o in mod[i]if ss in o and all(any(z in domains[w]for w in F[i])for z in o)]for i in inc];l=len(inc);order=sorted(range(l),key=lambda i:len(opt[i]));B=[]
    def grow(j):
     if j==l:
      new[v].add(ss)
      for ii,b in zip(order,B):ALLOW[inc[ii]].add(b)
      return
     ii=order[j];i=inc[ii]
     for b in opt[ii]:
      if all(len(b&g)==len(T[i]&T[inc[kk]])for kk,g in zip(order,B)):
       B.append(b);grow(j+1);B.pop()
    if all(opt):grow(0)
  if any(not a for a in new)or len(set.union(*new))<n:return 'STAR_NO',0
  match={}
  def aug(i,seen):
   for z in new[i]-seen:
    seen.add(z)
    if z not in match or aug(match[z],seen):match[z]=i;return True
   return False
  if not all(aug(i,set())for i in sorted(ix,key=lambda v:len(new[v]))):return 'HALL_NO',0
  m0=[set(u)for u in mod];mod=[list(f)for f in ALLOW];old=domains;domains=new
  if old==new and m0==ALLOW:break
 cgen=count(1);X=[[next(cgen)for j in range(n)]for i in range(n)];Y=[[next(cgen)for j in range(len(ars))]for i,ars in enumerate(mod)];fr=[[-X[i][j]]for i in ix for j in ix if j not in domains[i]]
 for r in X+list(map(list,zip(*X)))+Y:
  fr.append(r);fr.extend([-a,-b]for a,b in combinations(r,2))
 for t,v in enumerate(F):
  for y,s in zip(Y[t],mod[t]):
   for i in s:fr.append([-y,*[X[j][i]for j in v]])
 esT=[(i,j)for i,j in combinations(range(n),2)if sum(i in w and j in w for w in T)>=2]
 for i,j in esT:
  for k in range(n):fr.append([-X[i][k],*[X[j][l]for l in range(n)if frozenset([k,l])in es]])
 with tempfile.TemporaryDirectory()as td:
  td=Path(td);p=td/'a.cnf';pf=td/'a.drat';p.write_text(f'p cnf {next(cgen)-1} {len(fr)}\n'+''.join(' '.join(map(str,t))+' 0\n'for t in fr));e=h.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';s=subprocess.run([e,p,pf],capture_output=True);assert s.returncode in(10,20),s.stderr
  if s.returncode==10:return 'SAT',len(fr)
  a=subprocess.run(['/tmp/ico_drattrim',p,pf],capture_output=True);assert b's VERIFIED' in a.stdout,a.stdout[-300:];return 'DRAT_UNSAT',len(fr)

def run(file):
 C={circuits(list(map(int,l.split())))for l in file.open()};Y=Counter();D0=[]
 for i,c in enumerate(sorted(C)):
  for j,t in targets():
   where,n=cmp(c,t);Y[where]+=1
   if where=='SAT':D0.append((i,j))
 print('PASS searched actual 31-point exact complements of every retained and new cap facet; 8 actual lateral strata per 31-circuit dictionary. Distinct labeled circuits',len(C),'outcomes',dict(Y),'first residuals',D0[:12],flush=True);return Y
if __name__=='__main__':run(D/(sys.argv[1] if len(sys.argv)>1 else 'facet10_shapes12.dat'))
