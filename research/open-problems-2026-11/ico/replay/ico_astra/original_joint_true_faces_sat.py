"""One exact Boolean relaxation over ALL chosen native supports at once and all 20 triangular+12 pentagonal native facet traces of the regular P. No target label or source symmetry fixed. Unsat must be independently DRAT verified; SAT or cutoff never excluded."""
import sys,tempfile,subprocess,os,hashlib,itertools
from pathlib import Path
from collections import Counter
h=Path(__file__).resolve().parent;cd=h.parent/'ico_mining/external/Cadical/build/cadical';dr=Path('/tmp/ico_drattrim')
def encode(C):
 N=len(C);K=11;tags=[i for i,c in enumerate(C)if c.bit_count()<=3];assert 30<=N<=43 and len(tags)>=11;d=N-30
 T={sum(1<<i for i,c in enumerate(C)if not(c&~m))for m in range(1<<K)}
 M=[(b,m)for b in (3,5)for m in sorted(T)if b<=m.bit_count()<=b+d];nvar=0;Cla=[];ix=lambda m:[i for i in range(N)if m>>i&1]
 def new():
  nonlocal nvar;nvar+=1;return nvar
 one=new();Cla.append((one,));vv=list(map(lambda _:new(),C));F=[new()for t in M]
 def add(*l):
  if one in l:return
  v=tuple(i for i in l if i!=-one);Cla.append(v)
 def thresh(L,k):
  # return literals 'at least 0...k true', with exact Boolean definition
  a=[one]+[-one]*k
  for x in L:
   b=[one]
   for s in range(1,k+1):
    u,w=a[s],a[s-1]
    if w==-one:y=-one
    elif u==-one and w==one:y=x
    else:
     y=new();add(-u,y);add(-x,-w,y);add(-y,u,x);add(-y,u,w)
    b.append(y)
   a=b
  return a
 a=thresh([-x for x in vv],d+1);add(a[d]);add(-a[d+1])
 a=thresh([-vv[i]for i in tags],len(tags)-11+1);add(-a[-1])
 for (b,m),f in zip(M,F):
  o=ix(m);g=len(o)-b;a=thresh([-vv[i]for i in o],g+1);add(-f,a[g]);add(-f,-a[g+1])
 for i in range(N):
  for b in (3,5):
   a=thresh([f for f,(s,m)in zip(F,M)if s==b and m>>i&1],3);add(-vv[i],a[2]);add(-vv[i],-a[3])
 for j in range(len(M)):
  b,m=M[j]
  for k in range(j):
   e,u=M[k];v=ix(u&m);L=(-F[k],-F[j])
   if b==e:
    for a,r in itertools.combinations(v,2):add(*L,-vv[a],-vv[r])
   else:
    for a in v:add(*L,-vv[a],*[vv[r]for r in v if r!=a])
    for a,r,x in itertools.combinations(v,3):add(*L,-vv[a],-vv[r],-vv[x])
 return nvar,Cla
def go(o,j,st,maximum,limit):
 P=h/('nine_nondouble'if o==9 else 'nine_seven');R=P/('reduced.dat'if o==9 else f'reduced{o}.dat');out=P/f'globalFacetSAT{o}_{j}.log';finished={int(l.split()[1])for l in out.read_text().splitlines()if l.startswith('exact ')and l.rstrip().endswith('VERIFIED')}if out.exists()else set()
 survivors=set()
 for f in P.glob(f'star{o}_*.log'):
  for l in f.open():
   a=l.split()
   if a and a[0]=='finished'and a[-1]=='NONE':finished.add(int(a[1]))
 with out.open('a')as log:
  rows=[list(l.split())for l in R.open()];Q=sorted([r for r in rows if int(r[0])%st==j and int(r[5])>=maximum and int(r[0])not in finished],key=lambda x:(int(x[5]),int(x[0])))
  for r in Q:
   idx=int(r[0]);C=list(map(int,r[7:]));nv,cs=encode(C)
   with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as td:
    td=Path(td);f=td/'a.cnf';p=td/'x.prf';buf=f'p cnf {nv} {len(cs)}\n'+''.join(' '.join(map(str,v))+' 0\n'for v in cs);f.write_text(buf);digest=hashlib.sha256(buf.encode()).hexdigest()
    a=subprocess.run([cd,'-t',str(limit),f,p],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if a.returncode==20:
     t=subprocess.run([dr,f,p],capture_output=True);assert b's VERIFIED' in t.stdout,(t.stdout[-200:],t.stderr[-200:]);st0='VERIFIED'
    elif a.returncode==10:st0='RELAXED'
    else:st0='OPEN'
    print('exact',idx,'N',len(C),'vars',nv,'clauses',len(cs),'sha256',digest,'status',st0,flush=True,file=log)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
