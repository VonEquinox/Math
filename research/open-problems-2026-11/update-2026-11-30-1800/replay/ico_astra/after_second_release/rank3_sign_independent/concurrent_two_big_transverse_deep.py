"""Actual W20/22 exact label/shape budgets for the 71 m3 transverse-dense
arrangement profiles left after true physical width saturation."""
from pathlib import Path
import sys
ME=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(ME.parent))
from replay_common import *
import json,subprocess,tempfile,argparse
from native_global_balance_joint_exact import Gp
cli=argparse.ArgumentParser();cli.add_argument('--circuits',type=int); cli.add_argument('--catalog',default='concurrent_two_big_transverse_profiles.json'); cli.add_argument('--tag',default='');opt=cli.parse_args()
Ptag=opt.tag+(f'_N{opt.circuits}' if opt.circuits else '')
p=(R/'t10_four_singleton_w20_saturated.py').read_text()
g={**globals()};exec(p[p.index('G=tuple'):p.index('def canon')],g)
G,GA,sets,K,vertex,eqv=(g[j]for j in ('G','GA','sets','K','vertex','eqv'))
sets=set(sets)|{mask(J)for k in (1,2)for J in combinations(range(30),k)}
assert len(sets)==8476
models=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
R0=[mask(i for i,x in enumerate(z)if x!=O)for z in S]
I=[]
for w in (20,22,26,28,30):
 D={tuple(sorted(vertex(E,Z))):(E,Z)for E,Z,p in models if p[0][-1]==w}
 rem=set(D)
 while rem:
  key=min(rem);E,Z=D[key];Vt=vertex(E,Z);QQ={eqv(Vt,g,r)for g,r in GA}
  assert QQ<=rem;rem-=QQ
  R0=tuple(mask(i for i,x in enumerate(z)if x!=O)for z in S)
  Vs=[i for i,(m,z)in enumerate(Vt)if m.bit_count()>1]
  stab=[(g,r)for g,r in GA if eqv(Vt,g,r)==key]
  d={p:i for i,p in enumerate(Vt)}
  for N in range(19,31):
   if opt.circuits is not None and opt.circuits!=N:continue
   if N+1<w:continue
   M=len(Z)
   E0=[mask(x)for x in E]
   VG=mask(Vs)
   choices=[J for J in map(mask,(U for k in range(len(Vs)+1)for U in combinations(Vs,k)))if J.bit_count()+30-sum(x&J==x for x in E0)<=N+1]
   remaining=set(choices)
   while remaining:
    f=min(remaining);U=set(bits(f))
    def imap(g,r):return {a:d[(g0(Vt[a][0],g),g0(Vt[a][1],r))]for a in U}
    g0=g['im']
    suite={mask(imap(q,r).values())for q,r in stab};assert suite<=remaining
    remaining-=suite
    stab0=[imap(q,r)for q,r in stab if mask(imap(q,r).values())==f]
    Us=sorted(U);b0=[]
    todo=set(U)
    while todo:
     b=min(todo);Q={m[b]for m in stab0};assert Q<=todo;todo-=Q;b0.append(Us.index(b))
    ext=[j for j,a in enumerate(E)if any(i not in U for i in a)]
    G0=[1<<(len(U)+ext.index(j))if j in ext else mask(Us.index(i)for i in a)for j,a in enumerate(E)]
    G1=[mask(Us.index(i)for i in a if i in U)for a in E]
    D0=[((1<<32)-1)^Z[i]for i in Us]+[R0[j]for j in ext]
    assert len(D0)<=N+1 and len(D0)==len(U)+len(ext)
    assert all(sum(v!=0 for v in q)==4 and set(q)<={-1,0,1}for q in A)
    I.append((w,N,N+1-len(D0),len(D0),len(U),len(b0),*b0,*G0,*G1,*D0))
    print('actual labelled W inventory',len(I)-1,'width',w,'N',N,'spare',N+1-len(D0),'shared endpoints',len(U),'b reps',len(b0),flush=True)
X=json.loads((ME/opt.catalog).read_text())
assert all(r[0]<=30 for r in X)
Z0=[len(X)]
for i,(n,a,c,H0,s0,t,k)in enumerate(X):Z0.extend([n,i,*s0,*k,*a,*c,*H0])
Z0.extend([*(i for e in K for i in e),len(sets),*sorted(sets),*[mask(i for i,x in enumerate(a)if x>0)for a in A],*[mask(i for i,x in enumerate(a)if x<0)for a in A],*R0,len(I)])
K0=[tuple(map(int,s.split()))for s in (ME/f'concurrent_two_big_transverse_physical{Ptag}_candidates.dat').open() if s.strip()]
Z0.append(len(K0))
for i,w,n,d,j,b,f,g,h,k in K0:Z0.extend((i,j,b,f,g,h,k))
for U in I:Z0.extend(U)
with tempfile.TemporaryDirectory(prefix='ico_transverse_dense_m3_')as td:
 exe=Path(td)/'proof'
 subprocess.run(['g++','-std=c++17','-O3','-march=native',ME/'concurrent_two_big_transverse_deep.cpp','-o',exe],check=True)
 with(ME/f'concurrent_two_big_transverse_deep{Ptag}_candidates.dat').open('w')as f:
  subprocess.run([exe],input=' '.join(map(str,Z0))+'\n',text=True,stdout=f,check=True)
