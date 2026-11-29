"""Direct width-nine refined-cover scouting. SAT verified independently."""
from ctypes import *
from pathlib import Path
from itertools import combinations
from residual_screen import *
import argparse,re,json
def ctx_call(spec):
 q=CDLL('libz3.so.4')
 def f(n,r,t):
  a=getattr(q,n);a.restype=r;a.argtypes=t;return a
 mk=f('Z3_mk_config',c_void_p,[])
 cx=f('Z3_mk_context',c_void_p,[c_void_p])
 ev=f('Z3_eval_smtlib2_string',c_char_p,[c_void_p,c_char_p])
 cfg=mk();ctx=cx(cfg)
 for ss in spec:
  yield ev(ctx,ss.encode()).decode()

def solve(S,k,timeout,path=None):
 n,m=len(S),len(S[0])
 p=[[S[i][j]!=O for j in range(m)] for i in range(n)]
 pos=[(i,j) for i in range(n) for j in range(m) if p[i][j]]
 R=lambda i,l:f'u_{i}_{l}'
 C=lambda j,l:f'v_{j}_{l}'
 Z=lambda i,j,l:f'z_{i}_{j}_{l}'
 P=lambda i,j,l:f'p_{i}_{j}_{l}'
 OR=lambda xs:'(or '+' '.join(xs)+')'
 AND=lambda xs:'(and '+' '.join(xs)+')'
 NE=lambda x:'(not '+x+')'
 L=range(k); A=['(set-logic QF_BV)',f'(set-option :timeout {timeout})']
 syms=[]
 for f,q in ((R,n),(C,m)):
  for i in range(q):
   for l in L:
    v=f(i,l);syms.append(v);A.append(f'(declare-const {v} Bool)')
 for i,j in pos:
  for l in L:
   A.append(f'(declare-const {Z(i,j,l)} Bool)')
   A.append(f'(declare-const {P(i,j,l)} Bool)')
  for l in L:
   z=Z(i,j,l);b=P(i,j,l)
   A.append(f'(assert (= {z} (and {R(i,l)} {C(j,l)})))')
   A.append(f'(assert (= {b} {AND([z]+[NE(Z(i,j,c)) for c in L if c!=l])}))')
  A.append(f'(assert {OR([Z(i,j,l) for l in L])})')
 for i in range(n):
  for j in range(m):
   if not p[i][j]:
    for l in L:A.append(f'(assert (or {NE(R(i,l))} {NE(C(j,l))}))')
 for l in L:
  A.append(f'(assert {OR([P(i,j,l) for i,j in pos])})') # minimality follows from RCB>=9
  for i in range(n):
   A.append(f'(assert {OR([R(i,l)]+[C(j,l) for j in range(m) if not p[i][j]])})')
  for j in range(m):
   A.append(f'(assert {OR([C(j,l)]+[R(i,l) for i in range(n) if not p[i][j]])})')
 def bv(l):
  a=[f'(ite {R(i,l)} #b1 #b0)' for i in range(n)]
  return '(concat '+ ' '.join(a)+')'
 for l in range(k-1):
  A.append(f'(assert (bvult {bv(l)} {bv(l+1)}))')
 D=[]
 for (i,j),(h,g) in combinations(pos,2):
  if i==h or j==g:continue
  if sign(sub(mul(S[i][j],S[h][g]),mul(S[i][g],S[h][j])))>0:
   D.append((i,j,h,g))
   for l in L:A.append(f'(assert (or {NE(P(i,j,l))} {NE(P(h,g,l))}))')
 A.append('(check-sat)')
 ss='\n'.join(A)+'\n'
 print('building direct model',n,m,k,'constraints',len(A),'strict comparisons',len(D),'bytes',len(ss),flush=True)
 if path:Path(path).write_text(ss)
 res=ctx_call([ss,'(get-value ('+' '.join(syms)+'))'])
 status=next(res);print(status,flush=True)
 assert '(error' not in status
 if status.strip()=='sat':
  vv=dict(re.findall(r'\(([uv]_\d+_\d+) (true|false)\)',next(res)))
  assert len(vv)==len(syms)
  rects=[]
  for l in L:
   a=sum(1<<i for i in range(n) if vv[R(i,l)]=='true')
   b=sum(1<<j for j in range(m) if vv[C(j,l)]=='true'); rects.append([a,b])
  M=lambda i,j:sum(1<<l for l,(a,b) in enumerate(rects) if a>>i&1 and b>>j&1)
  assert all(bool(M(i,j))==p[i][j] for i in range(n) for j in range(m))
  assert all((M(i,j)|M(h,g)).bit_count()>=2 for i,j,h,g in D)
  (here/'d2_rrcb_widthnine_support.json').write_text(json.dumps(rects)+'\n')
  print('EXACT RRCB WITNESS',rects,flush=True)

if __name__=='__main__':
 A=argparse.ArgumentParser();A.add_argument('--timeout',type=int,default=180000);A.add_argument('--save');args=A.parse_args()
 d,B,C,S,_=next(q for q in smaller_screen() if q[0]==2);solve(S,11-d,args.timeout,args.save)
