"""Find candidate integer cutting-plane duals; verifier does not import this file."""
from residual_rrcb import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import numpy as np
from pathlib import Path
from time import monotonic
import argparse

def alc(S):
 rr=rects(S);M={}
 for i,row in enumerate(S):
  for j,v in enumerate(row):
   if v==O:continue
   M[i,j]=sum(1<<k for k,(a,b) in enumerate(rr) if a>>i&1 and b>>j&1)
 one={k:p for p,k in M.items()}
 two={}
 for p,q in combinations(M,2):
  i,j=p;k,l=q
  if i!=k and j!=l and sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0:
   m=M[p]|M[q]
   # deterministic source for elementary exact verification
   two.setdefault(m,(*p,*q))
 three={}
 ng=set(); fg=set(); zero=set()
 for p,q in combinations(M,2):
  i,j=p;k,l=q
  if i==k or j==l:continue
  val=mul(S[i][l],S[k][j]); prod=mul(S[i][j],S[k][l])
  if val==O: zero.add((p,q))
  if sign(sub(prod,mul((2,0),val)))>0:
   ng.add((p,q))
   if sign(sub(prod,mul((4,0),val)))>0:fg.add((p,q))
 pos=list(M)
 for p,q,w in combinations(pos,3):
  e=[(p,q),(p,w),(q,w)]
  if all(z in fg for z in e) or (all(z in ng for z in e) and any(z in zero for z in e)):
   m=M[p]|M[q]|M[w]
   three.setdefault(m,(*p,*q,*w))
 return rr,one,two,three

def entries(mask):
 while mask:
  q=mask&-mask;mask-=q;yield q.bit_length()-1

def save(outpath,rr,rows,y,k,sz,B,C,d):
 weights=[max(0,round(-float(q)*1_000_000)) for q in y]
 load=[0]*len(rr); total=0; ww=[]
 for i,(U,h,v) in enumerate(rows):
  m=weights[i]
  if not m:continue
  total+=m*h;ww.append([m,*v])
  for a in entries(U):load[a]+=m
 best=max(load)
 print('exact check',total,best,'vs',k*best,flush=True)
 if total<=k*best:return False
 out={'clauses':ww,'demand_sum':total,'max_load':best,'budget':k,
      'shape':sz,'fold_masks':[B,C],'fold_cost':d,'rect_count':len(rr)}
 outpath.write_text(json.dumps(out,separators=(',',':'))+'\n')
 return True

def scout(d,B,C,S,choose=100,secs=120):
 t0=monotonic()
 rr,one,two,three=alc(S)
 n=len(rr);k=11-d
 print('exact input',d,B,C,n,len(one),len(two),len(three),'init',monotonic()-t0,flush=True)
 npack=len(rr);sz=(len(S),len(S[0]))
 # Add initial support requirements in full. Refinements emerge from the violated list.
 rows=[(u,1,v) for u,v in one.items()]; old=set()
 cols=np.ones(n)
 for h in range(80):
  I=[0]; J=[]
  for (m,sg,_w) in rows:
   J.extend(entries(m)); I.append(len(J))
  mat=csr_matrix((-np.ones(len(J)),J,I),shape=(len(rows),n))
  b=-np.array([h for _,h,_ in rows])
  sol=linprog(cols,A_ub=mat,b_ub=b,bounds=(0,None),method='highs',
              options={'time_limit':max(2,secs-(monotonic()-t0))})
  if not sol.success:
   print('LP failed scout',sol.message,flush=True);return
  u=sol.fun
  print(h,len(rows),u,'time',monotonic()-t0,flush=True)
  if u>k:
   if save(here/f'rrcb_cost{d}_triple_weights.json',rr,rows,sol.ineqlin.marginals,k,sz,B,C,d):return
  bmask=[(1<<j,float(v)) for j,v in enumerate(sol.x) if v>1e-8]
  gaps=sorted((sum(a for j,a in bmask if j&m)-q,m,q) for q,table in ((2,two),(3,three)) for m in table if (q,m) not in old)
  gaps=[(o,m,q) for o,m,q in gaps if o < -1e-7]
  if not gaps:return
  for _,m,q in gaps[:choose]:
   rows.append((m,q,(two if q==2 else three)[m]));old.add((q,m))
  if monotonic()-t0>secs:return

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cost',default=2,type=int);p.add_argument('--choose',default=150,type=int);p.add_argument('--secs',default=90,type=int);a=p.parse_args()
 for d,B,C,S,r in smaller_screen():
  if (d,B) not in {(2,393967375),(4,121308943)} or d!=a.cost:continue
  scout(d,B,C,S,a.choose,a.secs)
