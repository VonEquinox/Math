"""Exact multiaffine determinant certificate. Every possible actual T at a remaining cost20 cut has 20 true vertices; the singly-serving vertices lie on the relatively open-from-missing segment of a particular interval. Supporting functionals may move with T. T dependencies and zeros are classified uniformly over the ENTIRE independent parameter box, including zero displacements, not a derivative or an interior sample."""
from polar_b20_true_moving_endpoints import payload
from polar_b19_intrinsic_mother import mother,h,inf,SS
from ten_seven_three_pair_box import sign,F,lcm
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
import json,subprocess,sys
def A(x,y):return x[0]+y[0],x[1]+y[1]
def mult(x,y):return x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1]
def Z(x):return -x[0],-x[1]
O=(0,0)
def raw(k,r):
 a,X=payload(k,r);V,E,inc,G=inf(k);piv,_=mother(k);kept=[i for i in range(len(V))if not r>>i&1];J=[j for j,e in enumerate(E)if any(r>>v&1 for v in e)];uu=[tuple(v[i]for i in piv)for v in V]+[tuple(SS[i][j]for i in piv)for j in J];vec=[]
 for v in uu:
  den=lcm(*(F(u).denominator for q in v for u in q));vec.append(tuple(tuple(int(u*den)for u in q)for q in v))
 intervals=[(i,)for i in kept]
 for j0,j in enumerate(J):
  m=next(v for v in E[j]if r>>v&1);rr=r^(1<<m);cost=len(V)-rr.bit_count()+sum(any(rr>>v&1 for v in e)for e in E);assert cost<20 # this mandatory physical ambient submatrix already contradicts eleven slots whenever this endpoint is present anywhere in T
  intervals.append((len(V)+j0,m))
 return vec,intervals
def make(k,r):
 V,I=raw(k,r);n=len(I);assert n==20
 @lru_cache(None)
 def det(ix):
  if not ix:return(1,0)
  t=O;d=len(ix)-1
  for j,u in enumerate(ix):
   v=mult(V[u][d],det(ix[:j]+ix[j+1:]));t=A(t,v if (d+j)%2==0 else Z(v))
  return t
 @lru_cache(None)
 def sign1(x):
  if len(set(x))<len(x):return 0
  s=sign(det(tuple(sorted(x))));return -s if sum(i>j for t,i in enumerate(x)for j in x[t+1:])%2 else s
 # sign1 with rows sorted by native T label. Each determinant multiaffine, so the convex hull of its endpoint values contains its entire real range; nonzero baseline t=0 gives a strict bound since its tensor Bernstein coefficient stays positive everywhere in [0,1)^number.
 E={}
 for cc in combinations(range(n),5):
  vv=[sign1(z)for z in product(*(I[t]for t in cc))];E[cc]=(min(vv),max(vv),vv[0])
 rows=set();allrows=[];ct=Counter()
 for cb in combinations(range(n),4):
  vv=[(0,0,0)]*n
  for j in range(n):
   if j in cb:continue
   tr=E[tuple(sorted([*cb,j]))];sg=-1 if sum(t>j for t in cb)%2 else 1;vv[j]=tr if sg==1 else(-tr[1],-tr[0],-tr[2])
  lo=min(t[0]for t in vv);hi=max(t[1]for t in vv)
  if lo<0 and hi>0 or lo==hi==0:continue
  z=sum(1<<i for i,t in enumerate(vv)if t[0]==t[1]==0);p=sum(1<<i for i,t in enumerate(vv)if t[2]);assert z.bit_count()>=4 and not(z&p)
  if p:rows.add((z,p));allrows.append([list(cb),z,p]);ct['uniform signed facets']+=1
 rows=sorted(rows);F=h/f'polar_b20_moving_facets_{k}_{r}.json';F.write_text(json.dumps({'k':k,'r':r,'rows':rows,'witnesses':allrows},separators=(',',':'))+'\n')
 P=[(i,j)for i,(z,p)in enumerate(rows)for j in range(n)if p>>j&1];N=[]
 for q,(i,j)in enumerate(P):
  nbs=[t for t,(b,l)in enumerate(P[:q])if rows[i][0]>>l&1 or rows[b][0]>>j&1];N.append(str(q)+' '+str(len(nbs))+' '+' '.join(map(str,nbs)))
 rv=subprocess.run(['/tmp/ico_gfool2','12','25000000'],capture_output=True,text=True,check=True,input=str(len(N))+'\n'+'\n'.join(N));w=[P[int(i)]for i in rv.stdout.split()[3:]];assert all(rows[i][0]>>l&1 or rows[b][0]>>j&1 for(i,j),(b,l)in combinations(w,2));print('UNIFORMLY SUPPORTING MOVING REAL 4-FLAT NORMALS',k,r,'witness quartets',ct,'partial zero/positive distinct constraint rows',len(rows),'complete rows',sum(z|p==(1<<20)-1 for z,p in rows),'fooling lower',len(w),w,flush=True);return rows
if __name__=='__main__':make(*map(int,sys.argv[1:3]))
