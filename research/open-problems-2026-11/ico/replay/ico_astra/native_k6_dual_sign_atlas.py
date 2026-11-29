"""Recover oriented TRIPLE signs of actual section carrier normals from the signed underlying primal 3x3 minors. The crucial virtual probe n_i×n_j is a *real vector*, and applies whether or not it coincides with any of eleven source points. Unknown-minus-unknown remains undetermined (the sign cell may have multiple realizations); never assume genericity or an unproved sign. Exact sign GP propagation of the dual carrier chart is optional."""
from pathlib import Path
from itertools import combinations,permutations,product
from collections import Counter
from functools import lru_cache
import json,sys
p=Path(__file__).resolve().parent;T=p/'nine_true_top';q3=[tuple(z)for z in combinations(range(9),3)];s3=lambda t:(-1)**sum(a>b for a,b in combinations(t,2));ss=lambda x:(x>0)-(x<0)
def sign_num(raw,st):
 G=[(j//2,1-2*(j%2))for j,t in enumerate(st[4])for _ in range(ord(t)-97)];D=dict(zip(q3,raw))
 def f(a,b,c):
  A,B,C=G[a],G[b],G[c];k=(A[0],B[0],C[0]);return D.get(tuple(sorted(k)),0)*s3(k)*A[1]*B[1]*C[1]
 return f
@lru_cache(None)
def patterns(dom):
 opts=[(tuple(t0 for t0 in(-1,0,1)if d>>(1+t0)&1))for d in dom];can=[0]*6
 for a in product(*opts):
  x,y,z=a[0]*a[1],-a[2]*a[3],a[4]*a[5];b=(x,y,z)
  if not all(t==0 for t in b)and not(min(b)<0<max(b)):continue
  for j,t in enumerate(a):can[j]|=1<<(t+1)
 return tuple(can)
def flip(d):return ((d&1)<<2)|(d&2)|((d&4)>>2)
def gp(dom,n):
 k0=lambda x:(tuple(sorted(x)),s3(x));rules=[]
 for a in range(n):
  for b,c,d,e in combinations([k for k in range(n)if k!=a],4):rules.append([k0(t)for t in((a,b,c),(a,d,e),(a,b,d),(a,c,e),(a,b,e),(a,c,d))]);
 while True:
  changed=False
  for row in rules:
   g=tuple(dom[k]if s==1 else flip(dom[k])for k,s in row)
   if all(x in(1,2,4)for x in g):
    a,b,c,d,e,f=(t.bit_length()-2 for t in g);z=(a*b,-c*d,e*f)
    if any(z)and not(min(z)<0<max(z)):return False
    continue
   a=patterns(g)
   if not a[0]:return False
   for (k,s),t in zip(row,a):
    u=t if s==1 else flip(t)
    if dom[k]!=u:changed=True;dom[k]=u
  if not changed:return True

def bounds(det,C,side,V,rank,do_gp=True):
 h=sum(m.bit_count()==3 for m in C);assert all(m.bit_count()==3 for m in C[:h]);planes=[];marks=[];mOri=[];src=[];off={};extra=[]
 for j,m in enumerate(C[:h]):
  base=sum(1<<l for l in{V[k]for k in range(11)if m>>k&1});M=sum(1<<a for a,k in enumerate(V)if rank[base|1<<k]==2);sig=tuple(0 if M>>l&1 else 1 if side[j]>>l&1 else -1 for l in range(11));
  if M not in planes:
   planes.append(M);src.append(sig);aa=[]
   for a,b in combinations((i for i in range(11)if M>>i&1),2):
    if V[a]==V[b]:continue
    d=[det(a,b,k)for k in range(11)];sg={x*y for x,y in zip(d,sig)if x*y};assert len(sg)==1 and all(bool(x)==bool(y)for x,y in zip(d,sig));aa.append((a,b,sg.pop()))
   assert aa;extra.append(aa)
  z=planes.index(M);marks.append(z);q={a*b for a,b in zip(sig,src[z])if a*b};assert len(q)==1;mOri.append(q.pop())
 m=len(planes);td={u:7 for u in combinations(range(m),3)}
 for k in list(td):
  poss=set()
  for i,j,k0 in permutations(k):
   for a,b,o in extra[k0]:
    p=src[i][a]*src[j][b];q=src[i][b]*src[j][a];
    if p*q>0:continue
    poss.add(ss(p-q)*o*s3((i,j,k0)))
  if len(poss)>1:return None
  if poss:td[k]=1<<(1+poss.pop())
 n0=sum(v==7 for v in td.values());
 if do_gp and not gp(td,m):return None
 d0=lambda i,j,k:2 if len({i,j,k})<3 else (td[tuple(sorted((i,j,k)))]if s3((i,j,k))==1 else flip(td[tuple(sorted((i,j,k)))]) );
 sigs=set()
 for i,j in combinations(range(m),2):
  pos=neg=un=0
  for s,k in enumerate(marks):
   t=d0(i,j,k);t=t if mOri[s]==1 else flip(t)
   if t==4:pos|=1<<s
   elif t==1:neg|=1<<s
   elif t!=2:un|=1<<s
  if pos|neg:sigs.add((min(pos,neg),max(pos,neg),un))
 return m,n0,dict(Counter(td.values())),sorted(sigs),[(tuple(k),v)for k,v in td.items()],marks,mOri

def main():
 targets=set(json.load((T/'live37.json').open()));a=sys.argv[1:]or[]
 if a and a[0].isdigit():targets=set(map(int,a))
 I={int(s[0]):s for l in(p/'nine_allpure/byN/n37.dat').open()if(s:=l.split())and int(s[0])in targets};rawid={int(s[1])for s in I.values()};ds={j:list(map(int,l.split()[2:]))for j,l in enumerate((p/'nine_one_opp/rankcharts.dat').open())if j in rawid};out={};stats=Counter();allr=Counter()
 for i,m,n,ng,*v in json.load((T/'run37.json').open()):
  if i not in I or i in out:continue
  q=v[0].split();C=list(map(int,q[2:2+n]));G=list(map(int,v[-2].split()));side=list(map(int,v[-1].split()));f=sign_num(ds[int(I[i][1])],I[i]);o=bounds(f,C,side,G[:11],G[11:]);out[i]=None if o is None else o[3];
  if o is None:stats['impossible signed dual']+=1;continue
  m,n0,qs,sigs,*rest=o;st=sum(v for k,v in qs.items()if k not in(1,2,4));stats['all carrier-normal triple signs fixed'if not st else 'ambiguous']+=1;allr[m,n0,st]+=1
 print('PASS reconstructed dual signed virtual probes (uncertain signs never treated as nonzero), original N37 physical sources',len(out),dict(stats),'unknown counts before/after exact sign GP',dict(sorted(allr.items())),flush=True);dest='target'if a else'live';(T/f'dualSigns37_{dest}.json').write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main()
