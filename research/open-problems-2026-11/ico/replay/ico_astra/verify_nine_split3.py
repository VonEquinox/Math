"""Independent actual square+two-pole+three-single marks, shared shape-residual gauge and numeric role quotas. First choose two chords of each pole with identical four endpoints, rather than the previous ordered pole pair catalogue."""
import sys,time
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from verify_nine_square42222 import G,stats,Odir,bit,inv,json,Fraction,Counter,defaultdict,E,lcm,ddf
from verify_nine_square2211 import ranks
from gamma_fast_verify import A,B
from itertools import combinations,product
from functools import lru_cache
import subprocess
def rows():return [tuple(map(tuple,z))for z in json.loads((Odir/'square22split_native.json').read_text())]
def base(s,a,b,p):
 tr=lambda v:tuple(sorted(p[i]for i in v));return tr(s),*sorted((tr(a),tr(b)))
def geometry():
 P,_,_,_=stats();quad=defaultdict(set)
 for k,L in enumerate(P):
  for x,y in combinations(L,2):quad[tuple(sorted((*x,*y)))].add(k)
 W=set()
 for s,Q in quad.items():
  if len(Q)<2:continue
  for i,j in combinations(Q,2):
   A=[t for t in P[i]if not(set(t)&set(s))];B=[t for t in P[j]if not(set(t)&set(s))]
   for a,b in product(A,B):
    if not(set(a)&set(b)):W.add(base(s,a,b,range(30)))
 B=set();rem=W.copy()
 while rem:
  t=rem.pop();orb={base(*t,p)for p in G};assert orb<=W;rem-=orb;B.add(min(orb))
 assert len(B)==265;R=ranks();H=[]
 for q,a,b in sorted(B):
  Z=set();grp=[p for p in G if base(q,a,b,p)==(q,a,b)]
  for t in combinations([j for j in range(30)if j not in (*q,*a,*b)],3):
   if t in Z or not R[tuple(sorted((*a,*t)))]or not R[tuple(sorted((*b,*t)))]:continue
   orb={tuple(sorted(p[i]for i in t))for p in grp};Z|=orb;H.append((q,a,b,min(orb)))
 assert set(H)==set(rows());print('PASS direct native four-set/chord joining using exact positions, verified',len(W),len(B),len(H),'whole labelled target types',flush=True)
def masks(m):
 return tuple(i for i in range(30)if m>>i&1)
P0={}
Ginv=[tuple(g.index(i)for i in range(30))for g in G]
def move(m,p):return bit(p[i]for i in masks(m))
def canonical(m):
 if m not in P0:
  minimum=min(move(m,g)for g in G)
  for g,gi in zip(G,Ginv):P0[move(minimum,g)]=minimum,gi
 return P0[m]
def prep():
 tmp=Path('/tmp/ico_punc9');f=tmp/'gauger.cpp';ex=tmp/'gauger';s=(h/'gamma_extreme_rank.cpp').read_text().replace('for(auto&r:L)cout<<r.s<<" ";','for(auto&r:L){cout<<r.s<<" ";for(int j:r.x)cout<<j<<" ";}');f.write_text(s);subprocess.run(['g++','-O3','-std=c++17',f,'-o',ex],check=True)
@lru_cache(None)
def rays(d):
 cols=masks(d);mat=[v for i,v in enumerate(A)if i not in cols];rr=list(map(int,subprocess.run(['/tmp/ico_punc9/gauger'],input=' '.join(map(str,[len(mat),*[j for q in mat for j in q]])),text=True,capture_output=True,check=True).stdout.split()));n=rr[0];assert len(rr)==3+33*n;V=[]
 for p in range(n):
  m,*v=rr[3+33*p:36+33*p];assert m==bit(j for j,a in enumerate(v)if a>0)and min(v)>=0;zz=[sum(a*b for a,b in zip(row,v))for row in A];assert all(not zz[j]for j in range(30)if j not in cols);V.append((m,tuple(zz[j]for j in cols)))
 return V
@lru_cache(maxsize=140000)
def signs(d,own):
 out=[set()for _ in masks(d)];I=0
 for v in masks(own):I|=B[v]
 for m,z in rays(d):
  if m&I:continue
  for j,v in enumerate(z):
   if v:out[j].add(1 if v>0 else-1)
 return out
def joint(d,l,r):
 s,p=canonical(d);X=signs(s,move(l,p));Y=signs(s,move(r,p));return all(i&j for i,j in zip(X,Y))
def orient(s,a,b,D):
 P,M,C,pos=D;s0=bit(s)
 def one(q):
  out=[]
  for i in C[q]:
   ed=frozenset((u,M[i][u])for u in s if u in M[i] and u<M[i][u]and M[i][u]in s)
   if len(ed)==2:
    w=s0|bit(q);p=pos[i]&w;out.append((ed,tuple(sorted((p,w^p)))))
  return out
 return sorted({(u,v)for x,u in one(a)for y,v in one(b)if not x&y})
def run(k,n):
 db=stats();Z=rows();cnt=Counter()
 for i,(s,a,b,f)in enumerate(Z):
  if i%n!=k:continue
  S,A,B,F=map(bit,(s,a,b,f));Q=S|A|B|F;cases=orient(s,a,b,db);valid=[(u,v)for u,v in cases if joint(B|F,*u)and joint(A|F,*v)]
  fn=Odir/'square22split_marks'/f'{i}.json';assert valid==[tuple(map(tuple,x))for x in json.loads(fn.read_text())]
  if not valid:cnt['joint_empty']+=1;continue
  for ii,(u,v)in enumerate(valid):
   fp=Odir/'square22split_quota'/f'{i}_{ii}.json'
   while not fp.exists()or not(txt:=fp.read_text()).endswith('\n'):time.sleep(.3)
   z=json.loads(txt);assert z['row']==list(map(list,(s,a,b,f)))and z['t']==list(map(list,(u,v)))
   w=[(*E[j],Fraction(v))for j,v in z['w']];assert all(x>0 for a,b,x in w);den=lcm(*(x.denominator for a,b,x in w));w=[(a,b,int(q*den))for a,b,q in w];caps=[]
   for d,pos,neg in [(B|F,j,Q^j)for j in u]+[(A|F,j,Q^j)for j in v]+[(Q^S,S,A|B),(Q,0,S)]:
    choices=[(r,c&~neg)for r,c in ddf(d)if c&~neg and not(pos&~c)]
    if not choices:assert z['st']=='none';break
    if z['st']=='strict':caps.append(max(sum(v for a,b,v in w if r>>a&c>>b&1)for r,c in choices))
   else:assert z['st']=='strict'and sum(v for a,b,v in w)>sum(caps[:5])+6*caps[-1]
   cnt[z['st']]+=1
 print('PASS independent rank-DD primitive projects all five-row shape rays, shared-gauge feasibility, direct role sums from second-DD envelopes:',cnt,flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep();geometry()
 else:run(*map(int,sys.argv[1:]))
