"""Generate SAT necessities for a nonnegative factorization. No floating point.
DRAT certificate is verified separately. DIMACS attribution: see README.md.
"""
from pathlib import Path
from itertools import combinations
from argparse import ArgumentParser
import hashlib,json,sys,time
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ico_mining'))
from construct_ico import O,sign,sub,mul
here=Path(__file__).resolve().parent
source=here.parent/'ico_mining'/'ico_exact.json'

def load(fold):
 a=json.loads(source.read_text())['S'];B,C=(393967375,72931325) if fold else ((1<<32)-1,(1<<30)-1)
 return [[tuple(v) for j,v in enumerate(r) if C>>j&1] for i,r in enumerate(a) if B>>i&1]

def best_fooling(S,cap=1):
 P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O]
 E=[sum(1<<b for b,(k,l) in enumerate(P) if S[i][l]==O or S[k][j]==O) for i,j in P]
 best=[]; t=time.monotonic(); visited=0
 def clamp(nodes,acc):
  nonlocal best,visited
  visited+=1
  if visited%200==0 and time.monotonic()-t>cap:raise TimeoutError()
  if len(acc)>len(best):best=acc[:]
  bound=0;order=[];cs=[];rem=nodes
  while rem:
   c=rem;bound+=1
   while c:
    # greedy coloring to prune, high-degree first (sorted incidence order here suffices)
    z=c&-c;v=z.bit_length()-1;c^=z;rem^=z;c&=~E[v]; order.append(v);cs.append(bound)
  for x in range(len(order)-1,-1,-1):
   if len(acc)+cs[x]<=len(best):break
   v=order[x];clamp(nodes&E[v],acc+[v]);nodes^=1<<v
 try:clamp((1<<len(P))-1,[])
 except TimeoutError:pass
 A=[P[x] for x in best];assert all(S[i][l]==O or S[h][j]==O for (i,j),(h,l) in combinations(A,2));return A

def encode(S,k,out,anchor=None,private=True,close=True,extras=False,half=False):
 n,m=len(S),len(S[0]);P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O]
 D={(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v==O};N={};F=[]
 def V(*q):
  if not q in N:N[q]=len(N)+1
  return N[q]
 def add(*args):F.append(args)
 def dv(tag,i,j,l):return V(tag,i,j,l)
 lab=range(k)
 for i in range(n):
  for l in lab:V('a',i,l)
 for j in range(m):
  for l in lab:V('b',j,l)
 for p in P:
  i,j=p;z=[dv('z',i,j,l) for l in lab]
  for l in lab:
   a=V('a',i,l);b=V('b',j,l);v=z[l];add(-a,-b,v);add(-v,a);add(-v,b)
  add(*z)
  if private:
   for l in lab:
    t=dv('t',i,j,l);add(-t,z[l]); add(t,-z[l],*(z[h] for h in lab if h!=l));
    for h in lab:
     if h!=l:add(-t,-z[h])
  else:
   t=V('multi',i,j) # if single, enforce not multi; pairwise conflict constraints below
   for l in lab: add(-t,-z[l],*(z[h] for h in lab if h!=l))
 for i,j in D:
  for l in lab:add(-V('a',i,l),-V('b',j,l))
 for l in lab:
  if extras and private: add(*(dv('t',i,j,l) for i,j in P))
  if close:
   for i in range(n):add(V('a',i,l),*(V('b',j,l) for j in range(m) if (i,j) in D))
   for j in range(m):add(V('b',j,l),*(V('a',i,l) for i in range(n) if (i,j) in D))
 dif=0
 for (i,j),(h,g) in combinations(P,2):
  if i==h or j==g or (i,g) in D or (h,j) in D: continue # cannot ever share label
  if sign(sub(mul(S[i][j],S[h][g]),mul(S[i][g],S[h][j])))<=0:continue
  dif+=1
  for l in lab:
   if private:add(-dv('t',i,j,l),-dv('t',h,g,l))
   else:add(V('multi',i,j),V('multi',h,g),-dv('z',i,j,l),-dv('z',h,g,l))
 A=anchor or []
 for l,(i,j) in enumerate(A):add(V('a',i,l));add(V('b',j,l))
 if extras and A: # orbit-sorting for each anchor: further labels on that cell must have larger index
  for l,(i,j) in enumerate(A):
   for h in range(l):add(-dv('z',i,j,h))
 def order(a,b): # lex nondesc on row membership. disallow two identical max rectangles for minimal covers only when extras
  prev=None
  for i in range(n):
   ca,cb=V('a',i,a),V('a',i,b); pref=[] if prev is None else [-prev];add(*pref,-ca,cb)
   if i<n-1:
    w=V('lex',a,b,i); add(*pref,-ca,-cb,w);add(*pref,ca,cb,w);prev=w
 if close:
  for l in range(len(A),k-1):order(l,l+1)
 if half:
  assert (n,m,k)==(32,30,11)
  from reflection_search import Gtab,action
  b,c=393967375,72931325; imgs=sorted({(action(r,b),action(u,c)) for r,u in Gtab});assert len(imgs)==30
  for it,(b,c) in enumerate(imgs):
   for l in lab:
    hh=V('half',it,l);add(-hh,*(V('a',i,l) for i in range(n) if b>>i&1));add(-hh,*(V('b',j,l) for j in range(m) if c>>j&1))
   for l,h in combinations(lab,2):add(V('half',it,l),V('half',it,h))
 print('vars clauses shape k nontrivial-pairs anchors',len(N),len(F),(n,m),k,dif,A,flush=True)
 h=hashlib.sha256()
 with open(out,'wb') as fp:
  s=f'p cnf {len(N)} {len(F)}\n'.encode();fp.write(s);h.update(s)
  for a in F:
   s=(' '.join(map(str,a))+' 0\n').encode();fp.write(s);h.update(s)
 print('sha256',h.hexdigest(),flush=True)
 Path(str(out)+'.json').write_text(json.dumps({'anchor':A,'sha256':h.hexdigest(),'diff':dif,'size':[n,m,k],'num_vars':len(N),'num_clauses':len(F)})+'\n')
 return N
if __name__=='__main__':
 a=ArgumentParser();a.add_argument('--orig',action='store_true');a.add_argument('--width',type=int,default=9);a.add_argument('--fool',type=float,default=2);a.add_argument('--anchor');a.add_argument('--multi',action='store_true');a.add_argument('--no-close',action='store_true');a.add_argument('--extra',action='store_true');a.add_argument('--half',action='store_true');a.add_argument('out');t=a.parse_args();S=load(not t.orig);an=json.loads(t.anchor) if t.anchor else best_fooling(S,t.fool) if t.fool>0 else [];encode(S,t.width,t.out,an,not t.multi,not t.no_close,t.extra,t.half)
