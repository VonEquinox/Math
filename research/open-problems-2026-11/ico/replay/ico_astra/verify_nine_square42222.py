"""Independent exact 4+2+2+2+2 failure catalogue and valency/energy proof. Reconstruct exterior chord centers from actual golden points; compute source role orientations by geometric sphere polar signs, never reading the earlier pole table. Treat unmarked counterpart's role with FREE independent orientation choices. Alternate double-description, direct integer budget audit."""
import sys,os
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from verify_nine_square2211 import make,Krows
from verify_nine_triangle_roles import G,build,Odir,div,U,O,sub,mul,sign,add,rect,bit,E,json,Fraction,combinations,defaultdict,Counter,lcm
from sympy import Matrix
from functools import lru_cache
from itertools import product
import time
def inv(t,g):
 s,a,b,f=t;x=tuple(sorted(g[i]for i in s));c=tuple(sorted(tuple(sorted(g[i]for i in l))for l in a));d=tuple(sorted(tuple(sorted(g[i]for i in l))for l in b))
 if f<0:c,d=sorted((c,d))
 return x,c,d,-1 if f<0 else g[f]
def read():
 rr=[]
 for case in range(3):
  zz=json.loads((Odir/f'square42222_native{case}.json').read_text())
  rr+=[(case,i,(tuple(s),tuple(map(tuple,a)),tuple(map(tuple,b)),f))for i,(s,a,b,f)in enumerate(zz)]
 assert [sum(c==i for c,_,_ in rr)for i in range(3)]==[168,320,1917];return rr
def stats():
 V,_=build();P=make();ix={p:i for i,p in enumerate(P)};A=[];ch=defaultdict(set);near=[]
 def dot(x,y):return __import__('functools').reduce(add,(mul(u,v)for u,v in zip(x,y)),O)
 for k,cl in enumerate(P):
  m={}
  for x,y in cl:m[x]=y;m[y]=x;ch[x,y].add(k)
  (a,b),(c,d)=cl[:2];x,y=V[a],V[c];e=tuple(sub(u,v)for u,v in zip(V[b],x));t=tuple(sub(u,v)for u,v in zip(V[d],y));diff=tuple(sub(u,v)for u,v in zip(y,x));ij=next(((i,j,det)for i,j in combinations(range(3),2)if(det:=sub(mul(e[i],t[j]),mul(e[j],t[i])))!=O),None)
  if not ij:v=[sign(dot(x,e))for x in V]
  else:
   i,j,det=ij;alpha=div(sub(mul(diff[i],t[j]),mul(diff[j],t[i])),det);C=tuple(add(u,mul(alpha,v))for u,v in zip(x,e));norm=dot(V[0],V[0]);v=[sign(sub(dot(x,C),norm))for x in V]
  R=bit(p for p in range(30)if v[p]>0);assert all(v[x]*v[y]<0 for x,y in cl);A.append(m);near.append(R)
 return P,A,ch,near
def helpers(P):
 R=Krows();CY={}
 for n in(3,4):
  for t in combinations(range(30),n):
   if t in CY:continue
   T=Matrix([R[i]for i in t]).T.nullspace();yes=bool(T)and all(any(w[i]for w in T)for i in range(n))
   for g in G:CY[tuple(sorted(g[i]for i in t))]=yes
 ix={p:i for i,p in enumerate(P)};image=[[ix[tuple(sorted(tuple(sorted((g[i],g[j])))for i,j in cs))]for cs in P]for g in G];return CY,image
def geometry():
 P,A,_,_=stats();cy,act=helpers(P);seen=set();out=[set()for _ in range(3)];cases=read()
 for ia,aa in enumerate(P):
  for ib,bb in enumerate(P):
   if (ia,ib)in seen:continue
   seen|={(g[ia],g[ib])for g in act}
   ma,mb=A[ia],A[ib];angles=set();squares=set()
   for i in ma.keys()&mb.keys():
    j,k=ma[i],mb[i]
    if j==k:continue
    angles.add(tuple(sorted((i,j,k))))
    if j in mb and k in ma and mb[j]==ma[k] and len({i,j,k,mb[j]})==4:squares.add(tuple(sorted((i,j,k,mb[j]))))
   if not angles:continue
   ap=[(x,y,bit((*x,*y)))for x,y in combinations(aa,2)if cy[tuple(sorted((*x,*y)))]];bp=[(x,y,bit((*x,*y)))for x,y in combinations(bb,2)if cy[tuple(sorted((*x,*y)))]]
   def add(c,t):out[c].add(min(inv(t,g)for g in G))
   for x,y,m in ap:
    for e,f,k in bp:
     if m&k:continue
     q=m|k
     for c,ss in((0,squares),(2,angles)):
      for s in ss:
       if not bit(s)&q:add(c,(s,(x,y),(e,f),-1))
    for e in bb:
     v=m|bit(e)
     if m&bit(e):continue
     for z in range(30):
      if v>>z&1 or not cy[tuple(sorted((*e,z)))]:continue
      for s in squares:
       if not bit(s)&(v|(1<<z)):add(1,(s,(x,y),(e,),z))
 Z=[set(t for c,_,t in cases if c==j)for j in range(3)];assert Z==out
 print('PASS independent all central sphere secants/ideal poles, square/partial-mark stress sets exactly',list(map(len,out)),flush=True)
def allowed(row,db):
 s,a,b,f=row;P,A,C,N=db;opts=[]
 for p,extra in((a,()),(b,()if f<0 else(f,))):
  win=set.intersection(*(C[e]for e in p));seq=[];own=bit((*s,*[j for e in p for j in e],*extra))
  for k in win:
   op=A[k];ps=[(j,op[j])for j in s if j in op and j<op[j]and op[j]in s]
   if len(ps)!=len(s)-2:continue
   fixed=bit(j for e in (*p,*ps)for j in e);po=N[k]&fixed;free=own&~fixed;sub=free
   while True:
    r=po|sub;seq.append((frozenset(ps),tuple(sorted((r,own&~r)))))
    if not sub:break
    sub=(sub-1)&free
  opts.append(seq)
 return sorted({(u,v)for xs,u in opts[0]for ys,v in opts[1]if xs.isdisjoint(ys)})
@lru_cache(maxsize=350)
def ddf(m):return rect.__wrapped__(tuple(i for i in range(30)if m>>i&1))
def budgets(k,n):
 rr=read();db=stats();tot=Counter()
 for q,(case,ix,t)in enumerate(rr):
  if q%n!=k:continue
  s,a,b,f=t;S=bit(s);aa=bit((*s,*[j for p in a for j in p]));bb=bit((*s,*[j for p in b for j in p],*(()if f<0 else(f,))));D=aa|bb;layout=allowed(t,db);assert layout
  for j,(first,second) in enumerate(layout):
   fp=Odir/'square42222_quota'/f'{case}_{ix}_{j}.json'
   while not fp.exists()or not (txt:=fp.read_text()).endswith('\n'):time.sleep(.3)
   z=json.loads(txt);# IDs from the independently sorted layout list must match the explicit certificate layout as well.
   assert t==(tuple(z['row'][0]),tuple(map(tuple,z['row'][1])),tuple(map(tuple,z['row'][2])),z['row'][3])and (first,second)==tuple(map(tuple,z['t']));w=[(*E[i],Fraction(p))for i,p in z['w']];assert all(v>0 for a,b,v in w);den=lcm(*(v.denominator for _,_,v in w));w=[(x,y,int(w0*den))for x,y,w0 in w];caps=[]
   for red,must,forb in [(D^aa,u,D^u)for u in first]+[(D^bb,u,D^u)for u in second]+[(D^S,S,D^S),(D,0,S)]:
    admiss=[(r,c&~forb)for r,c in ddf(red)if c&~forb and not(must&~c)]
    if not admiss:assert z['st']=='none';break
    if z['st']=='strict':caps.append(max(sum(v for x,y,v in w if r>>x&c>>y&1)for r,c in admiss))
   else:assert z['st']=='strict' and len(caps)==6 and sum(v for x,y,v in w)>sum(caps[:5])+6*caps[-1]
   tot[z['st']]+=1
 print('PASS exact second ray method and first-principles circle conjugacy/orientations for genuine labels and independently free missing mates, all tested',tot,flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:geometry()
 else:budgets(*map(int,sys.argv[1:]))
