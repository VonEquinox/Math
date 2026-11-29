"""Rank2, at most two genuine L slots, exactly three actually marked opposite pairs, five failed pentavalent targets. Three separate mixed directions (SSS) or two mixed directions with pairs 2+1 sharing a positive raw source (DS). Enforce the true common sheet a in a+b=v1,a+c=v2 for DS, relaxing the independent positive scales of the two virtuals to their full exact shape cones. Triangle and tetrahedron unmarked labels are never assumed symmetric or forced on a zero cell."""
from polar_r2_3line_tree_physical import *
from polar_ranktwo4L_square_split import base
from polar_dd_audit import dd as raw_menu
from polar_r2_twoline_three_pairs import groups
from itertools import product
from functools import reduce,lru_cache
from operator import or_
import os

def masks(v):return sum(1<<i for i,x in enumerate(v)if x!=O)
@lru_cache(None)
def shared(V,W,D):
 V=tuple(sorted(set(nr(x)for x in V)));W=tuple(sorted(set(nr(x)for x in W)));U=(V,W);ra=reduce(or_,map(masks,V))&reduce(or_,map(masks,W));js=list(bits(ra));keep={k for j in Bc if j not in D for k in Bc[j]};B=ker([[row[i]for i in js]for k,row in enumerate(Bal)if k in keep]);b=len(B);d=b+len(V)+len(W);T=[[O]*d for i in range(30)]
 for j,row in zip(js,zip(*B)):T[j][:b]=row
 I=set();rows=[[],[],[]]
 for i,x in enumerate(T):
  a=tuple(x);p=tuple([neg(t)for t in x[:b]]+[z[i]for z in V]+[O]*len(W));q=tuple([neg(t)for t in x[:b]]+[O]*len(V)+[z[i]for z in W]);I.update(r for r in(a,p,q)if any(s!=O for s in r));rows[0].append(a);rows[1].append(p);rows[2].append(q)
 for k in range(b,d):I.add(tuple(one if i==k else O for i in range(d)))
 X=JDD(I,d);M=[[]for _ in rows];bad=0
 for k,x in enumerate(X):
  vs=[[qdot(r,x)for r in a]for a in rows];assert all(sign(v)>=0 for z in vs for v in z)
  if any(qdot(Bal[l],vs[0])!=O for j in D for l in Bc[j]):bad|=1<<k
  for m,z in zip(M,vs):m.append(masks(z))
 if not bad:return []
 NN=len(X);plane=[sum(1<<l for l in range(30)if S[l][j]==O)for j in range(32)];pm=[[sum(1<<k for k,r in enumerate(ls)if not(r&z))for z in plane]for ls in M];ff=(1<<NN)-1;todo=[ff];seen={ff};out=set()
 for t in todo:
  if not(t&bad):continue
  E=[]
  for ar,lr in zip(M,pm):
   r=reduce(or_,(ar[i]for i in bits(t)),0);c=sum(1<<j for j,v in enumerate(lr)if not(t&~v));E.append((r,c))
  if all(r for r,c in E):out.add(tuple(E))
  for v in set(sum(pm,[])):
   y=t&v
   if y and y not in seen:seen.add(y);todo.append(y)
 print('exact SHARED nonbalanced raw three-sheet cone',D,'dimension',d,'rays',len(X),'true labelled compatibility faces',len(out),flush=True);return sorted(out)

def qvector(j):return tuple(s[j]for s in S)
@lru_cache(None)
def geometry(K,p):
 # p masks in compact 0..4 coordinates; relabel square into physical four positions 0,2,4,6.
 P,B=base();be={sum(1<<i for i,j in enumerate(K[:4])if m>>j&1):tuple(z)for m,z in zip(P,B)};assert set(be)=={3,5,10,12};U=[]
 for m in p:
  v=m&15
  if v:
   assert v in be;U.append((be[v],));continue
  assert m==16;oth=[j for j in p if j!=m and j&16];SA=qvector(K[-1]);
  if not oth:U.append((SA,));continue
  assert len(oth)==1;r=be[oth[0]&15];nz=[i for i in range(30)if SA[i]!=O];assert all(r[i]==O for i in range(30)if i not in nz);t=max((div(r[i],SA[i])for i in nz),key=keyq);v=tuple(sub(mul(t,s),x)for s,x in zip(SA,r));assert all(sign(z)>=0 for z in v);U.append((v,SA))
 return tuple(tuple(sorted(set(nr(z)for z in ls)))for ls in U)
@lru_cache(None)
def cap(U,i,j):
 R=[r for r in U if r[i]!=O and not(masks(r)&sum(1<<k for k in range(30)if S[k][j]==O))];
 if not R:return O
 return min((mul(S[k][j],max((div(r[i],r[k])for r in R),key=keyq))for k in range(30)if all(r[k]!=O for r in R)),key=keyq)
@lru_cache(None)
def outrect(K):return raw_menu(K,os.environ.get('ICO_EXCEPTIONAL_GAMMA','/tmp/ico_polar_dd'))[0]
def go(K,p,mode):
 U=geometry(K,p);E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];N=len(E);full=(1<<N)-1;ik=sum(1<<x for x in K);pr=[sum(1<<j for a,j in enumerate(K)if m>>a&1)for m in p];
 @lru_cache(None)
 def rec(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
 G=groups(mode);q=3 if mode=='SSS'else 4;real=0;opt=[]
 for l in (0,1):
  r=reduce(or_,map(masks,U[l]),0);c=reduce(or_,(raysupport(masks(z))for z in U[l]),0)&(~ik|pr[l]);m=miss(r,c)
  if m&real:return {'overlapping_real_minors':1},[]
  real|=m
 for group in G:
  M=[pr[l]for l in group];allv=reduce(or_,M,0);D=tuple(j for j in K if not(allv>>j&1))
  if len(group)==1:a=group[0];options=sheets(U[a],D);rmarks=(allv,allv)
  else:a,b=group;options=shared(U[a],U[b],D);rmarks=(allv,M[0],M[1]);assert mode=='DS'
  out=set()
  for row in options:
   dd=u=0;ok=True
   for (r,c),mark in zip(row,rmarks):
    if mark&~c:ok=False;break
    c&=~ik|mark;m=miss(r,c)
    if m&(real|dd):ok=False;break
    u|=rec(r,c);dd|=m
   if ok:out.add((u,dd))
  print('group',group,'allowable marked split families',len(out),flush=True)
  if not out:return {'required_twin_nonbalance_or_minor':1},[]
  opt.append(sorted(out))
 LB=[sub(S[i][j],add(cap(U[0],i,j),cap(U[1],i,j)))for i,j in E];possible=sum(1<<k for k,v in enumerate(LB)if sign(v)<=0);states={(possible,real)}
 for A in sorted(opt,key=len):
  states={(m|r,b|d)for m,b in states for r,d in A if not(b&d)};print('combined distinct marked cover and minor masks',len(states),flush=True)
  if not states:return {'required_groups_joint_minor':1},[]
 G0=outrect(K);print('outside',q,'physical Γ_K rectangles',len(G0),flush=True);by=[0]*N;missing=[0]*len(H);ar=(1<<len(G0))-1
 for a,(r,c)in enumerate(G0):
  k=1<<a;c&=~ik
  for ix in bits(rec(r,c)):by[ix]|=k
  for ix in bits(miss(r,c)):missing[ix]|=k
 @lru_cache(None)
 def allowed(d):return ar^reduce(or_,(missing[i]for i in bits(d)),0)
 @lru_cache(None)
 def rad(x,y):
  i,j=E[x];a,b=E[y];return sign(sub(mul((q,0),mul(S[i][b],S[a][j])),mul(LB[x],LB[y])))<0
 st=Counter();left=[];tick=0
 for m,d in states:
  need=full&~m;rs=allowed(d);pp=list(bits(need));bx={e:by[e]&rs for e in pp}
  if not rs or any(not b for b in bx.values()):st['physical_uncovered']+=1;continue
  pp.sort(key=lambda e:bx[e].bit_count())
  def clique(z,n):
   if n==1:return z[:1]or None
   for k,e in enumerate(z):
    if len(z)-k<n:return None
    v=clique([f for f in z[k+1:]if not(bx[e]&bx[f])or rad(min(e,f),max(e,f))],n-1)
    if v:return [e,*v]
   return None
  w=clique(pp,q+1)
  if w:st['joint_radon']+=1
  else:st['open']+=1;left.append([str(need),str(d)])
  tick+=1
  if tick%2000==0:print('checked states',tick,'/',len(states),dict(st),flush=True)
 return st,left
if __name__=='__main__':
 mode=sys.argv[1];ix=int(sys.argv[2]);A=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text());K,sz,n,z,base0=A[ix];out=[]
 for p,m in base0:
  print('BEGIN',K,p,'pair model',mode,flush=True);st,v=go(tuple(K),tuple(p),mode);print('RESULT',K,p,mode,dict(st),'OPEN',len(v),flush=True);out.append([K,p,m,dict(st),v]);(h/f'polar_exact_2L3_{mode}_{ix}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
