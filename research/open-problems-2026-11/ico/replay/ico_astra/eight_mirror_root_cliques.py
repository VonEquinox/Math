"""Classify all actual offsets of dense equal-quotient clusters on true H3 root lines. If w=9 is impossible on a half, no two disjoint source swaps can use that SAME unoriented physical root direction. Normalize the first edge only, and use genuine physical stabilizer to remove duplicates. NO group action on the unknown factorization."""
from eight_physical_mirror_pencils import h,build,sub,add,neg,dot,O,U,div,mul,sign
from construct_ico import cross,diff
from itertools import combinations,product
from collections import Counter
def go():
 V,F=build();l=(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:];H=[];D=[];G0=[]
 for t in l:
  a,b,*m=map(int,t.split());G0.append(m);i=next(i for i in range(30)if a>>i&1);v=diff(V[i],V[m[i]]);assert sign(dot(v,V[i]))==1
  H.extend([a,b]);D.extend([v,tuple(map(neg,v))])
 def act(p,s):return sum(1<<p[i]for i in range(30)if s>>i&1)
 G={tuple(range(30))};q=list(G)
 while q:
  p=q.pop()
  for g in G0:
   e=tuple(g[i]for i in p)
   if e not in G:G.add(e);q.append(e)
 perm=[tuple(H.index(act(p,v))for v in H)for p in G];stab=[p for p in perm if p[0]==0];assert len(perm)==120 and len(stab)==4 and {p[0] for p in perm}==set(range(30))
 def root(v):
  if all(x==O for x in v):return None
  R=[i for i,d in enumerate(D)if sign(dot(d,v))==1 and all(x==O for x in cross(d,v))];assert len(R)<=1;return R[0]if R else None
 def times(c,v):return tuple(mul(c,x)for x in v)
 cand=[];e=D[0]
 for i in range(2,30):
  for j in range(2,30):
   if j//2==i//2:continue
   x,y=D[i],D[j];a,b=cross(e,y),cross(x,y);t=next(k for k in range(3)if b[k]!=O);s=div(a[t],b[t]);v=times(s,x)
   if sign(s)>0 and root(diff(v,e))==j:cand.append((v,i,j))
 assert len({p for p,i,j in cand})==len(cand)
 T3={(0,x,y)for v,x,y in cand};T4=set()
 for a,i,j in cand:
  for b,k,g in cand:
   t=root(diff(b,a))
   if t is None:continue
   # lex (01,02,03,12,13,23)
   seq=(0,i,k,j,g,t)
   if len(set(r//2 for r in seq))!=6:continue
   T4.add(seq)
 one={2:{(0,)},3:T3,4:T4};print('exact physically anchored root-difference source cluster count',[(k,len(v))for k,v in one.items()],'triangle edge possibilities',len(cand),flush=True);gs=[(2,),(3,),(4,),(2,2),(3,2),(2,2,2)];fw=(h/'eight_mirror_root_cliques.dat').open('w')
 for gp in gs:
  choices=[one[k] if j==0 else {tuple(p[r]for r in t)for t in one[k]for p in perm}for j,k in enumerate(gp)]
  E=[(g,i,j)for g,kk in enumerate(gp)for i,j in combinations(range(kk),2)];all0=[];seen=set();raw=0
  for gg in product(*choices):
   roots=sum(gg,())
   if len(set(r//2 for r in roots))!=len(roots):continue
   raw+=1
   if roots in seen:continue
   orb={tuple(p[r]for r in roots)for p in stab};seen|=orb;assert min(orb) not in all0;all0.append(min(orb))
  assert len(seen)==raw;all0.sort();print(len(gp),*gp,len(all0),file=fw)
  for roots in all0:
   idx=[];acc=[0]*__import__('math').prod(k+1 for k in gp)
   for v in range(30):
    w=0;m=1;ww=[]
    for tag,k in enumerate(gp):
     r0=[q for q in range(k)if all((H[r] if q==b else H[r^1])>>v&1 for r,(g,a,b)in zip(roots,E)if g==tag and q in(a,b))]
     assert len(r0)<=1;st=r0[0]+1 if r0 else 0;ww.append(st);w+=m*st;m*=1+k
    acc[w]+=1;idx.append(w)
   ang=0
   for f,(i,j)in enumerate(combinations(range(len(gp)),2)):
    ang|=(all(dot(D[r],D[t])==O for r,(g,a,b)in zip(roots,E)if g==i for t,(g0,a0,b0)in zip(roots,E)if g0==j))<<f
   print(ang,*roots,*acc,*idx,file=fw)
  print('shape',gp,'literal oriented tuples (first physical axis fixed)',raw,'genuine stabilizer orbits',len(all0),flush=True)
 fw.close()
 with(h/'eight_mirror_native_signed_data.dat').open('w')as o:
  for i in range(30):print(H[i],sum(1<<f for f,(n,hh,s)in enumerate(F.values())if sign(dot(n,D[i]))>0),file=o)
  for verts in F:print(sum(1<<v for v in verts),file=o)
if __name__=='__main__':go()
