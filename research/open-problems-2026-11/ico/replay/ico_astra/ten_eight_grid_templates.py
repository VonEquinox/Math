"""Enumerate entire 10-axis/eight-positive-triple sources when the doubled axis A has exactly three ordinary positive lines. Choose a maximum-degree E among A's three singleton directions. A,E become vertical/horizontal infinity. Proper eight points occupy three double and two single x-columns; all equal y's are exactly positive horizontal pairs. We quotient only by explicit projective choice of coordinates and sorting them. All nonpencil collinear triples must alternate signs and be monotone in x/y. The resulting partial bracket charts are necessary (not assumed realizable)."""
from ten_eight_os_atlas import *
from itertools import permutations
def perms(nn,cons):
 ans=[]
 def go(seq,used):
  if len(seq)==nn:ans.append(tuple(seq));return
  for x in range(nn):
   if not used>>x&1 and all(used>>a&1 for a,b in cons if b==x):go(seq+[x],used|1<<x)
 go([],0);return ans
def generate(de):
 src=P/f'deg3_e{de}_raw.dat';prv=P/f'deg3_e{de}_prov.gz';ct=Counter();seen={};Tset=list(combinations(range(8),3))
 for doubled in combinations(range(5),3):
  X=[i for i in range(5)for _ in range(1+(i in doubled))];sing=[i for i in range(8)if X[i]not in doubled];Ap=[(i,i+1)for i in range(7)if X[i]==X[i+1]];assert len(sing)==2 and len(Ap)==3
  for s1,s2 in product((-1,1),repeat=2):
   s=[1]*8
   for a,b in Ap:s[b]=-1
   s[sing[0]],s[sing[1]]=s1,s2
   es=[(a,b)for a,b in combinations(range(8),2)if X[a]<X[b]and s[a]==1 and s[b]==-1];sg=[1,1,*s]
   for H in combinations(es,de):
    if len({u for q in H for u in q})!=2*de:continue
    mp=list(range(8))
    for a,b in H:mp[b]=a
    T0=sorted(set(mp));nn=len(T0);V=[T0.index(x)for x in mp];cons=[(V[a],V[b])for a,b in Ap]
    for o in perms(nn,cons):
     Y=[o.index(v)for v in V];pts=[(0,1,0),(1,0,0)]+[(x,y,1)for x,y in zip(X,Y)];G=[]
     for(a,b,c)in Tset:
      if X[a]<X[b]<X[c]and s[a]==s[c]!=s[b]and(Y[a]<Y[b]<Y[c]or Y[a]>Y[b]>Y[c]):G.append((a,b,c))
     zs={(0,a+2,b+2)for a,b in Ap}|{(1,a+2,b+2)for a,b in H};base=[]
     for p in C3:
      a,b,c=p;v=[i-2 for i in p]
      if p in zs:base.append(0);continue
      if a>=2 and len({X[i]for i in v})==3 and(Y[v[0]]<Y[v[1]]<Y[v[2]] or Y[v[0]]>Y[v[1]]>Y[v[2]]):base.append(9);continue
      q=d3(*(pts[i]for i in p));assert q;base.append((q>0)-(q<0))
     for T in combinations(G,5-de):
      if any(len(set(p)&set(q))>1 for p,q in combinations(T,2)):continue
      # E chosen with largest positive-line degree of the three unpaired A-directions.
      if any(sum(t in p for p in H)+sum(t in p for p in T)>de for t in sing):continue
      r=base.copy()
      for w in T:r[ind[tuple(2+x for x in w)]]=0
      # A,E may not be signed positively at source native orientation without geometrical transform; we chose both as positive unit basis as allowed. Store SIGNED chirotope directly, with unknowns represented by +9.
      r=tuple(v if v==9 else v*sg[a]*sg[b]*sg[c]for(a,b,c),v in zip(C3,r));seen.setdefault(r,(X,Y,s,H,T));ct['placements']+=1
 with src.open('w')as f:
  for k,w in enumerate(seen):print(k,*w,file=f)
 with gzip.open(prv,'wt')as f:json.dump(list(seen.values()),f,separators=(',',':'))
 print('PASS complete signed grid positive candidate templates degree-three, E-degree',de,dict(ct),'distinct',len(seen),'range unknown',dict(sorted(Counter(w.count(9)for w in seen).items())),flush=True)
if __name__=='__main__':generate(int(sys.argv[1]))
