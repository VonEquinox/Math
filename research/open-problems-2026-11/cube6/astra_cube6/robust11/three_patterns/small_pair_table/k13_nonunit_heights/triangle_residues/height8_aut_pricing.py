from itertools import combinations,permutations
from collections import Counter,defaultdict
from math import gcd,lcm
from functools import reduce
I=tuple(range(7));A=(0,1);B=(2,3,4,5,6);GG=[i+j for i in permutations(A)for j in permutations(B)];ind={g:i for i,g in enumerate(GG)};mult=[[ind[tuple(g[h[t]]for t in I)]for h in GG]for g in GG];S=[(j,)for j in I]+list(combinations(I,2))+list(combinations(I,3));si={t:i for i,t in enumerate(S)};ss={1:range(7),2:range(7,28),3:range(28,63)};per=[[si[tuple(sorted(g[j] for j in t))]for t in S]for g in GG];q=si[A];params=[(3,13),(2,15),(1,17),(0,19)]
def bound(H,keep=False):
 idx=set(H);by={j:[]for j in range(1,4)};qr=None
 for j in (1,2,3):
  unk=set(ss[j])
  while unk:
   rid=min(unk);orb={per[i][rid]for i in H};unk-=orb;stab=[g for g in H if per[g][rid]==rid];t=set(S[rid]);u=set(I)-t
   vals=[]
   for U in(t,u):
    z=U.copy();ws=[]
    while z:
     el=min(z);o={GG[i][el]for i in stab};ws.append(len(o));z-=o
    vals.append(reduce(gcd,ws))
   m=lcm(*vals)
   if j==1:
    if 13%m:return []
   elif rid==q:
    if 8%m:return []
   else:by[j].append((len(orb),m,rid))
 def dp(j,t):
  v=1
  for sz,m,k in by[j]:
   e=(-13)%m;n=sz*e
   if n>t:return False
   v<<=n;step=m*sz
   for w in range(step,t+1,step):v|=v<<step
   v&=(1<<(t+1))-1
  return (v>>t)&1
 return [(u,v)for u,v in params if dp(2,u)and dp(3,v)]
def closure(G,gens,h,admit):
 q=list(G);z=set(G);gn=gens+(h,);i=0
 while i<len(q):
  g=q[i];i+=1
  for u in gn:
   v=mult[g][u]
   if v not in admit:return None
   if v not in z:z.add(v);q.append(v)
 return frozenset(z)
allg=set(range(240));one=frozenset((0,));allowed={i for i in range(240)if bound(closure(one,(),i,allg))};allh={one:()};seen={one};front=[one];maps={one:params}
for H in front:
 gen=allh[H]
 for g in sorted(allowed-set(H)):
  S0=closure(H,gen,g,allowed)
  if S0 is None or S0 in seen:continue
  seen.add(S0);poss=bound(S0)
  if not poss:continue
  allh[S0]=gen+(g,);maps[S0]=poss;front.append(S0)
print('native S2xS5 conditional symmetry necessary filter: actual H<=S2xS5; labeled admissible elements',len(allowed),'subgroups',len(allh),'order distribution',sorted(Counter(map(len,allh)).items()),flush=True)
for u,v in params:
 V=[h for h,s in maps.items()if (u,v)in s];K=max(map(len,V));vs=[h for h in V if len(h)==K];print('P,T',u,v,'group candidate upper',K,'number labelled attaining this necessary bound',len(vs),'generators one example',[GG[g]for g in allh[vs[0]]],flush=True)

