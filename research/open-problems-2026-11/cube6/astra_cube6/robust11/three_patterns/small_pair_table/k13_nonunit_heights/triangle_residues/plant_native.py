from pathlib import Path
from itertools import combinations
from collections import Counter
import json,sys
p=Path(__file__).resolve().parent;base=p.parents[4];T=list(combinations(range(7),3));E=list(combinations(range(7),2));fn=list(base.glob('cover-*.json'))+list((base/'small').glob('upper-*.json'))+list((p.parents[2]/'positive_real_spectrum').glob('*.json'));best=[]
for f in fn:
 j=json.loads(f.read_text());A=[]
 if 'planes'in j:
  if any(d!=1 for d,c in j['planes']):continue
  A=[tuple(c) for d,c in j['planes']]
 elif all(isinstance(x,str)and len(x)==7 and x.isdigit() for x in j):
  for s,v in j.items():A += [tuple(1-int(a)for a in s)]*v
 else:continue
 if not A or any(len(c)!=7 or sum(c)!=2 or max(c)>1 for c in A):continue
 s=[sum(c[i]==1 for c in A)for i in range(7)]
 if min(s)!=max(s):continue
 k=s[0];v=[sum(sum(c[i]for i in U)==1 for c in A)for U in T];y=[sum(sum(c[i]for i in e)==1 for c in A)for e in E]
 if min(v)<k or sum(a<k for a in y)>1:continue
 h=min(y);tt=[u-k for u in v];types=([5],[4,1],[3,2],[3,1,1],[2,2,1],[2,1,1,1],[1]*5);nt=[0]*7;at=Counter()
 for c in A:
  ty=types.index(sorted([1-a for a in c if a!=1],reverse=True));nt[ty]+=1
  if ty in(3,4):at[tuple(i for i,z in enumerate(c)if z<=0)]+=1
 W=[u+at[x]for u,x in zip(tt,T)];S=sum(W);r=sum(u%3 for u in W);best.append((S,r,nt[5],k,h,f.name,nt,W,A))
for S,r,y,k,h,f,nt,W,A in sorted(best,key=lambda q:q[:6])[:25]:print(k,h,'W',S,'min',r,'y',y,f,nt)
# Non-search planted test: pass the exact residue representative and original row atoms to independently check no branch ordering omits it.
for j,(S,r,y,k,h,f,nt,W,A)in enumerate(sorted(best,key=lambda q:q[:6])[:8]):
 name='plant'+str(j);(p/f'{name}.jobs').write_text(' '.join(map(str,[name,k,h]+nt))+'\n')
 (p/f'{name}.res').write_text(f'leaf {r} orbit 1 signal '+' '.join(f'{100*a+10*b+c}:{W[t]%3}'for t,(a,b,c)in enumerate(T)if W[t]%3)+f'\nSUMMARY 7 k {k%3} cap {S} shape:labelled from genuine stored system\n')
 (p/f'{name}.native').write_text('\n'.join(' '.join(map(str,c))for c in A)+'\n')
