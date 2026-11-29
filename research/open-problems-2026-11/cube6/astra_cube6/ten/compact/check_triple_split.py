"""Independent planted controls for exact 7-vertex vertex-link recursion, triangle inverse, pair lift, quartic lift.
Also counts *all* feasible labelled triple designs by blind 35-way combinations for small triple total.
"""
import itertools,random,collections,subprocess,re,sys
from pathlib import Path
P0=Path(__file__).resolve().parent
U=[m for m in range(1,128)if m.bit_count()==3];E=[(i,j)for i in range(7)for j in range(i+1,7)];rng=random.Random(8293182)
def trial(N=500):
 rows=[];small=[];cnt=0
 for q in range(N):
  C=rng.randrange(5)if q<30 else rng.randrange(17);B=rng.randrange(15);S=rng.randrange(4);h=rng.randrange(20)
  cc=collections.Counter(rng.choices(U,k=C));bb=collections.Counter(rng.choices(E,k=B));ss=collections.Counter(rng.choices(range(7),k=S));qq=collections.Counter(rng.choices(U,k=h));tt=[sum(v for u,v in cc.items()if u>>i&1)for i in range(7)];co=[sum(v for u,v in cc.items()if u>>i&1 and u>>j&1)for i,j in E];dd=[ss[i]+tt[i]-sum(v for e,v in bb.items()if i in e)for i in range(7)];R=[sum(v for (i,j),v in bb.items()if u>>i&1 and u>>j&1)+6*qq[u]-sum(v for w,v in cc.items()if (u&w).bit_count()>=2)for u in U]
  lo=[(m:=max(0,tt[i]+tt[j]-C))+(w-m)%3 for (i,j),w in zip(E,co)];hi=[(m:=min(tt[i],tt[j]))-(m-w)%3 for (i,j),w in zip(E,co)];row=[q,S,B,h,*dd,*R,*tt,*lo,*hi];rows.append(row)
  if q<30:
   small.append(row)
   for ts in itertools.combinations_with_replacement(U,C):
    if any(tt[i]!=sum(bool(v>>i&1)for v in ts)for i in range(7)):continue
    ddco=[sum(v>>i&1 and v>>j&1 for v in ts)for i,j in E]
    if all(l<=w<=v and (w-l)%3==0 for w,l,v in zip(ddco,lo,hi)):cnt+=1
 def run(x,all):
  dat=str(len(x))+'\n'+'\n'.join(' '.join(map(str,r))for r in x)+'\n';return subprocess.run([P0/'triple_split','3',str(all)],input=dat,text=True,capture_output=True,check=True).stdout
 a=run(rows,0);assert len(re.findall('^PASSCO',a,re.M))==N;print(f'PASS all {N} planted labelled surplus hypergraphs, including arbitrary singleton/pair slack and engineered exact nonnegative fourth moments.');a=run(small,1);z=int(re.search(r'complete triple designs (\d+)',a).group(1));assert z==cnt;print('PASS direct blind combinations independently enumerate all mod-3 co-degree compatible labelled triple designs on first 30 cases:',z)
if __name__=='__main__':trial()
