"""Second genuinely geometric final obstruction: for a row or column pair genuinely intersecting >1 native context, every chosen chord must yield the same exterior/ideal projective pole and near/far ordering. Rebuild all 2+-poles directly from raw chord intersections and prove orientation conflicts without the exact numeric source lengths."""
from verify_original_fifteen_reverse import h,build,dot,sub,add,div,mul,O,sign,diff,cross,Path,combinations,defaultdict,Counter
from functools import lru_cache
import json
def maps():
 X,_=build();s=dot(X[0],X[0]);ch=list(combinations(range(30),2));poles=defaultdict(set)
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,p=map(int,l.split())
  if p<0:poles[p].update([i,j])
 D=[];eidx=defaultdict(set)
 for pp,ss in poles.items():
  E=[ch[i]for i in sorted(ss)];(a,b),(c,d)=E[:2];u=diff(X[b],X[a]);v=diff(X[d],X[c]);n=cross(u,v)
  if n==(O,O,O):sg=[sign(dot(t,u))for t in X]
  else:
   w=diff(X[c],X[a]);ix=next(i for i,t in enumerate(n)if t!=O);z=div(cross(w,v)[ix],n[ix]);pole=[add(x,mul(z,y))for x,y in zip(X[a],u)];sg=[sign(sub(dot(t,pole),s))for t in X]
  A={i if sg[i]>0 else j:j if sg[i]>0 else i for i,j in E};assert len(A)==len(E)and all(sg[i]>0 and sg[j]<0 for i,j in A.items())
  for f in [A,{v:k for k,v in A.items()}]:
   i=len(D);D.append(f)
   for x,y in f.items():eidx[x,y].add(i)
 return D,eidx
def go():
 D,ix=maps();X=json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices'];tab={tuple((int(a)+118*int(b))%251 for a,b in p)+(1,):i for i,p in enumerate(X)};G=[list(map(int,l.split()))for l in(h/'original16_native_adj.dat').read_text().splitlines()]
 count=0;ok0=0;C=Counter();badids=Counter()
 for l in(h/'original16_modular_all.dat').open():
  id,no,rr,cc,*a=map(int,l.split());x=a[8:8+4*rr];b=a[8+4*rr:];R=[x[i:i+4]for i in range(0,len(x),4)];B=[b[i:i+4]for i in range(0,len(b),4)];nr,nc,*m=G[id][1:];assert(rr,cc)==(nr,nc);M=[[-1]*cc for _ in R]
  for i,r in enumerate(R):
   for j,v in enumerate(B):
    if m[j]>>i&1:
     y=tuple((x+t)%251 for x,t in zip(r,v));assert y[3];f=pow(y[3],-1,251);M[i][j]=tab[tuple(k*f%251 for k in y)]
  ok=True
  for s,A in enumerate([M,list(zip(*M))]):
   for a,b in combinations(A,2):
    e=[(x,y)for x,y in zip(a,b)if min(x,y)>=0]
    if len(e)>=2 and not set.intersection(*(ix[k]for k in e)):C[s,len(e)]+=1;ok=False;break
   if not ok:break
  if ok:ok0+=1;badids[id]+=1
  count+=1
 print('raw exterior/ideal true directed pencils with >=2 native chords',len(D)//2,'complete modular candidates',count,'rejected by pure projective oriented swap',count-ok0,'survive',dict(badids),'first conflict histogram',dict(C),flush=True)
 if not ok0:print('PASS independent final elimination by coherent genuine oriented exterior comparisons only.',flush=True)
if __name__=='__main__':go()
