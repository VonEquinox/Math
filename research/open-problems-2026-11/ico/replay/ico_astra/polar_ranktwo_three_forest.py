"""A triple of full rank-two polar targets when total rank is two is supported on a common signed line. Each connected component of actually used opposite pairs is a tree. Pure independent joint heights across separate trees are a safe relaxation. Certified support geometry (not a universal lower unless exterior searches also close)."""
from polar_rankone_four_line_cones import *
from itertools import product
from functools import reduce
from collections import Counter
from operator import or_
def components(D,pr):
 H=[set()for t in pr];fixed=[]
 for j in D:
  a=[i for i,t in enumerate(pr)if (t>>j)&1]
  if len(a)==1:fixed+=a;continue
  l,r=a;H[l].add(r);H[r].add(l)
 used=set(fixed);cc=[]
 for i in range(len(pr)):
  if i in used:continue
  stack=[i];C=set();used.add(i)
  while stack:
   z=stack.pop();C.add(z)
   for g in H[z]-used:stack.append(g);used.add(g)
  js={j for j in D if any(pr[l]>>j&1 for l in C)};assert len(js)==len(C)-1;cc.append((tuple(sorted(js)),tuple(sorted(pr[l]for l in C))))
 assert len(used)==len(pr);return cc
def maxim(A):
 t=[]
 for a in sorted(set(A),key=lambda a:(a.bit_count(),a),reverse=True):
  if all(a&~b for b in t):t.append(a)
 return t
def runD(D,B):
 key='_'.join(map(str,D));P=prlist(D);E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in D];import os;only=int(os.environ.get('ICO_R2_SLOTS','0'));dm=('polar_ranktwo3_s'+str(only)+'_' if only else 'polar_ranktwo3_');pat=[];full=(1<<len(E))-1;N=Counter();cats={}
 @lru_cache(None)
 def square(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
 for ip,pr in enumerate(P):
  if only and len(pr)!=only:continue
  if not 4<=len(pr)<=5 or any(sum(t>>j&1 for t in pr)>2 for j in D):continue
  C=components(D,pr);out=[0];triples=[]
  for d,p in C:
   if(d,p)not in cats:
    r=calc(d,ip,p,B);assert r is not None;ys=maxim(reduce(or_,(square(a,b)for a,b in yy),0)for _,yy in r.get('face_tuples',[]));cats[d,p]=ys;print('component',d,p,'height rays',r['rays'],'possible',r['possible'],'faces/max',len(r.get('face_tuples',[])),len(ys),flush=True)
   ys=cats[d,p];out=maxim(a|b for a,b in product(out,ys));triples.append([d,p])
  N[len(pr)]+=1;pat.append([ip,len(pr),list(map(str,out))]);print('three rank2 marks',D,ip,'slots',len(pr),'trees',len(C),'max union',len(out),flush=True)
 from pathlib import Path
 w={s:maxim(int(a)for i,n,out in pat if s==n for a in out)for s in(4,5)};Path(dm+key+'.json').write_text(json.dumps({'D':D,'E':E,'individual':pat,'union':{s:list(map(str,z))for s,z in w.items()}},separators=(',',':'))+'\n');print('FINAL',D,'actual profiles',N,'maximal all-union traces',{s:len(z)for s,z in w.items()},flush=True)
def main(sh,m):
 _,_,M,U=pre([]);pp=ref(list(zip(*U)))[0];B=[U[i]for i in pp]
 for j,(D,sz)in enumerate(reps(3)):
  if j%m==sh:runD(D,B)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
