"""Resolve modular zero vectors soundly over Q(phi). Prefer two known labels; branch only when a marked neighbor needed for a new exact source is genuinely unnamed, then range over EVERY still-unused physical native. Remaining columns (incl optional/unmarked) are geometrically checked. Bounded DFS; abort rather than silently truncate."""
from pathlib import Path
from itertools import permutations
from collections import Counter
from original16_exact_finish import P,st,ray,minus,plus,val,scale,sign
h=Path(__file__).resolve().parent;d=h/'original19_many_native'
def run(src,out):
 S=[list(map(int,line.split()))for line in(d/'prog4.dat').read_text().splitlines()];nodes=0;hist=Counter();yes=0;num=0
 with Path(src).open()as f,Path(out).open('w')as g:
  for line in f:
   num+=1;G,r,c,*v=map(int,line.split());m=[v[i*c:(i+1)*c]for i in range(r)];p,q,n,*l=S[G][1:];pr=list(zip(l[::2],l[1::2]));assert len(pr)==n and -2 in v;fixed=set(j for j in v if j>=0);assert len(fixed)==sum(j>=0 for j in v);A,B=st(m[0][:4],m[1][:4]);X=[A,B]
   def rec(k,used):
    nonlocal nodes,yes
    nodes+=1;assert nodes<=1000000
    if k==len(pr):
     assert not any(-2 in t for t in m);g.write(' '.join(map(str,[G,r,c,*[a for y in m for a in y]]))+'\n');yes+=1;return
    s,mask=pr[k];t=1-s;u=len(X[s]);w0=X[t];K=[i for i in range(len(w0))if mask>>i&1];A0=lambda j:(j,u)if s else(u,j);lab=lambda j:m[A0(j)[0]][A0(j)[1]]
    K=sorted(K,key=lambda j:lab(j)<0);i,j=K[:2];a,b=lab(i),lab(j);free=set(range(30))-used;hist[int(a==-2)+int(b==-2)]+=1
    for x in ([a] if a>=0 else free):
     for y in ([b]if b>=0 else free):
      if x==y:continue
      z,err=ray(minus(w0[i],w0[j]),x,y)
      if err:continue
      w=minus(z,w0[i]);nextU=set(used);edit=[];ok=True
      for idx,o in enumerate(w0):
       z=plus(w,o);ii,jj=A0(idx)
       if idx not in K:
        if not val(z):ok=False;break
       else:
        if sign(z[3])<=0:ok=False;break
        old=m[ii][jj]
        if old>=0:
         if z!=scale(z[3],P[old]):ok=False;break
        else:
         assert old==-2;hits=[g for g in free-nextU if z==scale(z[3],P[g])] # free minus already-taken labels
         if not hits:ok=False;break
         assert len(hits)==1;m[ii][jj]=hits[0];edit.append((ii,jj));nextU.add(hits[0])
      if ok:X[s].append(w);rec(k+1,nextU);X[s].pop()
      for ii,jj in edit:m[ii][jj]=-2
   rec(0,fixed)
 print('PASS all second-prime modular zero-weight records',num,'all possible physical native labels explicitly propagated at necessary two-neighbor anchors, exact DFS visits',nodes,'anchor unknown counts',hist,'physical leaves',yes,flush=True);return num,yes
if __name__=='__main__':
 import sys;run(sys.argv[1],sys.argv[2])
