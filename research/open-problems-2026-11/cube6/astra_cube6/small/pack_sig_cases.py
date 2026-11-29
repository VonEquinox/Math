from pathlib import Path
from collections import defaultdict
import sys
# Input: proven profile source, output stem, slice ("a:b" in large-first or else),
# extra row files before --, then solver logs whose completed cases may be skipped.
src,out,cuts=sys.argv[1:4];args=sys.argv[4:];i=args.index('--');rowfiles,logs=args[:i],args[i+1:]
st={}
for f in logs:
 for ln in open(f):
  if ' opt ' not in ln:continue
  a=ln.split();key=(int(a[0]),int(a[2]));st[key]=st.get(key,False) or a[a.index('closed')+1]=='1'
rs={}
for f in rowfiles:
 with open(f) as fo:
  while s:=fo.readline():
   g,o,n=map(int,s.split());key=(g,o)
   if n<0:rs[key]=None;continue
   read=[]
   for _ in range(n):
    w,count,*j=map(int,next(fo).split());assert len(j)==count
    if not st.get(key):read.append((w,tuple(j)))
   if not st.get(key) and rs.get(key,1) is not None:
    v=rs.setdefault(key,{})
    for w,j in read:v[j]=v.get(j,w)&w
R=[]
for ln in open(src):
 v=list(map(int,ln.split()));key=tuple(v[:2])
 if st.get(key):continue
 n=v[2];size=sum(v[i] for i in range(5,3*n+3,3));R.append((size,key,ln))
R.sort(reverse=True);a,b=cuts.split(':');R=R[slice(int(a) if a else None,int(b) if b else None)]
with open(out+'.in','w') as fo,open(out+'.rows','w') as fr:
 for sz,key,ln in R:
  fo.write(ln);z=rs.get(key,{})
  if z is None or any(not w for w in z.values()):fr.write(f'{key[0]} {key[1]} -1\n');continue
  fr.write(f'{key[0]} {key[1]} {len(z)}\n')
  for j,w in z.items():fr.write(' '.join(map(str,(w,len(j),*j)))+'\n')
print(len(R),'cases',sum(len(rs.get(k,{}) or {}) for _,k,_ in R),'rows')
