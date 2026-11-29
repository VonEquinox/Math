"""Every folded Boolean subcube must still support f(dim,7) affine sheets. Joint capacity: columns whose restriction is empty count against the same finite budget (including graph cuts)."""
from functools import cache
from itertools import combinations
import numpy as np
E=list(combinations(range(8),2));f=[0,7,11,13,15,17,18]
def dummy():pass
@cache
def allfold():
 parts=[];block=[1]
 def gen(i):
  if i==8:
   b=len(block)
   if not 2<=b<=7:return
   # normalized masks with distinguished bit 7 absent
   off=next(a for a in block if a&128);sets=[0]
   for a in block:
    if a!=off:sets += [y|a for y in sets]
   h=sum(1<<s for s in sets if s);internal=sum(1<<k for k,(u,v)in enumerate(E)if any((a>>u&1)and(a>>v&1) for a in block));parts.append((h,internal,19-f[b-1],b));return
  for j in range(len(block)):
   block[j]|=1<<i;gen(i+1);block[j]^=1<<i
  block.append(1<<i);gen(i+1);block.pop()
 gen(1);assert len(parts)==4138;return parts
def constraints(g,bits,t,initial=None):
 ch=np.frombuffer(np.ascontiguousarray(bits).tobytes(),dtype='<u8').reshape(-1,2);n=len(ch);out={};removed=np.zeros(n,dtype=bool);folds=allfold()
 for h,inner,C,b in folds:
  if b==2:continue
  cap=C-(inner&g).bit_count();assert cap>=0
  if cap>=t:continue
  v=((ch[:,0]&np.uint64(h&((1<<64)-1))==0)&(ch[:,1]&np.uint64(h>>64)==0));s=int(v.sum())
  if not s:continue
  if cap==0:removed |= v;continue
  if initial is not None and int(initial@v)<=cap:continue
  key=np.packbits(v,bitorder='little').tobytes()
  if key in out:out[key]=min(out[key],cap)
  else:out[key]=cap
 return removed,[np.unpackbits(np.frombuffer(k,dtype=np.uint8),bitorder='little')[:n].astype(bool)for k in out],list(out.values())
