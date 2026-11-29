"""Enumerate the graphic rank-six cuts from the exhaustive 3,309,747 central host orbit table."""
from pathlib import Path
from collections import Counter
from struct import unpack
import gzip,sys
P,Q,J,C=0x00f,0x03f,0x030,0x82c
cts=Counter();rows=[]
with gzip.open(sys.argv[1],'rb')as fp:
 N,=unpack('<i',fp.read(4))
 for i in range(N):
  mu,k=unpack('<ii',fp.read(8));L=unpack('<'+'H'*k,fp.read(2*k));V={0,P,Q,J}
  for r in L:
   if r not in V:V|={s^r for s in V}
  es=[s for s in V if s.bit_count()==2];E={0}
  if not any(e&P==e for e in es):continue
  for e in es:
   if e not in E:E|={x^e for x in E}
  if len(E)!=64:continue
  assert P in E and Q in E
  seen=0;bs=[]
  for j in range(12):
   if seen>>j&1:continue
   b=sum(1<<k for k in range(12)if k==j or (1<<k|1<<j)in E);bs.append(b);seen|=b
  assert len(bs)==6 and seen==4095
  def im(r):return sum(1<<j for j,b in enumerate(bs)if (r&b).bit_count()%2)
  B={im(x)for x in V-E};assert len(B)==1;z=B.pop();h=z.bit_count();assert h in (4,6)
  c=C in E;cts[h,c]+=mu
  if h==6:
   assert len(V)==128 and all(r in E for r in L if r.bit_count()==4)
   if c:rows.append(f'{i} {mu} '+' '.join(f'{b:x}'for b in bs))
 assert not fp.read(1)
assert cts=={(4,False):105900,(4,True):5190,(6,False):7060,(6,True):346}
print('graphic rank-six census',dict(cts),file=sys.stderr)
print('\n'.join(rows))
