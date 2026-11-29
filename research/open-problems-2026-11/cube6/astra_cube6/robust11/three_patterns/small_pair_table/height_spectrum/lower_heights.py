"""Replace up to two rows of an original good template by arbitrary unit and/or one maximal real-true row. Require q to be hit *exactly* h and check all 63 raw points, so a high-coverage state cannot masquerade as a lower height."""
from pathlib import Path
import itertools,sys,random
from collections import Counter
p=Path(__file__).resolve().parent;k=13;q=3
R=[]
def fill(x):
 if len(x)==6:
  R.append((1,tuple(1-v for v in x+(5-sum(x),))));return
 for t in range(6-sum(x)):fill(x+(t,))
fill(())
A=[]
for d,c in R:
 A.append(sum(1<<s for s in range(1,64)if sum(c[j]for j in range(6)if s>>j&1)==d))
target={1,2,4,6};G=range(462)
def emit(deck):
 h=[sum(A[r]>>s&1 for r in deck)for s in range(64)];assert min(h[s]for s in range(1,64)if s!=q)>=13 and h[q]in target;fn=p/f'native-exact-h{h[q]}.out'
 with fn.open('w')as f:
  print('TRUE 13 32 exact height',h[q],file=f)
  for i in deck:print(R[i][0],*R[i][1],file=f)
 print('actual!',h[q],Counter(h[s]for s in range(1,64)if s!=q),flush=True);target.remove(h[q])
B=[0]*64
for i,x in enumerate(A):
 for s in range(1,64):
  if x>>s&1:B[s]|=1<<i
T={a:(1<<462)-1 for a in [0,1]}
T[1]=B[q];T[0]^=B[q]
def check(deck):
 hits=[sum(A[r]>>s&1 for r in deck)for s in range(64)];pairs=list(itertools.combinations(range(32),2));random.Random(1617).shuffle(pairs)
 for i,j in pairs:
  x,y=A[deck[i]],A[deck[j]];c=hits[q]-((x>>q)&1)-((y>>q)&1);tar=target.intersection({c,c+1,c+2})
  if not tar:continue
  d2=0;d1=0
  for s in range(1,64):
   if s!=q:
    d=k-hits[s]+(x>>s&1)+(y>>s&1)
    if d>=2:d2|=1<<s
    if d>=1:d1|=1<<s
  g=(1<<462)-1;z=d2
  while z:s=(z&-z).bit_length()-1;z&=z-1;g&=B[s]
  a=g
  while a:
   ii=(a&-a).bit_length()-1;a&=a-1;u=d1&~A[ii];b=g
   while b and u:s=(u&-u).bit_length()-1;u&=u-1;b&=B[s]
   if not b:continue
   for h in list(tar):
    t=h-c-(A[ii]>>q&1)
    if t in (0,1) and b&T[t]:
     bb=b&T[t];jj=(bb&-bb).bit_length()-1;xx=list(deck);xx[i]=ii;xx[j]=jj;emit(xx);tar.remove(h)
   if not tar:break
for f in ['h5.txt','h3.txt','h0.txt']:
 row=[tuple(map(int,l.split()))for l in(p/f).read_text().splitlines()[1:]];ids=[R.index((r[0],r[1:]))for r in row];check(ids)
print('still not certified by these three radius2 neighborhoods',target)
