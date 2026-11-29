from pathlib import Path
import json,sys,itertools,random,math
from collections import Counter
p=Path(__file__).resolve().parent;g={'__file__':str(p/'prepare_general.py')};exec((p/'prepare_general.py').read_text(),g);C=g['C'];ty=g['ty'];S=g['S'];ix=g['ix']
by={t:[i for i,c in enumerate(C)if ty(c)==t]for t in [3,4,5]};X=p.parent/'k13m32';J=json.loads((X/'all.json').read_text());d0=Path('/tmp/euler-k13-nativeframe-lists');d0.mkdir(exist_ok=True);rng=random.Random(6603)
def seedfile(codes,sg,mode,lev):
 fn=d0/f'f_{sg}_{"_".join(map(str,codes))}_{mode}_{lev}';v=[]
 if fn.exists():return fn
 for baseh in (5,3,0):
  R=[tuple(map(int,l.split()))for l in(S/f'h{baseh}.txt').read_text().splitlines()[1:]];lo=[ix[r[1:]]for r in R if ty(r[1:])in (3,4,5)];old=list(map(lambda t:sum(ty(C[j])==t for j in lo),(3,4,5)));diff=[a-b for a,b in zip(codes,old)]
  if sum(max(x,0)for x in diff)>lev or sum(max(-x,0)for x in diff)>lev:continue
  # Every small-distance removal/addition by TYPE, with no need to freeze real orientation in 2111.
  removed=[tuple(itertools.combinations([j for j in range(len(lo))if ty(C[lo[j]])==t],max(-diff[n],0)))for n,t in enumerate((3,4,5))]
  added=[tuple(itertools.combinations_with_replacement(by[t],max(diff[n],0)))for n,t in enumerate((3,4,5))]
  combos=[]
  for rem in itertools.product(*removed):
   ds=set(itertools.chain(*rem));b=[i for j,i in enumerate(lo)if j not in ds]
   for a in itertools.product(*added):combos.append(b+list(itertools.chain(*a)))
  rng.shuffle(combos)
  for a in combos[:300]:
   for m in (range(7)if mode else [0]):
    P=[m]+[j for j in range(7)if j!=m];r=sorted(ix[tuple(C[j][i]for i in P)]for j in a);v.append(tuple(r))
 vv=sorted(set(v));rng.shuffle(vv);fn.write_text(''.join(' '.join(map(str,v))+'\n' for v in vv));return fn
R=[]
for i,row in enumerate(J):
 f,a,b,c,e,P,T,h,G,M,loss,s=row
 if h not in (6,7,8)or M[0]or a+c>4 or b>6 or len(s)>1 or P>6:continue
 if (X/f'{i}.done').exists()or(p.parent/'transport9/receipts'/f'{i}.done').exists():continue
 mode=0 if not s else 1 if s[0]<2 else 2
 for n in range(33):
  z0=32-a-b-c-n-e;y=91+len(s)-6*a-5*(b+c)-4*(n+e)-2*z0;z=z0-y
  if min(y,z)<0 or 5*b+8*n+4*e+9*y+10*z!=260+h+P or 10*c+4*n+12*e+12*y+20*z!=455+T:continue
  for lev in (0,1):
   F=seedfile((n,e,y),13,mode,lev);vc=len(F.read_text().splitlines())
   if not vc:continue
   cost=max(1,(math.comb(20+b,b)*math.comb(20+P,P)/32768))*2**y*vc*(21 if h%2==0 else 1)
   R.append((h!=6,cost,lev,(f'probe{i}-{n}',13,h,a,b,c,n,e,y,z,mode,str(F))))
R.sort();print('frame targets',len(R),'first',[(e[3][0],int(e[1]),e[2])for e in R[:12]])
for h in(6,7,8):
 r=[v for v in R if v[3][2]==h];(p/f'nativeframe-h{h}.jobs').write_text(''.join(' '.join(map(str,v[3]))+'\n'for v in r))
