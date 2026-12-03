import sys
from pathlib import Path
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent;W=(4953,982,371,157,100);T={0:[],1:[]}
for l in (D/'n9_regular_high.txt').read_text().splitlines():
 if not l.startswith('H '):continue
 g,*a=map(int,l.split()[1:]);d=sum(a)//2;H=[0]*5;ss=[0]*512
 for x in range(1,512):
  ss[x]=ss[x&(x-1)]+a[(x&-x).bit_length()-1]
  if ss[x]==d:H[min(x.bit_count(),10-x.bit_count())-1]+=1
 w=sum(x*y for x,y in zip(W,H));T[g].append((w,d,tuple(a),tuple(H)))
with(D/'n9_b7_high_summary.txt').open('w')as f:
 for g in range(2):
  a=sorted(T[g],reverse=True);th=(25677,52776)[g];use=[z for z in a if z[0]>=th];print('good'if g else 'bad','initial',len(a),'cutoff',th,'orbits',len(use),'denoms',sorted(set(y for x,y,*z in use)),file=f)
  for z in use:print(*z[:2],*z[2],*z[3],file=f)
print([(g,sorted(v,reverse=True)[:4])for g,v in T.items()]);print('\n'.join(l for l in (D/'n9_b7_high_summary.txt').read_text().splitlines()if l.startswith(('bad','good'))))
