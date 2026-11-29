from pathlib import Path
import json,ast,re,sys
p=Path(__file__).resolve().parent;mode=sys.argv[1];D={}
for l in(p/f'pair-mitm-{mode}-targets.txt').read_text().splitlines():
 i,a,b,L=ast.literal_eval(re.sub(r'np.int64\((\d+)\)',r'\1',l));Z=[0 if s in(0,3)else 11 for s in range(64)]
 for _,(d,c)in L:
  for s in range(64):Z[s]-=int(sum(c[j]for j in range(6)if s>>j&1)==d)
 D[i]=(27-len(L),Z)
with(p/f'pair-mitm-{mode}-native.in').open('w')as f:
 for no,l in enumerate((p/f'pair-mitm-{mode}-survivors.txt').read_text().splitlines()):
  vv=l.split();i=int(vv[0]);t,z=D[i];z=z[:]
  for s in map(int,vv[2:]):z[s]+=1
  print(no,i,t,*z,file=f)
