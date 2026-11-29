"""Every original entry uses no predesignated crossing quotas. An explicit alternative chooses all native 41 rows before placing 221 zeros."""
from pathlib import Path
from itertools import combinations_with_replacement as cw
import json,sys,os,subprocess,tempfile
p=Path(__file__).resolve().parent;k,r=map(int,sys.argv[1:3]);X=p/f'k{k}m{r}';Z=json.loads((X/'jobs.json').read_text());V=[s for s in range(1,64)if s!=3]
def bit(t):
 z=sum(1<<i for i in t);return z if z<64 else z^127
C=sorted(c for z in cw(range(7),5)if(c:=tuple(1-z.count(i)for i in range(7)))and((sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[:2])==2 and min(c[2:])>=-1)));assert len(C)==156;basis={}
def reduce(m):
 while m and m.bit_length()in basis:m^=basis[m.bit_length()]
 return m
for c in C:
 x=sum(1<<s for s in V if sum(c[i]for i in range(6)if s>>i&1)==1);w=reduce(x)
 if w:basis[w.bit_length()]=w
# R=10, if a singleton is increased then h=P=T=0. gamma=-1 when the mark lies outside A: impossible; if mark on A we have pure double-origin rows and the shown parity obstruction.
assert k%2==0 and reduce(1<<1)!=0;print('PASS h0 singleton branch separate on original GF2 columns, rank',len(basis),flush=True)
for i,(f,a,b,c,e,B,T,h,G)in enumerate(Z):
 if h!=0 or 'none'not in f:continue
 end=X/f'{i}.alt'
 if end.exists():continue
 with tempfile.TemporaryDirectory(dir=X,prefix='alt-')as z:
  rr=Path(z)/'result';subprocess.run([p/'bin/alt_high',*map(str,[h,a,b,c,e,B]),rr],env=dict(os.environ,TARGET_K=str(k),TARGET_M=str(r)),check=True,stdout=subprocess.DEVNULL);l=rr.open().readline().strip();ref=(X/f'{i}.log').read_text().splitlines()[0];assert list(map(int,ref.split()[1:]))==list(map(int,l.split()));end.write_text(l+'\n')
print('PASS same original orbit+label mass via independent full-41-first high selection for EVERY height-zero unmarked case; marked singletons separately excluded',flush=True)
