"""Union by original 955 keys, only close a native path if each genuine seven-type signature under the original key has a completed exact NO receipt."""
from pathlib import Path
from collections import defaultdict
import json,sys
p=Path(__file__).resolve().parent;x=p.parent/'k13m32';j=json.loads((x/'all.json').read_text());z0=p.parent/'transport9/receipts';cert=defaultdict(set);hits=0
for fn in ('four_hard_unrestricted.log','four_mod3.log','medium.log','large.log','band1.log','band2.log','k7large.log','deep_branch.log','rare_short.log','rare_fast.log','atom_fast.log','atom11.log','atom13.log','atom11par.log','pairs_small.log','pairs_fast.log','pairs_zero.log','pairs_one.log','pairs_short.log'):
 if not(p/fn).is_file():continue
 for l in (p/fn).read_text().splitlines():
  if not l.startswith('COMPLETE '):continue
  a=l.split();assert a[2] in ('NO','YES')
  if a[2]=='YES':hits+=1;continue
  i,g=map(int,a[1].split('-'));q=j[i];assert [int(a[4]),int(a[6])]==q[5:7]and a[7]=='frames' and int(a[8])>0 and a[-2:] ==['orientations','0'];cert[i].add(g)
native=set();old=set();mixed=set();todo=[];np=0;partial=[]
for i,q in enumerate(j):
 cf,a,b,c,e,P,T,h,G,R,l,s=q
 if h!=9:continue
 d=x/f'{i}.done';dd=z0/d.name
 if R[0]:
  if d.is_file():mixed.add(i)
  continue
 if d.is_file()or dd.is_file():old.add(i)
 if i in cert:
  assert not s
  exp=set()
  for n in range(33):
   for y in range(33):
    z=32-a-b-c-n-e-y
    if z>=0 and a*6+(b+c)*5+(n+e)*4+y*3+z*2==91 and 5*b+8*n+4*e+9*y+10*z==269+P and 10*c+4*n+12*e+12*y+20*z==455+T:exp.add(n)
  assert cert[i]<=exp and exp
  if cert[i]==exp:native.add(i)
  else:partial.append((i,len(cert[i]),len(exp)))
 if i not in old|native:todo.append(i)
print('h9',len(mixed),'mixed;',len(old),'via original/transport;',len(native),'via true graph decoder',sorted(native),'overlap',len(native&old),'unique union',len(mixed|old|native),'/955','pure',len(old|native),'/217','missing',todo,'partial native',partial,'positive count',hits)
