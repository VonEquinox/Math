"""Independent complete aggregate→outer key set, plus separate native and boundary receipts. Does not equate a partially solved high shape with a fully solved one."""
from pathlib import Path
import sys,json
from itertools import combinations_with_replacement
p=Path(__file__).resolve().parent;g={};exec(compile((p/'ledger.py').read_text(),str(p/'ledger.py'),'exec'),g:={'__file__':str(p/'ledger.py')});native=g['native'];photo=g['old']|native
s=(p.parent/'audit_phase.py').read_text();a=s.index(' rr=json.loads(');b=s.index('assert keys==set(js)',a)
s=s[:a]+s[b:];b=s.index(';print(k,m,\'PASS all 7-class');s=s[:b]
v={'__file__':str(p/'audit_wide_types.py')};exec(compile(s,'independent seven-class enumeration, all h=9 native keys','exec'),v)
J=v['J'];keys=v['js'];assert len(keys)==217 and set(keys.values())=={i for i,z in enumerate(J)if z[7]==9 and not z[9][0]};hist={};remaining=[];from collections import Counter
Q=Counter();N=Counter()
for i in sorted(keys.values()):
 cf,a,b,c,e,P,T,h,G,R,l,ss=J[i];N[b]+=1
 if i in photo:Q[b]+=1;continue
 assert not ss
 for n in range(33):
  for y in range(33):
   z=32-a-b-c-e-n-y
   if z>=0 and 6*a+5*(b+c)+4*(n+e)+3*y+2*z==91 and 5*b+8*n+4*e+9*y+10*z==269+P and 10*c+4*n+12*e+12*y+20*z==455+T:remaining.append((a,b,c,n,e,y,z))
assert remaining and all(5<=s[1]<=6 and 18<=s[-1]<=22 and s[0]<=1 for s in remaining)
print('PASS every b4+1 outside 5,6 fully eliminated by independent seven-class counting and complete original/native ledger. b:closed/total',[(b,Q[b],N[b])for b in sorted(N)],'cut-min-max',min(s[-1]for s in remaining),max(s[-1]for s in remaining))
