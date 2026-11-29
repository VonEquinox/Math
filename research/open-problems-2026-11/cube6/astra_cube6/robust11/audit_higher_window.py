"""Merge only complete named strata and global prior theorems. Labels are checked against actual inputs; no stopped endpoint accepted."""
from pathlib import Path
from collections import Counter
from ast import literal_eval
from sys import argv
p=int(argv[1]);prefix=argv[2]
def txt(s):return Path(s).read_text().splitlines()
def mat(s):return [list(map(int,l.split()))for l in txt(s)]
whole=mat(f'p{p}global.in');raw={z[0]:z for z in whole};assert len(raw)==len(whole)
inputs=mat(prefix+'.in');ids={z[0]for z in inputs};assert all(raw[z[0]]==z for z in inputs)
logs=txt(argv[3]);learn={}
for line in logs:
 z=line.split()
 if z[:1]!=['QUERY']:continue
 i=int(z[1]);assert i in ids and i not in learn and z[-2:]==['SAT','0'];learn[i]='native-emitted full integer terminal'
assert len(logs)>0
ledger=Counter()
for i,z in raw.items():
 if i in learn:ledger[learn[i]]+=1;continue
 _,x,y,b,n=z[:5]
 if n:
  s=txt('all-positive-single-snapshot.log')[-1];assert 'total 3103'in s and txt('all-positive-single-low.log')[-1]=='TOTAL 3103 4387 0 0 0 0'and txt('all-positive-single-native.log')[-1].endswith('quartic-completions 0 parity-survivors 0')
  ledger['previous all-p: no positive singleton']+=1;continue
 if y in (7,14) and b in (0,5):
  if not b:
   q=int(txt(f'two-mixed/1-{y}-b0.log')[-1].split()[-1]);lo=txt(f'two-mixed/1-{y}-b0-low.log')[-1].split();assert int(lo[1])==q and list(map(int,lo[3:]))==[0]*4
  else:
   assert txt('p8-unrestricted.log')[-1].endswith('6 valid lower instances 286')and txt('p8-unrestricted-ALL-low.log')[-1]=='TOTAL 286 500 0 0 0 0'
  ledger['previous all-p: mixed triples B=0 or 5']+=1;continue
 if len(argv)>4:
  key=(x,y,b,n,*z[-7:-4],z[-3]);K=mat('p14-hard-up.in');truekeys={(a[1],a[2],a[3],a[4],*a[-7:-4],a[-3]):a[0]for a in K}
  for f in argv[4:]:
   success={int(v[1])for l in txt(f) if (v:=l.split())and v[0]=='KEY'and v[-2:]==['sat','0']}
   if key in truekeys and truekeys[key]in success:break
  else:ledger['OPEN']+=1;continue
  ledger['free lower count via exact link']+=1;continue
 ledger['OPEN']+=1
print('p',p,'all signed questions',len(raw),'finished native input coverage',len(learn),'breakdown',dict(ledger));assert not ledger['OPEN']
