"""Small independent outer audit: derive all candidate keys from the full maximal trace catalogue and native seven layer counts, then inspect actual terminal receipts. This is a fresh ledger/partition audit, not a claim that every heavy search was rerun here."""
from itertools import combinations_with_replacement as cw
from pathlib import Path
import sys,json
p=Path(__file__).resolve().parent; K=p.parent;X=K/'k13m32';T=K/'transport9/receipts';geom=(p.parents[5]/'astra_clifton4/real_orbits6.tsv');assert geom.is_file(),geom
src=(K/'audit_phase.py').read_text();a=src.index(' rr=json.loads(');b=src.index('assert keys==set(js)',a);src=src[:a]+src[b:];src=src.split(';print(k,m,')[0]
keys=[];outer=[]
for phase in (0,1):
 sys.argv=[str(p),str(X),'13','32',str(geom),'9',str(phase)];g={'__file__':str(p/'verify_full_h9.py')};exec(compile(src,'independent native layer signature enumeration','exec'),g);keys.append(g['keys']);outer.append(g['js'])
assert list(map(len,keys))==[217,738]
M={};A=json.loads((X/'all.json').read_text())
for f in sorted(p.glob('*.log')):
 for l in f.read_text().splitlines():
  if not l.startswith('COMPLETE '):continue
  v=l.split()
  if len(v)<9 or '-'not in v[1]or v[2:4]!=['NO','P'] or not v[1].replace('-','').isdigit():continue
  i,n=map(int,v[1].split('-'));w=A[i];assert w[5:7]==[int(v[4]),int(v[6])] and v[7]=='frames'and int(v[8])>0 and v[-2:]==['orientations','0']
  if w[7]!=9:continue
  assert not w[9][0]and not w[11]
  M.setdefault(i,{}).setdefault(n,[]).append(f.name)
tot=[0,0];original=transport=native=0;native_only=[];onlystats=[]
for phase in (0,1):
 for key,i in outer[phase].items():
  cf,a,b,c,e,P,Tr,h,G,R,loss,s=A[i];orig=False;tr=False
  for f in (X/f'{i}.done',T/f'{i}.done'):
   if not f.is_file():continue
   z=json.loads(f.read_text());H=z[5];v=z[6].split()
   assert len(z)==8 and z[:5]==[i,cf,R,s,loss]and H[:5]==[9,a+b+c,e,P,Tr] and H[-2]>=H[-1]>=0 and v[:7]==['COMPLETE','9','range','0',str(H[-1]),'labels',str(H[-2])]and v[-3:]==['native','systems','zero']and len(z[7])==64 and int(z[7],16)>=0
   if f.parent==X:orig=True
   else:tr=True
  nativeok=False
  if i in M:
   U=set()
   # Independent linear inversion: z=32-(a,b,c,...), delete y by S=91.
   for n in range(33):
    z0=32-a-b-c-e-n
    y=91-6*a-5*(b+c)-4*(e+n)-2*z0;z=z0-y
    if min(z,y)>=0 and 5*b+8*n+4*e+9*y+10*z==269+P and 10*c+4*n+12*e+12*y+20*z==455+Tr:U.add(n)
   assert U and set(M[i])<=U;nativeok=U==set(M[i])
  assert orig or tr or nativeok,i
  tot[phase]+=1;original+=orig;transport+=tr;native+=nativeok
  if not orig and not tr:native_only.append(i);onlystats.append((i,sorted(M[i])))
assert tot==[217,738];print('PASS: from 243 actual maximal types and seven native unit types, full h9 population',sum(tot),'; all pure',tot[0],'; all mixed',tot[1],'; original receipts',original,'transport receipts',transport,'native whole keys',native,'native-only pure keys',sorted(native_only));print('native-only splits',sorted(onlystats))
