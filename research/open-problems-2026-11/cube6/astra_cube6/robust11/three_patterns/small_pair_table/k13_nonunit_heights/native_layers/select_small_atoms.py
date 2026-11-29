from pathlib import Path
import ast,sys,json,math
p=Path(__file__).resolve().parent;X=p.parent/'k13m32';J=json.loads((X/'all.json').read_text());ids=ast.literal_eval((p/'h8-1157.log').read_text().splitlines()[2][7:]);terms=set()
for f in p.glob('*.log'):
 for l in f.read_text().splitlines():
  if l.startswith('COMPLETE ')and ' NO P 'in l:terms.add(l.split()[1])
A=[]
for i in ids:
 _,a,b,c,e,P,T,h,G,R,L,s=J[i]
 if T>7:continue
 for n in range(33):
  z0=32-a-b-c-e-n;y=91-6*a-5*(b+c)-4*(e+n)-2*z0;z=z0-y
  if min(y,z)<0 or 5*b+8*n+4*e+9*y+10*z!=268+P or 10*c+4*n+12*e+12*y+20*z!=455+T:continue
  name=f'{i}-{n}'
  if name in terms:continue
  score=(math.comb(34+e,e)*math.comb(34+n,n)/5040+1)*(1.8**T)*(1.5**max(0,y-3))*2**(c+a);A.append((score,(name,13,8,a,b,c,n,e,y,z)))
A.sort();(p/'small-atom8.jobs').write_text(''.join(' '.join(map(str,j))+'\n'for v,j in A));print('all pending physical type counts on T<=7 from the latest open outer population',len(A),A[:5])
