from pathlib import Path
import math,ast,json
n=Path(__file__).resolve().parent;k=n.parent;J=json.loads((k/'k13m32/all.json').read_text());Is=ast.literal_eval((n/'h8-pm73.log').read_text().splitlines()[-1][7:]);A=[]
for i in Is:
 _,a,b,c,e,P,T,h,G,R,L,s=J[i];assert h==8 and not R[0]and not s
 for m in range(33):
  z0=32-a-b-c-e-m;y=91-6*a-5*(b+c)-4*(m+e)-2*z0;z=z0-y
  if min(y,z)<0 or 5*b+8*m+4*e+9*y+10*z!=268+P or 10*c+4*m+12*e+12*y+20*z!=455+T:continue
  fr=math.comb(41+c,c)*math.comb(104+e,e)*math.comb(104+m,m)*math.comb(139+y,y)*math.comb(6+a,a)/5040;cost=max(1,fr)*1.55**T
  A.append((cost,(f'{i}-{m}',13,h,a,b,c,m,e,y,z)))
A.sort();
for low,high,name in [(0,35,'cheap'),(35,90,'medium')]:
 (n/f'h8-native-{name}.jobs').write_text(''.join(' '.join(map(str,z))+'\n'for _,z in A[low:high]));print(name,[(z[0],round(math.log10(t),1))for t,z in A[low:high][:10]])
