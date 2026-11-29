from pathlib import Path
import ast,math,sys,json
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';X=p.parent/'k13m32';J=json.loads((X/'all.json').read_text());ids=ast.literal_eval((n/'h8-1157.log').read_text().splitlines()[2][7:]);terms=set()
for f in n.glob('*.log'):
 for l in f.read_text().splitlines():
  if l.startswith('COMPLETE ')and ' NO P 'in l:terms.add(l.split()[1])
A=[];B=[];hcap=int(sys.argv[1])if len(sys.argv)>1 else 15
for i in ids:
 _,a,b,c,e,P,T,h,*_=J[i]
 for d in range(33):
  z0=32-a-b-c-e-d;y=91-6*a-5*(b+c)-4*(e+d)-2*z0;z=z0-y
  if min(y,z)<0 or 5*b+8*d+4*e+9*y+10*z!=268+P or 10*c+4*d+12*e+12*y+20*z!=455+T:continue
  name=f'{i}-{d}';W=T+d+e
  if W<8:B.append((name,P,T,W))
  if name in terms or W>hcap or y>12 or W<8:continue
  # Native 2111 is most expensive in the two-sided atom model.
  score=10**(max(0,(W-8)/3))*(math.comb(35+max(0,y-5)-1,max(0,y-5))+.05)*(2.6**(a+c+e+d))*(4**(y/3))*(1.8**T)
  A.append((score,(name,13,8,a,b,c,d,e,y,z),W))
A.sort();(p/f'small{hcap}.jobs').write_text(''.join(' '.join(map(str,x))+'\n'for _,x,_ in A));print('physical residual subsets with sufficient catalog',len(A));print('first 16 rows / physical W',[(q[0],w)for _,q,w in A[:16]]);print('analytical W<8 lower',len(B))
with (n/'h8-sharp-triple-lower.log').open('w')as f:
 for name,P,T,W in B:print('COMPLETE',name,'NO P',P,'T',T,'frames 1 actual-triangle-atom-weight',W,'strict-lower 8 orientations 0',file=f)
