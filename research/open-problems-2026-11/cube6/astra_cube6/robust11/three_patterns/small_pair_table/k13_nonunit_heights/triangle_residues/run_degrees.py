from pathlib import Path
import sys,ast,json,subprocess,math
p=Path(__file__).resolve().parent;k=p.parent;n=k/'native_layers'
def known():
 t=set()
 for f in list(n.glob('*.log'))+[p/'degrees-target7-free.log',p/'restart-free.log',p/'degrees-wide-free.log']:
  if f.exists():t|={l.split()[1]for l in f.read_text().splitlines()if l.startswith('COMPLETE ')and' NO P 'in l and l.rstrip().endswith('orientations 0')}
 return t
A=ast.literal_eval((n/'h8-restart.log').read_text().splitlines()[-1][7:]);J=json.loads((k/'k13m32/all.json').read_text());B=[]
for i in A:
 _,a,b,c,e,P,T,h,*_=J[i]
 for d in range(33):
  z0=32-a-b-c-d-e;y=91-6*a-5*(b+c)-4*(d+e)-2*z0;z=z0-y
  if min(y,z)<0 or 5*b+8*d+4*e+9*y+10*z!=268+P or 10*c+4*d+12*e+12*y+20*z!=455+T or T+d+e<8:continue
  B.append((T+e+d,(f'{i}-{d}',13,8,a,b,c,d,e,y,z),T,a,b,c,e,d,y))
sch=p/'degrees-wide.jobs';data=''.join(' '.join(map(str,x[1]))+'\n'for x in B)
if not sch.exists():sch.write_text(data)
else:assert sch.read_text()==data
exe=sys.argv[1]
for secs in (5,15,45,125,440,2200):
 t=known();num={i:sum(str(j[1][0]).startswith(str(i)+'-')and j[1][0]not in t for j in B)for i in A}
 for W,q,T,a,b,c,e,d,y in sorted(B,key=lambda P:((0 if P[2]<=7 else 1),num[int(P[1][0].split('-')[0])],P[2],P[0],P[-1])):
  if q[0]in t:continue
  cap=21 if W<=21 else 27
  f=p/f'native1-cap{cap}.log'
  if not f.exists()or f.read_text().splitlines()[-1][:len('SUMMARY 7')]!='SUMMARY 7':continue
  st=' '.join(map(str,q))+'\n'
  try:out=subprocess.run([exe,'/dev/stdin',n/'ternary_parity.txt',f],input=st,capture_output=True,text=True,timeout=secs)
  except subprocess.TimeoutExpired:continue
  assert out.returncode==0,(q,out.stderr)
  tail=out.stdout.strip().splitlines()[-1];assert tail.startswith('COMPLETE '+q[0]+' ');t.add(q[0]);withlog=p/'degrees-wide-free.log'
  with withlog.open('a')as o:o.write(out.stdout)
  print(tail,flush=True)
  if ' YES 'in tail:sys.exit(0)
