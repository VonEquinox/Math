from logrank_cnf import *
from axial_deleted import S0
from fractions import Fraction
from functools import cmp_to_key
from construct_ico import PHI,U
import subprocess

def process():
 B=393967375;rr=[i for i in range(32)if B>>i&1];S=S0();ss=[[div(z,F[fs[i]][1])for z in row]for i,row in zip(rr,S)];q=json.loads((here/'axial_exact_factors9.json').read_text());fld=lambda x:tuple(map(Fraction,x));fac=[([div(fld(x),F[fs[i]][1])for i,x in zip(rr,a)],[fld(x)for x in b])for a,b in q];n,m,k=20,16,9
 sm=[sum(1<<j for j,x in enumerate(r)if x!=O)for r in ss];mask=[]
 for a,b in fac:
  cols=sum(1<<j for j,x in enumerate(b)if x!=O);rows=sum(1<<i for i,r in enumerate(sm)if cols&r==cols);cols=(1<<m)-1
  for i in range(n):
   if rows>>i&1:cols&=sm[i]
  mask.append((rows,cols))
 idx=sorted(range(k),key=lambda j:tuple(mask[j][0]>>i&1for i in range(n)));fac=[fac[j]for j in idx];mask=[mask[j]for j in idx];check=[]
 def exp(x):
  t=0
  while sign(sub(x,PHI))>=0:x=div(x,PHI);t+=1
  while sign(sub(x,U))<0:x=mul(x,PHI);t-=1
  return t,x
 for a,b in fac:
  vals=[exp(x) if x!=O else None for x in a]+[exp(div(U,x)) if x!=O else None for x in b];er=sorted({q[0]for q in vals if q});enr=1;em={'lo':enr};prev=er[0]-3
  for e in er:enr+=min(3,e-prev);em[e]=enr;prev=e
  em['hi']=enr+3;v=sorted({q[1] for q in vals if q}|{U},key=cmp_to_key(lambda a,b:sign(sub(a,b))));pr=[];fr=[]
  for i,z in enumerate(vals):
   key=z[0] if z else ('lo'if i<n else 'hi');mant=z[1]if z else U;pr.append(em[key]);fr.append(v.index(mant))
  check.append((pr[:n],pr[n:],fr[:n],fr[n:]))
 base='/tmp/ico_testlogbase.cnf';N=encode(S,k,base,[]);f=Path(base).read_bytes().split(b'\n',1);h=f[0].split();units=[]
 for l,(a,b) in enumerate(mask):
  for i in range(n):units.append(N['a',i,l]*(1 if (a>>i)&1 else -1))
  for j in range(m):units.append(N['b',j,l]*(1 if (b>>j)&1 else -1))
 Path(base).write_bytes(f'p cnf {int(h[2])} {int(h[3])+len(units)}\n'.encode()+f[1]+b''.join(f'{x} 0\n'.encode()for x in units));out='/tmp/ico_testlog9.cnf';encode_log(base,out,S,k,levels(ss),control=check);res=subprocess.run([str(here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical'),'-q',out],capture_output=True);assert res.returncode==10;print('PASS: exact 9-factor rank/log/saturation coding deduced from arithmetic on all 320 entries; independent SAT with all support and potential bits fixed.',flush=True)
if __name__=='__main__':process()
