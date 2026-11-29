"""Portable signed-array + genuine edge graph replay for k=13,h=8,T=9,subcase839-d6. Does not read old run logs. Default runs all five strata, which can take considerable time; --catalogue-only omits completion; --tier N verifies just this tier."""
import subprocess,sys,tempfile,argparse
from pathlib import Path
p=Path(__file__).resolve().parent;ap=argparse.ArgumentParser();ap.add_argument('--tier',type=int,choices=range(5));ap.add_argument('--catalogue-only',action='store_true');a=ap.parse_args()
with tempfile.TemporaryDirectory()as q:
 q=Path(q);native=q/'native';cat=q/'cat';pool=q/'potential';z=q/'shape';z.write_text('839-6 13 8 0 2 0 6 4 1 19\n')
 def cc(f,d):subprocess.run(['g++','-O1','-g0','-mpopcnt','-std=c++17',str(p/f),'-o',str(d)],check=True)
 cc('signed_triangle_images.cpp',cat)
 with pool.open('w')as fp:subprocess.run([cat,'13','10','4'],stdout=fp,check=True)
 subprocess.run([sys.executable,'-B',p/'audit_signed_potential.py',pool,'13','10','4'],check=True)
 if a.catalogue_only:sys.exit()
 cc('lean_signed_native.cpp',native)
 # Native seven-owner controlled positive, input only B and full parameter counts; independently multiply all native outputs.
 for i,k,h in ((4,6,2),(5,8,5),(0,20,20)):
  s=subprocess.check_output([native,p/f'plant{i}.jobs',p/f'plant{i}.signed-only','-1','1'],text=True);assert ' verdict YES 'in s and s.startswith('TRUE ')
  R=[]
  def gen(A,n):
   if len(A)==6:R.append(A+(1-n,));return
   for v in range(n+1):gen(A+(1-v,),n-v)
  gen((),5);n=0
  for line in s.splitlines():
   if not line.startswith('TRUE '):continue
   n+=1;m=int(line.split(' marked ')[1].split()[0]);V=[R[int(a)]for a in line.split('ids ')[1].split()]
   for t in range(128):
    d=sum(sum(r[j]for j in range(7)if t>>j&1)==1 for r in V)
    assert d==0 if t in(0,127)else d==h if t in(m,127^m)else d==k if min(t.bit_count(),(127^t).bit_count())==1 else d>=k
  print('PASS genuine B-only positive',k,h,n,flush=True)
 tiers=[a.tier]if a.tier is not None else list(range(5));want=[5445,627,64,7,4]
 for t in tiers:
  s=subprocess.check_output([native,z,pool,str(t),'1'],text=True);print(s,flush=True);u=s.splitlines()[-1].split();assert u[:10]==['SIGNED_POTENTIAL','839-6','tier',str(t),'mode','1','verdict','NO','allB','6147']and int(u[11])==want[t]and u[-2:]==['actual-oriented','0']
 if a.tier is None:print('PASS all five physical tiers',sum(want))
