"""Self-contained cold signed-image and true-hit replay for one 13-heavy punctured 32-plane T=11 suite. Default 893-6; --tier i checks just the requested layer."""
import argparse,subprocess,sys,tempfile,shutil
from pathlib import Path
from itertools import combinations_with_replacement
p=Path(__file__).resolve().parent;a=argparse.ArgumentParser();a.add_argument('--case',choices=['893-6','849-5','893-5','849-4','893-4','849-3'],default='893-6');a.add_argument('--tier',type=int);o=a.parse_args();allrows=[tuple(1-v.count(j)for j in range(7))for v in combinations_with_replacement(range(7),5)];# native order counts b0=0,...; itertools order is reversed after coefficient sign transform, generate directly:
native=[]
def rec(v,k):
 if len(v)==6:native.append(v+(1-k,));return
 for j in range(k+1):rec(v+(1-j,),k-j)
rec((),5);assert sorted(native)==sorted(allrows)and len(native)==462
def plants(exe,q):
 for name,j,k,h in [('genuine8',5,8,5),('genuine7D','stress',10,9)]:
  if j=='stress':job=p/'native7d1e.jobs';data=p/'native7d1e.signed'
  else:job=p/f'plant{j}.jobs';data=p/f'plant{j}.signed-only'
  v=subprocess.check_output([exe,job,data,'-1','1'],text=True);S=v.splitlines()[-1];assert ' verdict YES 'in S and ' price-fallback 0 'in S;P=0
  for l in v.splitlines():
   if l.startswith('TRUE '):
    q=int(l.split(' marked ')[1].split()[0]);H=[native[int(i)]for i in l.split('ids ')[1].split()]
    for s in range(128):
     t=sum(sum(r[i]for i in range(7)if s>>i&1)==1 for r in H);assert t==0 if s in (0,127)else t==h if s in(q,127^q)else t==k if min(s.bit_count(),(127^s).bit_count())==1 else t>=k
    P+=1
  assert P;print('PASS positive no-fallback',name,P,flush=True)
with tempfile.TemporaryDirectory()as d:
 q=Path(d);ex=q/'native';gen=q/'gen';g=q/'pool';j=q/'job';job=next(l for l in(p/'degrees-wide.jobs').read_text().splitlines()if l.startswith(o.case+' '));j.write_text(job+'\n');_,k,h,a,b,c,dd,e,y,z=job.split();k,h,dd,e,y,z=map(int,[k,h,dd,e,y,z]);L=11+dd-2*e+3*y;assert (k,h)==(13,8)
 subprocess.run(['g++','-std=c++17','-O2',p/'signed_triangle_images.cpp','-o',gen],check=True);subprocess.run([sys.executable,'-B',p/'build_pair_intersection_front.py',ex],check=True)
 plants(ex,q)
 with g.open('w')as F:subprocess.run([gen,str(k),str(L),str(e)],stdout=F,check=True)
 subprocess.run([sys.executable,'-B',p/'audit_signed_potential.py',g,str(k),str(L),str(e)],check=True);N=int(g.read_text().splitlines()[-1].split()[-1]);qty=0
 for t in ([o.tier]if o.tier is not None else range(e+1)):
  v=subprocess.check_output([ex,j,g,str(t),'1'],text=True);print(v,end='',flush=True);s=v.splitlines()[-1].split();assert s[:8]==['SIGNED_POTENTIAL',o.case,'tier',str(t),'mode','1','verdict','NO'];m={s[i]:int(s[i+1])for i in range(8,len(s),2)};assert m['allB']==N and m['tierB']==m['ternary'] and m['actual-oriented']==0 and m['price-fallback']==0;qty+=m['tierB']
 if o.tier is None:assert qty==N;print('PASS all genuinely physical integer tiers',o.case,qty)
