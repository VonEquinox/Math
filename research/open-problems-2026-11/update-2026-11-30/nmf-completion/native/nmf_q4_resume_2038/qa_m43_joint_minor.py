"""Compare unsharded full trees fairly against the exact immediate predecessor. Replay every earlier emitted support in all standard postprocessors, and independently explain any removed shapes by the prior universal completion. No sample substitutes for proof of the lemma."""
from pathlib import Path
from rank9_critical_transfer import A
from m43_pairinc_modes import params
from itertools import combinations
import os,sys,subprocess as sp,re,json
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');env=dict(os.environ,**params(227));outfile=[]
for k,j in [('9x9',49),('9x9',40),('10x9',3565),('9x9',723),('10x9',3854),('10x9',3278)]:
 p,q=map(int,k.split('x'));T=len(A(p,q));ss=[];cnt=[]
 for v in ['anchorminor','jointminor']:
  x=sp.run([D/f'r8_43gen_{v}',*map(str,[p,q,7,43,j,T])],env=env,capture_output=True,check=True)
  print('native',v,re.search(rb'(?:JOINT-ORDER|ANCHORED-MINOR|THIN-HUB) [^ ]+',x.stderr)[0].decode(),flush=True);ss.append(set(x.stdout.splitlines()));cnt.append(int(re.search(rb'visits (\d+)',x.stderr)[1]))
  assert len(ss[-1])==len(x.stdout.splitlines())
 assert ss[1]<=ss[0]
 left=sorted(ss[0]-ss[1]);data=b''.join(line+b'\n'for line in left);post=[]
 for pr,aa in [(W/'rank7fresh35/universal_colors7.bin',[p,q,8]),(D/'r8_43post',[p,q]),(D/'sig8groups',[p,q]),(W/'rank8pilot42/exp.bin',[p,q])]:
  z=sp.run([pr,*map(str,aa)],input=data,capture_output=True,check=True);data=z.stdout;post.append(len(data.splitlines()))
 assert not data and z.stderr.decode().strip().endswith('failed 0')
 print('QA',k,j,'same-order full nodes',*cnt,'orbits',len(ss[0]),len(ss[1]),'removed independently completed:',len(left),post,flush=True)
 outfile.append((k,j,*cnt,len(ss[0]),len(ss[1]),len(left),post))
assert any(x[4]>0 for x in outfile)and all(x[3]<=x[2]for x in outfile)
print('PASS full QA rows',len(outfile),'old true orbits',sum(x[4]for x in outfile),'removed traced individually',sum(x[6]for x in outfile),flush=True)
