"""Regenerate positive-emission and true hard survivor degree cases, unclipped; compare UNSHARDED and every residue at depth four, every raw surviving multiset, and the 4 real postprocessors."""
from pathlib import Path
import os,subprocess as sp,re,hashlib
from collections import Counter
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_word_partition_qa';Z.mkdir(exist_ok=True)
base={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('ROW_ORDER','FLIP_DEGREE','SIG_ASC','COL_REVERSE','ROW_CLASS_ORDER','M43_CLASS_BUDGET','M43_TARGETS')}
cases=[('old_emits',9,9,251,D/'r8_43gen',dict(ROW_ORDER='31')),('new_hard',10,10,54,D/'r8_43gen_smalljoint_hw',parameters(137)),('new_on_old',9,9,251,D/'r8_43gen_smalljoint_hw',parameters(137))]
for k,p,q,i,G,x in cases:
 env=dict(base,**x);m=sum(1 for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1))
 root=Z/k;root.mkdir(exist_ok=True);N=None;tot=0;parts=[Counter()for _ in range(5)];all0=None
 for j in [-1]+list(range(16)):
  E=env if j<0 else dict(env,ROW_PREFIX_DEPTH='4',ROW_PREFIX_MOD='16',ROW_PREFIX_ID=str(j));data=b'';seq=[]
  for st,cmd,ar in [('gen',G,(p,q,7,43,i,m)),('color',W/'rank7fresh35/universal_colors7.bin',(p,q,8)),('order',D/'r8_43post',(p,q)),('sg',D/'sig8groups',(p,q)),('exp',W/'rank8pilot42/exp.bin',(p,q))]:
   r=sp.run([str(cmd),*map(str,ar)],env=E,input=data,capture_output=True,check=True);data=r.stdout;seq.append(Counter(data.splitlines()));(root/f'{j}.{st}').write_bytes(data);(root/f'{j}.{st}.log').write_bytes(r.stderr)
   if st=='gen':
    a,b,s,t,c=map(int,re.search(rb'prefix seen (\d+) visited (\d+) id (\d+) mod (\d+) degcases (\d+)',r.stderr).groups());assert c==m
    if j<0:assert(a,b,s,t)==(0,0,0,0)
    else:
     assert s==j and t==16 and b==a//16+(j<a%16)
     if N is None:N=a
     assert a==N;tot+=b
  assert not data and r.stderr.rstrip().endswith(b'failed 0')
  if j<0:all0=seq
  else:
   for u,c in enumerate(seq):parts[u].update(c)
 assert N==tot and all0==parts
 visits=int(re.search(rb'visits (\d+)',(root/'-1.gen.log').read_bytes())[1]);count=[sum(c.values())for c in all0]
 if k=='old_emits':assert count[0]>0 and count[1]>0
 if k=='new_hard':assert N==84444 and count==[0]*5
 print('PASS',k,p,q,'degree',i,'unclipped single visits',visits,'genuine surviving outputs',count,'all 16 exact mass',N,flush=True)
