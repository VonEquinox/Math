"""Independent uncapped ORIGINAL native tree for actual positive certificates of our two new signed codes.
None of these repeat trees are counted twice, no fragments accepted; all 4 genuine final processors run.
"""
from pathlib import Path
from run_m43_census import S,g
import subprocess as sp,os,re,sys,json
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');O=W/'rank8_m43_signed_word_qa';O.mkdir(exist_ok=True);samples={}
for z in sorted((W/'rank8_m43_tail').glob('0227*')):
 parts=z.name.split('_');so=int(parts[4])
 if so not in(104,105,106,107,108,109):continue
 key,phys=parts[1:3];items=[]
 for t in z.glob('*.OK'):
  for ln in t.with_suffix('.words').read_text().splitlines():
   j,mode,n,e,ar,co=ln.split();n=int(n);assert n>=0
   if mode=='C'and 25000<=n<=1400000:items.append((n,int(j),ar,co))
 if items:samples[key,phys,so]=sorted(items)[len(items)//2]
total=[0]*3
for (key,phys,so),(n,j,ar,co)in sorted(samples.items()):
 p,q=map(int,phys.split('x'));A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)]
 assert ''.join(map(str,A[j][0]))==ar and ''.join(map(str,A[j][1]))==co
 base=O/f'{phys}_{j}_{so}';env={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('FLIP_DEGREE','ROW_ORDER','ROW_CLASS_ORDER','SIG_ASC','COL_REVERSE')}
 env.update(ROW_ORDER='1'if so in (106,109)else'3',FLIP_DEGREE=str(int(so in (105,108))));cur=b''
 for tag,exe,args in [('gen',D/'r8_43gen',[p,q,7,43,j,len(A)]),('color',W/'rank7fresh35/universal_colors7.bin',[p,q,8]),('order',D/'r8_43post',[p,q]),('sg',D/'sig8groups',[p,q]),('exp',W/'rank8pilot42/exp.bin',[p,q])]:
  s=sp.run([str(exe),*map(str,args)],env=env,input=cur,capture_output=True,check=True);cur=s.stdout;lg=s.stderr.decode();Path(str(base)+'.'+tag+'.log').write_bytes(s.stderr);Path(str(base)+'.'+tag).write_bytes(cur)
  if tag=='gen':v=int(re.search(r'visits (\d+)',lg)[1]);em=int(re.search(r'parityorbits (\d+)',lg)[1]);assert em==len(cur.splitlines())and f'prefix seen 0 visited 0 id 0 mod 0 degcases {len(A)}'in lg
 assert not cur and lg.strip().endswith('failed 0');vals=[1,n,v];total=[a+b for a,b in zip(total,vals)];print('PASS actual',phys,'signed mode/word',so,j,'signed and original unbounded nodes',n,v,'original emits',em,flush=True)
print('PASS cases,signed nodes,older independent native nodes',*total)
