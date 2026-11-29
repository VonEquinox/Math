from pathlib import Path
import itertools,os,subprocess as sp,re,time,hashlib
w=Path(__file__).resolve().parent;d=Path('/tmp/euler_nmf_work');B=w/'rank8_m43_tail';Z=w/'rank8_m43_frontier_qa';Z.mkdir(exist_ok=True)
for phys in ['11x9','9x11','9x9','10x9','10x10']:
 p,q=map(int,phys.split('x')); lines=[];emit=[]
 for f in sorted(B.glob(f'*_{phys}_*_3_*/*.words')):
  # skip physical mismatches (folder naming includes canonical key first)
  if f.parent.name.split('_')[2]!=phys:continue
  for s in f.read_text().splitlines():
   j,mode,n,e,a,b=s.split()
   if mode=='C' and 1000<int(n)<200000:lines.append((int(n),int(j)))
   if mode=='E' and int(n)<200000:emit.append((int(n),int(j)))
 l=sorted(set(lines));ee=sorted(set(emit));tests=[l[len(l)*i//4]for i in (1,2,3)if l]+ee[:2];env=dict(os.environ,ROW_ORDER='3')
 for n,j in tests:
  M=[(a,b)for a in itertools.combinations_with_replacement(range(2,8),p)if sum(a)==43 for b in ()] if False else None
  t={ '11x9':14700,'9x11':14700,'9x9':4851,'10x9':13426,'10x10':9453}[phys];sig=[]
  for suffix in ('','_frontier'):
   st=time.monotonic();r=sp.run([str(d/f'r8_43gen{suffix}'),*map(str,[p,q,7,43,j,t])],env=env,capture_output=True,check=True);ss=r.stderr.decode()
   z=Z/f'{phys}_{j}{suffix}';z.with_suffix('.words').write_bytes(r.stdout);z.with_suffix('.log').write_bytes(r.stderr);nodes=int(re.search(r'visits (\d+)',ss).group(1));em=int(re.search(r'parityorbits (\d+)',ss).group(1));assert em==len(r.stdout.splitlines());sig.append((nodes,em,hashlib.sha256(r.stdout).hexdigest()))
  assert sig[0][0]==n and sig[0][1:]==sig[1][1:] and sig[0][0]>=sig[1][0];print(phys,j,'old/new visits',sig[0][0],sig[1][0],'exactly same canonical words',sig[0][1],flush=True)
print('PASS all preselected uncapped canonical streams matched byte-for-byte',flush=True)
