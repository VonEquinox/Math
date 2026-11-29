"""Fresh computer proof that an 18/7 six-cube cover cannot have both assumptions:
all actual maximal planes unit AND its exact cut graph K_1,6. Do not infer
this excludes additional cut edges or exceptional planes. No historical solver
logs, prices, or precomputed domains are inputs."""
from pathlib import Path
import os,sys,json,subprocess,shutil,tempfile,argparse,itertools,collections
import numpy as np
P=Path(__file__).resolve().parent.parent/'small';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,w,n=None):
 print('run',*map(str,a[:4]),flush=True);f=(w/n).open('w') if n else None
 try:z=subprocess.run(list(map(str,a)),cwd=w,env=env,stdout=f or subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=True)
 finally:
  if f:f.close()
 return ((w/n).read_text() if n else z.stdout),z.stderr
def keys(p):return {tuple(map(int,l.split(None,2)[:2])) for l in p.open()}
def go(w):
 assert not list(w.iterdir()),'empty work dir needed'
 import importlib.util
 s=importlib.util.find_spec('casadi');cas=Path(s.submodule_search_locations[0]) if s else None;fl=['-I'+str(cas/'include/highs'),'-L'+str(cas),'-Wl,-rpath,'+str(cas),'-lhighs'] if cas else ['-I'+os.getenv('HIGHS_INCLUDE_DIR','/usr/include/highs'),'-lhighs']
 for q in ['star6_layers.py','star_anchor.py','directed_duals.py']:shutil.copy(P/q,w/q)
 for q in ['enumerate_maximal','sig_moments','star_sharp','star_solver']:
  run(['c++','-O3','-std=c++17',P/(q+'.cpp'),'-o',w/q]+(fl if q=='star_solver' else []),w)
 z,er=run([w/'enumerate_maximal',6],w);assert 'traces=223559' in er
 V=[u for u in range(1,128) if u.bit_count()<=3];E=list(itertools.combinations(range(7),2));A=[];cut=[];unit_geom=set();
 def geom(a,d):return sum(1<<i for i,v in enumerate(V) if sum(a[t] for t in range(7) if v>>t&1)==d)
 def weight(m):return sum((10,2,1)[v.bit_count()-1] for i,v in enumerate(V) if m>>i&1)
 seen=set()
 for l in z.splitlines():
  d,*a,_=map(int,l.split());a=tuple(sorted(a+[2*d-sum(a)]));
  if (a,d) in seen:continue
  seen.add((a,d))
  if weight(geom(a,d))==60:
   for b in set(itertools.permutations(a)):unit_geom.add(geom(b,d))
 for ss in itertools.combinations_with_replacement(range(7),5):
  b=collections.Counter(ss);a=[1-b[i] for i in range(7)];h=geom(a,1)
  if max(b.values())<=1:cut.append(h)
  else:A.append(h)
 assert len(A)==441 and len(cut)==21 and len(unit_geom)==462 and set(A)|set(cut)==unit_geom
 A=sorted(A);np.asarray(A,dtype='<u8').tofile(w/'nonedge.bin');Ec=sum(1<<i for i,e in enumerate(E) if 0 in e);cutH=[sum(1<<j for j,v in enumerate(V) if ((v>>a)^(v>>b))&1) for a,b in E if a==0];dem=[7-sum((v>>j)&1 for v in cutH) for j in range(63)];assert min(dem)>=1
 (w/'six7.graphs').write_text(''.join(' '.join(map(str,[g,Ec,6,7,441,*dem]))+'\n' for g in range(5)))
 H={};
 for j,h in enumerate(A):
  q=tuple(sum(1 for i,v in enumerate(V) if v.bit_count()==l and h>>i&1) for l in [1,2,3]);H.setdefault(q,[]).append(j)
 T=sorted(H);assert len(T)==6;need=[sum(d for d,v in zip(dem,V) if v.bit_count()==l) for l in [1,2,3]];gid=0
 with (w/'root.in').open('w') as f:
  for ss in itertools.combinations_with_replacement(range(6),12):
   ct=collections.Counter(ss)
   if any(sum(ct[j]*T[j][l] for j in ct)<need[l] for l in range(3)):continue
   h=[4,gid,len(ct)];v=[]
   for j,c in sorted(ct.items()):h.extend([j,c,len(H[T[j]])]);v+=H[T[j]]
   print(*h,*v,file=f);gid+=1
 assert gid==34;print('all 441 noncut units + 21 cuts independently regenerated from true 223559 catalogue and all b compositions; 6188 original type counts ->',gid,flush=True)
 # Synthetic positive control in whole nontrivial geometric orbit of six columns.
 # S6-permuting leaves, take the six off-centre choices of the exceptional -4.
 fold=[A.index(geom([-4 if i==j else 1 for i in range(7)],1)) for j in range(1,7)];d=[2*sum(A[j]>>i&1 for j in fold) for i in range(63)];(w/'positive.graphs').write_text(' '.join(map(str,[0,Ec,6,7,441,*d]))+'\n');(w/'positive.in').write_text(' '.join(map(str,[0,0,1,0,12,len(fold),*fold]))+'\n');r,_=run([w/'star_solver',7,18,'positive','positive.in',10000],w);assert 'yes 1'in r
 for args,log in [([sys.executable,'star6_layers.py','root.in','layers.in'],'layers.log'),([w/'star_sharp','layers.in','sharp.in',2],'sharp.log'),([sys.executable,'star_anchor.py','sharp.in','A.in',0],'A.log'),([w/'sig_moments','six7','A.in','Am.in',1],'Am.log'),([sys.executable,'directed_duals.py','six7','Am.in','Ad.in',5],'Ad.log'),([sys.executable,'star_anchor.py','Ad.in','B.in',1],'B.log'),([w/'sig_moments','six7','B.in','Bm.in',1],'Bm.log')]:
  o,er=run(args,w,log);print(o.splitlines()[-1],flush=True)
 o,er=run([w/'star_solver',7,18,'six7','Bm.in',700],w,'proof0.log');rs={}
 for l in o.splitlines():
  a=l.split()
  if 'opt'in a:
   k=int(a[0]),int(a[2]);assert k not in rs and a[a.index('yes')+1]=='0';rs[k]=a[a.index('closed')+1]=='1'
 assert set(rs)==keys(w/'Bm.in');left={k for k,v in rs.items() if not v};print('first stage certified',len(rs)-len(left),'of',len(rs),flush=True)
 if left:
  (w/'left.in').write_text(''.join(l for l in (w/'Bm.in').open() if tuple(map(int,l.split(None,2)[:2])) in left));o,_=run([w/'star_solver',7,18,'six7','left.in',30000],w,'proof1.log');met={}
  for l in o.splitlines():
   a=l.split()
   if 'opt'in a:assert a[a.index('yes')+1]=='0';met[int(a[0]),int(a[2])]=a[a.index('closed')+1]=='1'
  assert set(met)==left
  if not all(met.values()):print('NOT A PROOF; unresolved',sum(not x for x in met.values()));return 2
 print('PASS fresh: 18/7 unit-only with exact cut graph a full K1,6 star is impossible.',flush=True);return 0
if __name__=='__main__':
 x=argparse.ArgumentParser();x.add_argument('--work',type=Path);a=x.parse_args()
 if a.work:w=a.work.resolve();w.mkdir(exist_ok=True,parents=True);sys.exit(go(w))
 with tempfile.TemporaryDirectory() as t:sys.exit(go(Path(t)))
