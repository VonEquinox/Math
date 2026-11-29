"""From-scratch conditional theorem: 18 hyperplanes almost 7-covering the
six-cube cannot have 3 maximal nonunit columns. Raw cones, candidate catalogues
and Boolean point demands are regenerated. The only historical data read
are proposed nonnegative integer price directions (proof certificates) and
suggested indices of easy graphs (accepted only after checking)."""
from pathlib import Path
import sys,os,json,shutil,subprocess,argparse,itertools,collections
import numpy as np
HERE=Path(__file__).resolve().parent;SRC=HERE.parent/'small';PROOF=HERE.parent/'small8proof';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def go(c,w,name=None):
 print('running',*map(str,c[:4]),flush=True)
 f=(w/name).open('w') if name else None
 try:z=subprocess.run(list(map(str,c)),cwd=w,env=env,check=True,text=True,stdout=f or subprocess.PIPE,stderr=subprocess.PIPE)
 finally:
  if f:f.close()
 return ((w/name).read_text() if name else z.stdout),z.stderr
def kk(p):return {tuple(map(int,l.split()[:2])) for l in p.open()}
def lookup(cas):
 if cas:return [f'-I{cas}/include/highs',f'-L{cas}',f'-Wl,-rpath,{cas}','-lhighs']
 import importlib.util
 a=importlib.util.find_spec('casadi')
 if a:return lookup(str(Path(a.submodule_search_locations[0])))
 return ['-I'+os.environ.get('HIGHS_INCLUDE_DIR','/usr/include/highs'),'-lhighs']
def main(w,jobs):
 assert not list(w.iterdir()),'empty working directory required'
 ss='six_lp_first.py sig6.py regional_profiles.py directed_duals.py split_hard7.py run_stratified_shards.py positive_groups.py'.split()
 for s in ss+['upper-7-19-weight1.json','upper-8-21-weight1.json','upper-10-26-weight1.json']:shutil.copy(SRC/s,w/s)
 cc=os.getenv('CXX','c++');cflag=[cc,'-O3','-std=c++17'];fl=lookup(os.environ.get('CASADI_DIR'))
 for s,src in [('enumerate_maximal',SRC),('catalog',PROOF),('graph6all',SRC),('six_exact_lp',SRC),('sig_moments',SRC),('sig_mcut',SRC),('sig_mcut_cross',SRC),('sig_search_cut',PROOF),('learned_moment',SRC),('semigroup_parity',SRC),('orbit_core',SRC),('profile_boxes',SRC)]:
  go(cflag+[src/(s+'.cpp'),'-o',w/('sig_search_fixed' if s=='sig_search_cut' else s)]+(fl if s in {'sig_search_cut','six_exact_lp'} else []),w)
 o,er=go([w/'enumerate_maximal',6],w);assert 'traces=223559' in er
 V=[x for x in range(1,128) if x.bit_count()<=3];C={}
 for l in o.splitlines():
  d,*a,old=map(int,l.split());a=tuple(sorted(a+[2*d-sum(a)]));wt=sum((10,2,1)[v.bit_count()-1] for v in V if sum(a[i] for i in range(7) if v>>i&1)==d);C[d,a]=wt
 assert len(C)==243
 (w/'classes.txt').write_text(''.join(' '.join(map(str,[d,wt,*a]))+'\n' for (d,a),wt in sorted(C.items(),key=lambda z:(-z[1],z[0][0],z[0][1]))))
 s,_=go([w/'catalog'],w);assert '223538'in s;h,_=go([w/'graph6all',7,18,17,w,w/'six7'],w);assert 'retained 579'in h;print(s,h,flush=True)
 for mode in [0,1]:go([sys.executable,w/'six_lp_first.py',7,mode],w,f'initial-{mode}.log')
 roots=sorted(((int(p.stem[1:]),np.load(p)) for p in (w/'six7-col1').glob('g*.npy')),key=lambda a:(len(a[1]),a[0]));assert len(roots)==579
 easy={int(l) for l in (HERE/'early_graph_ids.txt').open()};fa=(w/'six7-processed.in').open('w');fe=(w/'easy.in').open('w')
 for g,a in roots:
  l=' '.join(map(str,[g,len(a),*a]))+'\n';fa.write(l)
  if g in easy:fe.write(l)
 fa.close();fe.close();s,_=go([w/'six_exact_lp',7,18,400,1,'six7','easy.in'],w,'six7-feas0.log')
 assert 'WITNESS' not in s;good={int(l.split()[0]) for l in s.splitlines() if ' cert 1 ' in l};print('whole roots replayed',len(good),'of',len(easy),flush=True)
 go([sys.executable,w/'sig6.py',7,18],w,'options.log');sd=json.loads((w/'sig6-7.json').read_text());T=np.array(sd['types']);Q={int(e):np.array(v,np.int32) for e,v in sd['options'].items() if v};bad=T@np.array([10,2,1])<60
 with (w/'types-7.txt').open('w') as f:
  print(len(T),file=f)
  for x in T:print(*x,file=f)
  for e,r in Q.items():
   for i,row in enumerate(r):
    if int(row[bad].sum())!=3:continue
    j=np.where(row!=0)[0];print(e,i,len(j),*(v for k in j for v in [k,int(row[k])]),file=f)
 go([w/'profile_boxes',7,'six7','types-7.txt','six7-processed.in','boxes7.ids','six7-feas0.log'],w,'boxes.log')
 # Read archived certificates as suggestions only. All max scores and gaps
 # are recomputed, for this run's permitted columns, with integer arithmetic.
 shutil.copy(HERE/'nonnegative_prices.tsv',w/'warm7.ids.w');prices=collections.defaultdict(list)
 for l in (w/'warm7.ids.w').open():
  g,*y=map(int,l.split());assert len(y)==63 and min(y)>=0;prices[g].append(y)
 H=np.fromfile(w/'nonedge.bin','<u8');A=np.stack([(H>>i)&1 for i in range(63)],axis=1).astype(np.int32);rank=np.array([x.bit_count() for x in V]);wt=np.stack([A[:,rank==l].sum(axis=1) for l in (1,2,3)],axis=1);tx={tuple(x):i for i,x in enumerate(T)};ct=np.array([tx.get(tuple(x),-1) for x in wt]);G={}
 for ln in (w/'six7.graphs').open():
  g,m,e,_,n,*d=map(int,ln.split());G[g]=(e,np.array(d,np.int32))
 still=0
 with (w/'warm7.ids').open('w') as f:
  for ln in (w/'boxes7.ids').open():
   g,_,n,*o=map(int,ln.split());assert len(o)==n
   e,d=G[g];q=Q[e];Y=np.asarray(prices[g],np.int32)
   if n and Y.size:
    assert 63*int(Y.max())*18<2**31;I=np.load(w/f'six7-col1/g{g}.npy');I=I[ct[I]>=0];seq=np.argsort(ct[I],kind='stable');I=I[seq];gr,off=np.unique(ct[I],return_index=True);WM=np.zeros((len(T),len(Y)),np.int32);WM[gr]=np.maximum.reduceat(A[I]@Y.T,off,axis=0)
    oo=np.array(o,int);o=oo[(q[oo]@WM>=Y@d).all(axis=1)].tolist()
   print(g,len(o),*o,file=f);still+=len(o)
 print('three-nonunit strata remaining after integer prices',still,flush=True)
 for comm,log in [
 ([sys.executable,w/'regional_profiles.py',2000,'triple'],'profiles.log'),
 ([w/'sig_moments','six7','triple.in','M.in',1],'mom.log'),
 ([sys.executable,w/'directed_duals.py','six7','M.in','D.in',8],'duals.log'),
 ([w/'learned_moment','six7','D.in','DM.in',4],'learned.log'),
 ([w/'semigroup_parity','six7','DM.in','SP.in',8192],'synd.log'),
 ([w/'orbit_core','six7','SP.in','core.in'],'core.log'),
 ([w/'sig_moments','six7','core.in','CM.in',1],'core-m.log')]:
  t,_=go(comm,w,log);print(t.splitlines()[-1],flush=True)
 # Positive controls: generated from actual covers but with every candidate
 # of each complete type included (not singleton learning from each witness).
 go([sys.executable,w/'positive_groups.py'],w)
 for K,M in [(7,19),(8,21),(10,26)]:
  pre=f'group-positive-{K}';go([w/'sig_moments',pre,pre+'.in',pre+'-r.in',1],w);go([w/'sig_mcut',pre,pre+'-r.in',pre+'.rows',96],w)
  res,_=go([w/'sig_search_fixed',K,M,pre,pre+'-r.in',100000,pre+'.rows'],w);assert 'yes 1' in res
 print('PASS three genuine positive controls',flush=True)
 lines=(w/'CM.in').read_text().splitlines(keepends=True);orig={tuple(map(int,l.split()[:2])) for l in lines}
 def phases(lns,name):
  for j,cap in enumerate([3500,30000]):
   if not lns:break
   stem=f'{name}{j}';p=w/(stem+'.in');p.write_text(''.join(lns));go([w/'sig_mcut_cross','six7',p,w/(stem+'.rows'),500],w)
   go([sys.executable,w/'run_stratified_shards.py',7,18,'six7',p,w/(stem+'.rows'),w/(stem+'-jobs'),cap,jobs],w,stem+'.log')
   rs={}
   for f in (w/(stem+'-jobs')).glob('*.log'):
    for l in f.open():
     if ' opt ' not in l:continue
     a=l.split();key=int(a[0]),int(a[2]);assert key not in rs and a[a.index('yes')+1]=='0';rs[key]=a[a.index('closed')+1]=='1'
   assert set(rs)==kk(p);lns=[l for l in lns if not rs[tuple(map(int,l.split()[:2]))]];print(stem,'closed',sum(rs.values()),'open',len(lns),flush=True)
  return lns
 # Directly orbit-split the difficult star-plus-edge classes, before doing IP.
 hard=[l for l in lines if int(l.split()[0])==17];soft=[l for l in lines if l not in hard]
 soft=phases(soft,'base')
 if soft:hard+=soft
 if hard:
  (w/'hard.in').write_text(''.join(hard));go([w/'orbit_core','six7','hard.in','hard-core.in'],w)
  s,_=go([sys.executable,w/'split_hard7.py','hard-core.in','pieces.in'],w,'orbits.log');print('symmetry-disjoint children',len(kk(w/'pieces.in')),flush=True)
  go([w/'sig_moments','six7','pieces.in','pieces-m.in',1],w)
  open_=phases((w/'pieces-m.in').read_text().splitlines(keepends=True),'spl')
  if open_:
   (w/'OPEN.in').write_text(''.join(open_));print('NOT A PROOF: unchecked split cells',len(open_),flush=True);return 2
 print('PASS: six-cube 18/7, exactly three maximal nonunit columns impossible; integer 0, 1, 2 cases are not resolved here.',flush=True);return 0
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',required=True,type=Path);p.add_argument('--jobs',type=int,default=4);o=p.parse_args();w=o.work.resolve();w.mkdir(parents=True,exist_ok=True);sys.exit(main(w,max(1,o.jobs)))
