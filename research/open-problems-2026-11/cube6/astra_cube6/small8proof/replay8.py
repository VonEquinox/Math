"""From-scratch search of f(6,8): no stored catalogue, claim or numerical status
is accepted as an impossibility. Requires Python/NumPy/SciPy and a C++17
compiler with HiGHS C API (system install, or the library bundled by CasADi).
Any cutoffs leave an explicitly named open list; no timeout counts as proof.
An optional --work directory retains reconstructible intermediates.
"""
import argparse,os,sys,tempfile,subprocess,shutil,json,collections,itertools,time
from pathlib import Path
p=Path(__file__).resolve().parent
def execute(cmd,wd,env=None,output=None):
 print(' '.join(map(str,cmd[:4])),flush=True)
 z=subprocess.run(list(map(str,cmd)),cwd=wd,env=env,check=True,text=True,capture_output=True)
 if output is not None:Path(output).write_text(z.stdout)
 return z.stdout,z.stderr
def checklab(fn):
 c=json.loads(fn.read_text());n=sum(c.values());K=int(fn.name.split('-')[1]);V=[]
 for s in range(64):V.append(sum(z for b,z in c.items() if sum(1-int(b[i]) for i in range(6) if s>>i&1)==1))
 assert V[0]==0 and min(V[1:])>=K;return dict(Counter(V[1:]))
Counter=collections.Counter
def main(t):
 if any(t.iterdir()):raise RuntimeError('fresh empty work directory required (never silently trust a cache)')
 scripts=['six_lp_first.py','filter_sig6.py','sig6.py','positive_groups.py','split_K25.py']
 for s in scripts+['upper-7-19-weight1.json','upper-8-21-weight1.json','upper-10-26-weight1.json']:shutil.copy(p/s,t/s)
 cpp=os.environ.get('CXX','c++');flags=[cpp,'-std=c++17','-O3']
 inc=os.environ.get('HIGHS_INCLUDE_DIR');lib=os.environ.get('HIGHS_LIB_DIR')
 if not inc:
  try:import importlib.util;cas=importlib.util.find_spec('casadi').submodule_search_locations[0];inc=str(Path(cas)/'include/highs');lib=cas
  except (AttributeError,TypeError):
   inc=next((str(x) for x in [Path('/usr/include/highs'),Path('/usr/local/include/highs')] if (x/'interfaces/highs_c_api.h').exists()),None)
 if not inc:raise RuntimeError('set HIGHS_INCLUDE_DIR and optionally HIGHS_LIB_DIR')
 more=['-I'+inc]+(['-L'+lib,'-Wl,-rpath,'+lib] if lib else [])+['-lhighs']
 for name in ['enumerate_maximal','catalog','graph6all','six_exact_lp','sig_moments','sig_mcut','sig_mcut_cross','sig_search_cut']:
  execute(flags+[p/(name+'.cpp'),'-o',t/name]+(more if name in {'six_exact_lp','sig_search_cut'} else []),t)
 src,err=execute([t/'enumerate_maximal',6],t);assert 'traces=223559' in err
 classes={}
 for ln in src.splitlines():
  d,*a,old=map(int,ln.split());a=tuple(sorted(a+[2*d-sum(a)]));se=[sum(a[i] for i in range(7) if z>>i&1)==d for z in range(128)]
  w=sum((10,2,1)[z.bit_count()-1] for z in range(1,128) if z.bit_count()<=3 and se[z]);classes[d,a]=w
 assert len(classes)==243
 # Ordering of noncuts only matters within this fresh, coherent run.
 (t/'classes.txt').write_text(''.join(' '.join(map(str,[d,w,*a]))+'\n' for (d,a),w in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1]))))
 s,_=execute([t/'catalog'],t);assert '223538' in s;print(s,end='')
 s,_=execute([t/'graph6all',8,20,19,t,t/'six8'],t);assert 'retained 681' in s;print(s,end='')
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 for mode in [0,1]:execute([sys.executable,t/'six_lp_first.py',8,mode],t,env,t/f'weights{mode}.log')
 import numpy as np
 root=[(int(x.stem[1:]),np.load(x)) for x in (t/'six8-col1').glob('g*.npy')];assert len(root)==681;root.sort(key=lambda v:(len(v[1]),v[0]))
 (t/'stage1.in').write_text(''.join(' '.join(map(str,[g,len(x),*x]))+'\n' for g,x in root))
 s,_=execute([t/'six_exact_lp',8,20,600,1,'six8','stage1.in'],t,env,t/'coarse.log')
 if 'WITNESS' in s:raise RuntimeError('unexpected possible witness; check directly before interpretation')
 s0=[x.split() for x in s.splitlines() if ' cert ' in x];assert len(s0)==681 and {int(x[0]) for x in s0}==set(range(681))
 coarse={int(x[0]) for x in s0 if x[4]=='1'};print('whole graph certificates',len(coarse),'uncut',681-len(coarse),flush=True)
 execute([sys.executable,t/'sig6.py',8,20],t,env,t/'types.log')
 execute([sys.executable,t/'filter_sig6.py',8,1,t/'coarse.log'],t,env,t/'typeweights.log')
 data=list((t/'six8-sig1').glob('g*.txt'));assert {int(x.stem[1:]) for x in data}==set(range(681))-coarse
 strs=[]
 for f in data:
  for l in f.open():
   a=list(map(int,l.split()));n=a[2];assert len(a)==3+3*n+sum(a[5:3+3*n:3]);strs.append((sum(a[5:3+3*n:3]),int(a[0]),int(a[1]),l))
 strs.sort();(t/'stage2.in').write_text(''.join(v[3] for v in strs))
 s,_=execute([t/'sig_moments','six8','stage2.in','t2a.in',0],t);print(s,end='')
 inp='t2a.in'
 for j in range(12):
  ou=f't2b{j}.in';s,_=execute([t/'sig_moments','six8',inp,ou,1],t);print(s,end='')
  if (t/inp).read_bytes()==(t/ou).read_bytes():inp=ou;break
  inp=ou
 # Independently verify positive control programs use the full type families,
 # not only the positive witness itself. Run K=8 here; all three witnesses were
 # previously checked by direct original-coordinate evaluation.
 execute([sys.executable,t/'positive_groups.py'],t,env)
 for K,M in [(7,19),(8,21),(10,26)]:
  pre=f'group-positive-{K}';execute([t/'sig_moments',pre,pre+'.in',pre+'-r.in',1],t)
  execute([t/'sig_mcut',pre,pre+'-r.in',pre+'.rows',96],t)
  ss,_=execute([t/'sig_search_cut',K,M,pre,pre+'-r.in',100000,pre+'.rows'],t)
  assert 'yes 1' in ss;checklab(t/f'upper-{K}-{M}-weight1.json')
 print('PASS positive controls',flush=True)
 todo=(t/inp).read_text().splitlines(keepends=True);total=len(todo)
 # The two difficult K(2,5) strata are partitioned by stabilizers of the actual plane multiset, not by demanding an invariant optimum.
 # Each signed moment filter is an additional necessary condition; no-orbit-missing checks also work when no child passes.
 graph_masks=[int(l.split()[1]) for l in (t/'six8.graphs').open()]
 E=list(itertools.combinations(range(7),2))
 def isK25(i):
  mask=graph_masks[i]
  deg=[sum((mask>>j)&1 for j,e in enumerate(E) if a in e) for a in range(7)]
  return sorted(deg)==[2,2,2,2,2,5,5] and not any(deg[a]==5 and deg[b]==5 for j,(a,b) in enumerate(E) if (mask>>j)&1)
 split=[];other=[]
 for line in todo:
  g,o,*_=map(int,line.split());(split if isK25(g) and o in (12,29) else other).append(line)
 if split:
  (t/'orbits.in').write_text(''.join(split));s,_=execute([sys.executable,t/'split_K25.py','orbits.in','suborbits.in'],t,env);print(s,end='')
  s,_=execute([t/'sig_moments','six8','suborbits.in','suborbits-m.in',1],t);print(s,end='')
  execute([t/'sig_mcut_cross','six8','suborbits-m.in','suborbits.rows',400],t)
  s,_=execute([t/'sig_search_cut',8,20,'six8','suborbits-m.in',250000,'suborbits.rows'],t,env,t/'split.log')
  cells=[q.split() for q in s.splitlines() if ' opt ' in q];ex=[tuple(map(int,ln.split()[:2])) for ln in (t/'suborbits-m.in').open()]
  got=[(int(q[0]),int(q[2])) for q in cells];assert ex==got and all(q[q.index('yes')+1]=='0' for q in cells)
  if all(q[q.index('closed')+1]=='1' for q in cells):todo=other
  print('stabilizer cases closed',sum(q[q.index('closed')+1]=='1' for q in cells),'of',len(cells),flush=True)
 for stage,(tool,cap,nrows) in enumerate([('sig_mcut',1200,96),('sig_mcut_cross',5000,400),('sig_mcut_cross',30000,600),('sig_mcut_cross',250000,600)]):
  if not todo:break
  ifn=f'step-{stage}.in';rows=f'step-{stage}.rows';(t/ifn).write_text(''.join(todo))
  execute([t/tool,'six8',ifn,rows,nrows],t)
  s,_=execute([t/'sig_search_cut',8,20,'six8',ifn,cap,rows],t,env,t/f'proof-{stage}.log')
  if 'yes 1' in s or 'WITNESS' in s:raise RuntimeError('unexpected possible witness; check directly before interpretation')
  records=[l.split() for l in s.splitlines() if ' opt ' in l];assert len(records)==len(todo)
  nx=[]
  for ln,r in zip(todo,records):
   g,o,*_=map(int,ln.split());assert int(r[0])==g and int(r[2])==o
   if r[r.index('closed')+1]!='1':nx.append(ln)
  print('stage',stage,'closed',len(todo)-len(nx),'unresolved',len(nx),flush=True);todo=nx
 if todo:
  (t/'OPEN.in').write_text(''.join(todo));print('NOT A PROOF: remaining profile count',len(todo));return 2
 print('PASS: all 681 cut-graph orbits eliminated, all',total,'moment-admissible profiles replayed, f(6,8)=21');return 0
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path);op=ap.parse_args()
 if op.work:
  t=op.work.resolve();t.mkdir(parents=True,exist_ok=True);sys.exit(main(t))
 with tempfile.TemporaryDirectory(prefix='cube8-independent-') as w:sys.exit(main(Path(w)))
