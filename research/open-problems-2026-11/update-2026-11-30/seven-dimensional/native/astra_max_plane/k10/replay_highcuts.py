"""Standalone restricted k10 proof: every putative 25-cover with >=E cut
hyperplanes (defaults to 17). Treat all actual real nonunit traces inside the
full 30/60 budget: does not need any separate k10 mixed elimination. The only
nontrivial imported numerical lemma is f(5,10)>=24, proved in ../sibling/small/.
Requires C++17 and HiGHS C API, or the HiGHS library in CasADi."""
import argparse,json,collections,itertools,os,shutil,sys,tempfile,struct,subprocess,importlib.util
from pathlib import Path
p=Path(__file__).resolve().parent;cp=p.parents[1]/'astra_cube6/small8proof'
def run(cmd,t,out=None):
 z=subprocess.run(list(map(str,cmd)),cwd=t,check=True,text=True,capture_output=True)
 if out:(t/out).write_text(z.stdout)
 return z.stdout,z.stderr
def main(t,E,limit):
 if any(t.iterdir()):raise RuntimeError('Use a fresh empty directory')
 inc=os.getenv('HIGHS_INCLUDE_DIR');lib=os.getenv('HIGHS_LIB_DIR')
 if not inc:
  sp=importlib.util.find_spec('casadi')
  if sp:
   lib=sp.submodule_search_locations[0];inc=str(Path(lib)/'include/highs')
  else:inc=next((str(x) for x in [Path('/usr/include/highs'),Path('/usr/local/include/highs')] if (x/'interfaces/highs_c_api.h').exists()),None)
 if not inc:raise RuntimeError('HiGHS include directory required')
 flags=[os.getenv('CXX','c++'),'-std=c++17','-O3'];more=['-I'+inc]+(['-L'+lib,'-Wl,-rpath,'+lib] if lib else [])+['-lhighs']
 for name in ['enumerate_maximal','catalog','graph6all','sig_moments','sig_mcut_cross','sig_search_cut','graph_spectra','graph_hotdual']:
  src=(p if name.startswith('graph_') else cp)/(name+'.cpp')
  run(flags+[src,'-o',t/name]+(more if name in ['sig_search_cut','graph_hotdual'] else []),t)
 s,er=run([t/'enumerate_maximal',6],t);assert 'traces=223559' in er
 D={};V=[x for x in range(1,128) if x.bit_count()<=3]
 for l in s.splitlines():
  dn,*a,w0=map(int,l.split());a=tuple(sorted(a+[2*dn-sum(a)]));D[dn,a]=sum((10,2,1)[x.bit_count()-1] for x in V if sum(v for k,v in enumerate(a) if x>>k&1)==dn)
 assert len(D)==243
 (t/'classes.txt').write_text(''.join(' '.join(map(str,(d,w,*a)))+'\n' for (d,a),w in sorted(D.items(),key=lambda z:(-z[1],z[0]))))
 print(run([t/'catalog'],t)[0].strip(),flush=True)
 print(run([t/'graph6all',10,25,24,'.','six10'],t)[0].strip(),flush=True)
 # No LP column prefilter: start directly with the catalogue and contraction counts.
 gs={};ng=0
 with (t/'six10.cols').open('rb') as inp,(t/'coarse.in').open('w') as out:
  for l in (t/'six10.graphs').read_text().splitlines():
   g,ma,e,orb,n,*d=map(int,l.split());ids=struct.unpack('<'+'i'*n,inp.read(4*n));gs[g]=e
   if e>=E:print(g,n,*ids,file=out);ng+=1
  assert not inp.read(1)
 print('cut graphs after size/projection filters with >=',E,'edges:',ng,flush=True)
 shutil.copy(cp/'sig6.py',t/'sig6.py');run([sys.executable,'sig6.py',10,25],t)
 x=json.loads((t/'sig6-10.json').read_text());opts=x['options'];types=x['types']
 with (t/'typeops').open('w') as f:
  print(len(types),file=f)
  for a in types:print(*a,file=f)
  print(sum(map(len,opts.values())),file=f)
  for e,z in opts.items():
   for j,a in enumerate(z):y=[v for k,b in enumerate(a) if b for v in [k,b]];print(e,j,len(y)//2,*y,file=f)
 print(run([t/'graph_spectra','.',t/'typeops',t/'all-pair',3],t)[0].strip(),flush=True)
 print(run([t/'graph_hotdual','.',t/'typeops',t/'all-pair',t/'hot',3,0,1],t)[0].strip(),flush=True)
 print(run([t/'sig_moments','six10','hot.in','mom.in',1],t)[0].strip(),flush=True)
 print(run([t/'sig_mcut_cross','six10','mom.in','mom.rows',32],t)[0].strip(),flush=True)
 s,_=run([t/'sig_search_cut',10,25,'six10','mom.in',limit,'mom.rows'],t,'dfs.log')
 print(s.splitlines()[-1],flush=True);assert 'WITNESS' not in s and not any(' closed 0 ' in l for l in s.splitlines()),'not a completed elimination; inspect dfs.log'
 print('ALL candidate real planes and allowed type profiles were included; no 25-plane cover with at least',E,'cuts.',flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--work',type=Path);a.add_argument('--edges',type=int,default=17);a.add_argument('--nodes',type=int,default=12000);args=a.parse_args();t=(args.work or Path(tempfile.mkdtemp(prefix='k10-high-cuts-'))).resolve();t.mkdir(parents=True,exist_ok=True);main(t,args.edges,args.nodes)
