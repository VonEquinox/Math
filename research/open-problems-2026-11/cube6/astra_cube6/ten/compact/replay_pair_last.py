"""One-click all finite 8/9-cut terminal replay, plus optional separately labelled partial 10-cut experiment."""
from pathlib import Path
import argparse,subprocess,tempfile,os,sys
P=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--pilot10',action='store_true');p.add_argument('--compiled',action='store_true');a=p.parse_args();raw=Path(os.environ.get('CUBE6_NONEDGE',P.parent/'check-final-full-20261128/rawsmall/nonedge.bin')).resolve()
with tempfile.TemporaryDirectory()as td:
 tmp=Path(td);q=P/'high_pair'if a.compiled else tmp/'high_pair'
 if not a.compiled:subprocess.run(['c++','-O3','-std=c++17',str(P/'high_pair.cpp'),'-o',str(q)],check=True)
 for k,g,d,n in [(8,106,147,7026),(9,7407,20309,278677)]+([(10,116786,285038,5079545)]if a.pilot10 else []):
  path=P.parent/(f'short_sparse/s{k}.in'if k<10 else 'e10-narrow.in');s=subprocess.run([q,str(k),raw,path,'0'],capture_output=True,text=True,check=True).stdout;assert s==f'TOTAL roots {g} degrees {d} permitted 0 all partial pair nodes {n} complete 0 after mod degree 0 3-lifts 0 4-moments 0 truncated input records {int(k==10)}\n';print(s.strip(),flush=True)
 print('PASS: exact whole 8/9 terminal; 10 is partial only.'if a.pilot10 else 'PASS: exact whole 8/9 terminal.')
