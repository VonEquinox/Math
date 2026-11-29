"""Bounded streaming replay; store only rare modular zero records, whose unknown targets are then exhaustively resolved over the exact physical field. Intermediate numerical states never spilled to disk."""
from verify_original19_high_native_stream import h,d,p,cap
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
import subprocess,os,re
from verify_original19_wildcards import run
def go():
 with TemporaryDirectory(prefix='ico19-streamfull-')as name:
  t=Path(name);fifo=t/'pipe';os.mkfifo(fifo);s=(p/'decode_capped.cpp').read_text().replace('assert(ac==5)','assert(ac==6);ofstream wf(av[5])').replace('expected<=1000000','expected<=2000000').replace('wild=1;continue','wild=1;M[i][j]=-2;continue').replace('if(wild){missing++;continue;}','if(wild)missing++;ostream& ow=wild?static_cast<ostream&>(wf):cout;').replace('cout<<k','ow<<k').replace('cout<<" "','ow<<" "').replace('cout<<"\\n"','ow<<"\\n"').replace('assert(tot==expected);','assert(tot>0&&tot<=expected);').replace('UNRESOLVED wildcard records (not expanded)','wildcard records exported for full exact recheck').replace('return missing!=0','return 0')
  (t/'decoder.cpp').write_text(s)
  for k,src,ex in [('mod',p/'alt4.cpp',[]),('decode',t/'decoder.cpp',[]),('gold',p/'exact_physical.cpp',['-lgmpxx','-lgmp'])]:subprocess.run(['g++','-std=c++17','-O3',src,'-o',t/k,*ex],check=True)
  with(d/'full_mod.log').open('w')as a,(d/'full_decode.log').open('w')as b,(d/'full_gold.log').open('w')as c:
   de=subprocess.Popen([t/'decode',h/'original16_native_seeds.dat',d/'adj4.dat',fifo,'2000000',d/'wildcard19.dat'],stdout=subprocess.PIPE,stderr=b,preexec_fn=cap)
   ex=subprocess.Popen([t/'gold',p/'physical-PE.dat',d/'prog4.dat','/dev/stdin',t/'yes','4'],stdin=de.stdout,stdout=c,stderr=c,preexec_fn=cap);de.stdout.close()
   mo=subprocess.Popen([t/'mod',h/'original16_native_seeds.dat',d/'prog4.dat',fifo],stdout=a,stderr=a,preexec_fn=cap)
   rv=[v.wait()for v in(mo,de,ex)];assert rv==[0,0,0],rv
  a=(d/'full_mod.log').read_text();b=(d/'full_decode.log').read_text();c=(d/'full_gold.log').read_text();N=int(re.search(r'modular candidate leaves (\d+)',a)[1]);M=int(re.search(r'without any wildcard (\d+)',b)[1]);k=int(re.search(r'full exact recheck (\d+)',b)[1]);assert N==M+k and f'inputs {M} affirmative fully or partly placed 'in c
  nk,ok=run(d/'wildcard19.dat',t/'wildyes');assert nk==k;A=Counter((t/'yes').read_text().splitlines())+Counter((t/'wildyes').read_text().splitlines());B=Counter((d/'yes4.dat').read_text().splitlines());assert A==B and sum(A.values())==240
  print('PASS complete independent full 241/190 direct signs: all 206 charts by all 4824 true root anchors; all',N,'modular leaf records,',M,'nonzero and ALL',k,'wildcards resolved over exact physical Q(phi); 240 actual maps identical as multisets to the other exhaustive proof.',flush=True)
if __name__=='__main__':go()
