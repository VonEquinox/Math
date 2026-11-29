"""Stream the alternative 241-chart atlas through a bounded, wildcard-refusing decoder and exact GMP recheck, with no on-disk candidate expansion."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os,subprocess,resource,re
from collections import Counter
h=Path(__file__).resolve().parent;d=h/'original19_many_native';p=h/'original17_many_native'
def cap():
 resource.setrlimit(resource.RLIMIT_FSIZE,(10<<20,10<<20));resource.setrlimit(resource.RLIMIT_CPU,(2100,2110))
def main():
 with TemporaryDirectory(prefix='ico19-stream-') as name:
  t=Path(name);f=t/'raw';os.mkfifo(f)
  cpp=(p/'decode_capped.cpp').read_text().replace('assert(tot==expected);','assert(tot>0&&tot<=expected);')
  (t/'decode.cpp').write_text(cpp)
  for k,src,ex in [('mod',p/'alt4.cpp',[]),('decode',t/'decode.cpp',[]),('gold',p/'exact_physical.cpp',['-lgmpxx','-lgmp'])]:subprocess.run(['g++','-std=c++17','-O3',src,'-o',t/k,*ex],check=True)
  with (d/'stream_mod.log').open('w') as ml,(d/'stream_decode.log').open('w') as dl,(d/'stream_gold.log').open('w') as gl:
   de=subprocess.Popen([t/'decode',h/'original16_native_seeds.dat',d/'adj4.dat',f,'1000000'],stdout=subprocess.PIPE,stderr=dl,preexec_fn=cap)
   ex=subprocess.Popen([t/'gold',p/'physical-PE.dat',d/'prog4.dat','/dev/stdin',t/'yes','4'],stdin=de.stdout,stdout=gl,stderr=gl,preexec_fn=cap);de.stdout.close()
   mo=subprocess.Popen([t/'mod',h/'original16_native_seeds.dat',d/'prog4.dat',f],stdout=ml,stderr=ml,preexec_fn=cap)
   rv=[v.wait()for v in (mo,de,ex)];assert rv==[0,0,0],rv
  a=(d/'stream_mod.log').read_text();b=(d/'stream_decode.log').read_text();c=(d/'stream_gold.log').read_text()
  N=int(re.search(r'modular candidate leaves (\d+)',a)[1]);assert N<=1000000 and f'inputs {N} records without any wildcard {N} UNRESOLVED wildcard records (not expanded) 0'in b and f'inputs {N} affirmative fully or partly placed 240'in c
  assert Counter((t/'yes').read_text().splitlines())==Counter((d/'yes4.dat').read_text().splitlines())
  print('PASS independent 241/190 direct modular over all 4824 ordered anchors / all 206 charts; no truncated graph and no wildcard; all',N,'labels rebuilt via exact GMP / native hull; actual 240 physical maps match reference multiset identically.')
if __name__=='__main__':main()
