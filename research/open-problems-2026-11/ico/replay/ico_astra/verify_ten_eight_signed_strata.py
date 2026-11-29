"""Independent shell-free replay of ten-axis full signed finite comparison. Regenerate weak y orders bottom-up C++, not from selected graph; regenerate only necessary 3-term Pluecker signs; check literal equality of all achieved bracket sign strings, not just cardinality. Evaluate all actual 3/4-source supports from 11 signed columns in separate code. No source symmetry assumption on the physical labels."""
from ten_eight_os_atlas import *
from pathlib import Path
import tempfile,subprocess
def read(x):
 return [tuple(map(int,l.split()[1:]))for l in x.read_text().splitlines()]
def signs(raw,fin):
 ans=set()
 for l in fin.read_text().splitlines():
  i,s=map(int,l.split());b=[];j=0
  for t in raw[i]:
   if t==9:b.append(1 if s>>j&1 else -1);j+=1
   else:b.append(t)
  assert s<1<<j;ans.add(tuple(b))
 return ans
def main():
 with tempfile.TemporaryDirectory()as tmp:
  tmp=Path(tmp)
  for src,exe in [('ten_grid_independent_gen.cpp','grid'),('ten_grid_gp_sieve.cpp','gp'),('ten_grid_circuit_counts.cpp','ct')]:subprocess.run(['g++','-O2','-std=c++17',h/src,'-o',tmp/exe],check=True)
  P0={};K={}
  for da in(3,4):
   t=subprocess.run([tmp/'grid',str(da),tmp],capture_output=True,text=True,check=True);print(t.stdout.strip(),flush=True)
   for de in range(5):
    r=tmp/f'indraw_a{da}_e{de}.dat';z=tmp/f'a{da}e{de}.gps';raw=read(r)
    if da==3 and de>=2:assert set(raw)==set(read(P/f'deg3_e{de}_raw.dat'))
    v=subprocess.run([tmp/'gp',r,z],capture_output=True,check=True,text=True);W=signs(raw,z)
    if da==3 and de>=2:assert W==signs(read(P/f'deg3_e{de}_raw.dat'),P/f'deg3_e{de}_comps.dat')
    if da==4 and de<2:assert not W # independent rank-sign proof of analytical four-column bound
    P0[da,de]=len(W);K.setdefault(da,set()).update(W)
    # The raw independent template is already oriented using source signs even for A4; convert to affine unsigned before using earlier dedicated branch-0 counter if needed.
    if da==3 and de>=2:print(subprocess.run([tmp/'ct',r,z,str(de)],capture_output=True,text=True,check=True).stdout.strip(),flush=True)
  old={tuple(a[1])for a in json.load(gzip.open(P/'degree4_full_charts.gz','rt')).values()};ss=[1,1,1,-1,1,-1,1,-1,1,-1];oldSigned={tuple(v*ss[a]*ss[b]*ss[c]for v,(a,b,c)in zip(w,C3))for w in old};assert K[4]==oldSigned
  assert [P0[3,i]for i in(2,3,4)]==[2062,1912,38]and[P0[4,i]for i in range(5)]==[0,0,51,38,0];print('PASS independent exact source-completion sets and cardinalities',P0,'A4 N in {33,34}, A3 max37; conditional full-ten original 6D source stratum, not a width-12 proof.',flush=True)
if __name__=='__main__':main()
