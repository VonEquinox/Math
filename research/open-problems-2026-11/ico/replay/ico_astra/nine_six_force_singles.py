"""Independent, unsplit source search: in a 4+2×4+1 dictionary the singleton is genuinely failed (else previous complete 42222 theorem on at least 11 other genuine marks); 4+2×3+1+1 similarly forces both singleton planes by 42221. This does not impose exactly 11 failures. Every other mark and nonfailure is optional. Benefits from new homogeneous source-side sign feasibility."""
from nine_six_pure_physical import h,L,D
import sys,subprocess,os
def prep():
 from nine_six_certificate_coverage import R
 from nine_six_simple_profile import allrows
 M={i:(z,t)for i,x,g,p,z,t in allrows()if i in R and t in ((1,1,2,2,2,4),(1,2,2,2,2,4))};out=[]
 for line in (D/'reduced.dat').open():
  q=line.split();j=int(q[0])
  if j not in M:continue
  z,t=M[j];G=[k//2 for k,s in enumerate(q[4])for _ in range(ord(s)-97)];CS=sorted(map(int,q[7:]),key=lambda x:(x.bit_count(),x));one=0
  for i,c in enumerate(CS):
   if c.bit_count()<4 and z[frozenset(G[v] for v in range(11)if c>>v&1)]==1:one|=1<<i
  assert one.bit_count()==t.count(1);out.append((j,one))
 (L/'forced_singles_needle.dat').write_text(''.join(f'{i} {m}\n'for i,m in out));s=(D/'trueSubset.cpp').read_text().replace('sz(mustNative)==11','(sz(mustNative)==1||sz(mustNative)==2)');p=D/'trueSingles.cpp';p.write_text(s);subprocess.run(['g++','-O1','-std=c++17','-I',h,p,'-o',D/'trueSingles'],check=True);print('PASS forced single orbits for',len(out),'current real remaining sources',flush=True)
def run(k,st,cap):
 s=(h/'nine_six_signed_subsets.py').read_text().replace("D/'trueSubset'","D/'trueSingles'").replace("L/'signed11_needed.dat'","L/'forced_singles_needle.dat'").replace("dst=L/f'signedRun{k}.log'","dst=L/f'singlesExact{k}.log'");env={'__file__':str(h/'nine_six_signed_subsets.py'),'__name__':'mod'};exec(s,env);env['run'](k,st,cap)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 else:run(*map(int,sys.argv[1:]))
