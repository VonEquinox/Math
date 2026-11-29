"""Complete ledger for the ORIGINAL six-dimensional eleven-source nine-direction branch with precisely seven collinear geometric triples. Also independently checks the final selected 11-source family by regenerating all actual retained 30-source trace subsets and their forbidden native stars. No 3+dimensional global extension lower bound purported."""
from pathlib import Path
import sys,subprocess,contextlib,io,re,tempfile
from math import comb
h=Path(__file__).resolve().parent;D=h/'nine_seven';sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
def go():
 from nine_seven_physical import tally
 for k,c in[(4,4907),(7,3633)]:
  v=io.StringIO()
  with contextlib.redirect_stdout(v):tally(k)
  assert f'total {c} 'in v.getvalue()and 'remaining 0 including mixed-double 0'in v.getvalue();print(v.getvalue().strip(),flush=True)
 src=D/'real_7last_at33.dat';W={int(t[0]):t for l in src.open()if(t:=l.split())};assert len(W)==11 and all(t[5:7]==['33','13']for t in W.values());q=comb(20,3)+13*comb(20,2)+comb(13,2)*20;assert q==5170
 tally0={}
 for k in range(2):
  l=(D/f'star7_last33_{k}.log').read_text();assert 'PASS original true 3.5.3.5' in l and 'OPEN_MASK' not in l
  for v in l.splitlines():
   t=v.split()
   if t and t[0]=='finished':
    i=int(t[1]);assert i not in tally0 and i%2==k and int(t[3])==33 and int(t[7])==q and t[-2:]==['0','NONE'];tally0[i]=1
 assert set(tally0)==set(W)
 if '--fresh'in sys.argv:
  with tempfile.TemporaryDirectory()as d:
   exe=Path(d)/'s';subprocess.run(['g++','-std=c++17','-O2',h/'original_real_facet_stars.cpp','-o',exe],check=True)
   for i in range(2):
    p=subprocess.run([exe,src,'2',str(i),'33','33','x'],capture_output=True,text=True,check=True);assert p.stdout==(D/f'star7_last33_{i}.log').read_text()
 print('PASS original last eleven signed models (N,h)=(33,13), all',len(W)*q,'native trace choices, no simultaneous physical .3.5.3.5. stars. With the prior <=6 closure, exactly nine true original-shore quotient directions need >=8 geometric collinear triples; not an exclusion of all nine directions.',flush=True)
if __name__=='__main__':go()
