"""Complete exact direction and height classification, not just witness construction. Optional --full reruns both independently implemented lower searches before the independent F11 rigidity audit."""
from verify_polar_rankone_six import run,h
from pathlib import Path
import json,sys,subprocess,os
def main():
 if '--full'in sys.argv:run([sys.executable,'verify_polar_balanced15.py'])
 run(['g++','-O3','-std=c++17','polar_bipolar_skip.cpp','-o','/tmp/ico_polar_biskip']);run([sys.executable,'polar_balanced_equivariant_lines.py',11,4]);out=run([sys.executable,'polar_bipolar_equivariant_audit.py',11,4,15,3],capture_output=True,text=True).stdout;last=out.splitlines()[-1];print(last,flush=True);X=json.loads((h/'polar_bipolar_equivariant_skip_p11r4_b15.json').read_text());freq={}
 for i,m,s in X:freq[s.split()[0]]=freq.get(s.split()[0],0)+m
 assert freq=={'NONE':16095,'FOUND':10}and len(X)==307
 run([sys.executable,'polar_balanced15_directions.py']);Z=json.loads((h/'polar_balanced15_direction_info.json').read_text());assert not Z['spurious']and len(Z['good'])==111;run([sys.executable,'polar_balanced_tripartition_control.py']);run([sys.executable,'verify_polar_balanced15_factor.py'])
 for f in h.glob('polar_balanced15_???.json'):
  x=json.loads(f.read_text());E=[tuple(t)for t in x['edge_index']];assert len(set(E))==32 and all(E.count(z)==1 for z in E);A={a for a,b in E};B={b for a,b in E};assert sorted([len(A),len(B)])==[7,8]and all(sum(a==w for a,b in E)>=2 for w in A)and all(sum(b==w for a,b in E)>=2 for w in B);nodes={(0,a)for a in A}|{(1,b)for b in B};linked={min(nodes)}
  while True:
   prev=set(linked)
   for a,b in E:
    if (0,a)in linked or(1,b)in linked:linked|={(0,a),(1,b)}
   if prev==linked:break
  assert len(linked)==15
 print('PASS all ten and ONLY ten optimal projective left-height configurations, up to label permutation/scaling. Every real balanced rank-at-most-five width-fifteen decomposition picks one unordered triple/triple partition (a single H3 orbit), and every target has the fixed positive two-endpoint fill.',flush=True)
if __name__=='__main__':main()
