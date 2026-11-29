"""Compact triangular row-deletion rank>=11 dossier. Default checks ledger and rebuilds fresh independently all 31-point/8 exact cap possibilities; --full regenerates all new small and high-projective chart inputs and two independent signed-multiplicity nine-direction passes in tmpfs. External previous higher-level proofs have dedicated verifiers named in the note."""
from pathlib import Path
from collections import Counter
from ast import literal_eval
import subprocess,os,sys,re
h=Path(__file__).resolve().parent;D=h/'puncture10';O=Path('/tmp/ico_punc9');O.mkdir(exist_ok=True);E=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(f,*a):
 p=subprocess.run([sys.executable,h/f,*map(str,a)],check=True,env=E,stdout=subprocess.PIPE,text=True);return p.stdout
def word(s,needle):
 m=re.search(needle,s);assert m,(needle,s[-150:]);return int(m.group(1))
def main():
 deep='--full'in sys.argv
 if deep:
  print(run('verify_facet_puncture_rank_pair.py').splitlines()[-1],flush=True);print(run('facet_puncture_cap.py'),flush=True);run('facet_puncture_low_dirs.py');print(run('facet_puncture_nine.py','prep').splitlines()[-1],flush=True)
 mx=[]
 for m in range(3,9):
  s=run('facet_puncture_low_dirs.py',m,8)if deep else(D/f'facet_low{m}_8.log').read_text();assert word(s,r'potential N>=31 (\d+)')==0;mx.append(word(s,r'max N (\d+)'))
 assert mx==[0,0,0,28,28,29];print('PASS triangular puncture, 3–8 source directions, no >=31; maximal N after necessary cuts',mx,flush=True)
 ca=[]
 for k in range(8):
  s=run('facet_puncture_nine.py',k)if deep else(D/f'facet9_x{k}.log').read_text();assert word(s,r'cases reaching 31 (\d+)')==0;ca.append(word(s,r'max total source vertices \(no fake zero\) (\d+)'))
 s=run('facet_puncture_nine.py','54')if deep else(D/'facet9_disjoint54.log').read_text();assert word(s,r'cases reaching 31 (\d+)')==0 and word(s,r'max total source vertices \(no fake zero\) (\d+)')==28
 for k in(0,1):
  s=run('facet_puncture_nine_independent.py',k)if deep else(D/f'facet9_ind{k}.log').read_text();R=[(word(l,r'charts (\d+)'),word(l,r'potential N>=31 (\d+)'))for l in s.splitlines()if l.startswith('PASS m=9')];assert all(v==0 for _,v in R) and R[0][0]==80816 and R[1][0]==[228827,228826][k] and R[2][0]==[1,0][k],R
 assert max(ca)==30;print('PASS nine directions, 161632+457653=619285 raw intersection charts + disjoint-rich 5+4; both independent direct-multiplicity and repeated-slot-from-base algorithms exclude every signed input; maximum 30 in native-intersecting, 28 in disjoint.',flush=True)
 if deep:
  print(run('facet_ten_simple_perturb.py').splitlines()[0],flush=True)
  for k in(1,2,3):print(run('facet_puncture_543.py',k).splitlines()[-1],flush=True)
 print(run('facet_puncture_shape_collect.py').split('by actual type')[0],flush=True)
 cs=(D/'facet10_reduced108.dat').read_text().splitlines();assert len(cs)==108;raw=(D/'facet10_simple_provenance.dat').read_text().splitlines();assert len(raw)==310 and {int(l.split()[-1])for l in raw}==set(range(108));A=set();Y=Counter()
 for k in range(4):
  for l in(D/f'facet10_native_{k}.log').read_text().splitlines():
   i=int(l.split()[1]);assert i%4==k and i not in A and l.endswith('SAT []');A.add(i);Y+=Counter(literal_eval(l[l.index('{'):l.index('}')+1]))
 assert A==set(range(108))and Y=={'STAR_NO':411,'HALL_NO':453};print('PASS direct legal cap sides and source-target flag matching',dict(Y),'of 108 x 8 cases; no SAT solver or timeout used.',flush=True)
 count=0
 for k in range(2):
  s=run('facet_puncture_reverse_flags.py',k,2);assert 'dictionaries 54 side strata 8 open 0' in s;print(s.strip(),flush=True);count+=54
 assert count==108;print('PASS deleting ANY original triangular facet row leaves nonnegative rank at least 11; each of 20 original triangles covered by actual data transitivity; pentagonal deletion or full rank=12 NOT claimed.',flush=True)
if __name__=='__main__':main()
