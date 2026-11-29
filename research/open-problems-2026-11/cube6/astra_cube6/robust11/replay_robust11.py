"""Complete robust11 replay in a new directory; only the maximal-sheet catalogue is a proof dependency.
--regenerate-catalog checks it from bare coordinates as part of the project geometry proof.
--audit-existing only authenticates completed output counts; does not redo the search.
"""
from pathlib import Path
import argparse,subprocess as sp,tempfile,re,sys,itertools,collections
P=Path(__file__).resolve().parent;C=P.parent
TOTAL=[56177340,365683275,61907580,105289435,16114956,5237160,1035]
END=[10,449,32,329,0,9,0]
def run(args,log=None):
 out=sp.run(list(map(str,args)),text=True,stdout=sp.PIPE,check=True).stdout
 if log is not None:Path(log).write_text(out)
 return out
def comp(src,dest,*defs):run(['c++','-std=c++17','-O3',*defs,P/src,'-o',dest])
def checkrow(up,low,alt,b,filename):
 assert f'all-labelled signed upper residues {TOTAL[b]} 'in up and f' surviving upper systems {END[b]}' in up
 n=END[b];assert len(Path(filename).read_text().splitlines())==n
 assert all(len(s.split())==58 for s in Path(filename).read_text().splitlines())
 assert re.search(rf'TOTAL {n} \d+ 0 0 0 0\b',low),(b,low)
 assert re.search(rf'INDEPENDENT {n} nodes \d+ quartic-completions 0 parity-survivors 0',alt),(b,alt)
 print('strictly CLOSED B=',b,'labelled configurations',TOTAL[b],'complete upper cases',n,flush=True)
def three():
 U=[(i,j)for i,j in itertools.combinations(range(7),2)if (i,j)!=(0,1)];RR=[]
 for i,j in U:
  b=[1]*7;b[i]=b[j]=0;RR.append(b)
 for i,j in[(0,1),(1,0),(2,3),(3,4),(4,5),(5,6),(6,2)]:
  b=[0]*7;b[i]=1;b[j]=4;RR.append(b)
 Y={s:sum(sum((1-a[k])*x[k]for k in range(6))==1 for a in RR)for x in itertools.product((0,1),repeat=6)for s in[sum(v<<k for k,v in enumerate(x))]}
 assert len(RR)==27 and collections.Counter(Y.values())=={0:1,10:3,11:40,12:20} and {s for s in Y if Y[s]==10}=={1,2,3}
 print('3-shortfall upper verified in all original 64 coordinates.')
def audit():
 for b in range(7):
  q='color-b'+str(b)if b<=1 else 'quartic-b'+str(b);u=(P/(q+'-summary.log')).read_text();f=P/(q+'-lower.in');a=(P/(q+'-independent.log'if b<=1 else q+'-low.log')).read_text()
  l=(P/(q+'-low.log' if b<=1 else 'b'+str(b)+'-low.log')).read_text();checkrow(u,l,a,b,f)
 for p,n in [('single0',64),('single1',199)]:
  assert ('ALL upper target/marker orbits '+str(n))in(P/(p+'-upper.log')).read_text() and not(P/(p+'-lower.in')).stat().st_size
 assert '279957 quartic nonnegative integral 0'in(P/'direct-signed.log').read_text()and'233280 quartic nonnegative integral 0'in(P/'direct-signed.log').read_text()
 assert 'PASS 27 true planes exact' in(P/'planted-checked.log').read_text()
 three();print('PASS existing signed cases and audit, no new main enumeration.')
def full(t):
 root=Path(t);stem=lambda n:root/n
 for cmd in ('check_heavy.py',):print(run([sys.executable,'-B',P/cmd]).strip(),flush=True)
 print(run([sys.executable,'-B',C/'verify_walsh.py']).strip(),flush=True);print(run([sys.executable,'-B',C/'verify.py',C/'cover-11-28-cyclic.json']).strip(),flush=True)
 for nm in ['count_budget','single_relax','direct_signed','singleton_high','planted_signed']:comp(nm+'.cpp',stem(nm))
 comp('singleton_budget.cpp',stem('upper'),'-DQUARTIC_HIGH');comp('singleton_budget.cpp',stem('color'),'-DQUARTIC_HIGH','-DCOLORED_AUG')
 comp('../lower_exact.cpp',stem('low'));comp('../lower_relax_independent.cpp',stem('alt'))
 a=run([stem('count_budget')],stem('group.log'));assert [int(x)for x in re.findall(r' 5-planes (\d+) by',a)]==TOTAL
 for i,n,raw in [(1,3,78771),(2,1,738507)]:
  x=run([stem('single_relax'),i]);assert f'{raw} using modulo ten {n} complete sixth upper lift {n}'in x
 x=run([stem('direct_signed')]);assert '279957 quartic nonnegative integral 0'in x and'233280 quartic nonnegative integral 0'in x
 for i,n in [(0,64),(1,199)]:
  p=stem('s'+str(i));x=run([stem('singleton_high'),p,i]);assert f'ALL upper target/marker orbits {n}'in x and Path(str(p)+'-lower.in').stat().st_size==0
 p=stem('plant');run([stem('planted_signed'),P/'planted-27.txt',p]);r=run([stem('low'),str(p)+'-lower.in'],stem('plant-low.log'));assert 'SAT 'in r
 assert 'PASS 27 true planes exact' in run([sys.executable,'-B',P/'recover_witness.py',p,stem('plant-low.log'),P/'planted-27.txt'])
 for b in (6,5,4,3,2,0,1):
  p=stem('budget'+str(b));u=run([stem('color' if b<=1 else 'upper'),b,p],str(p)+'-upper.log');names=str(p)+'-lower.in';l=run([stem('low'),names],str(p)+'-low.log');a=run([stem('alt'),names],str(p)+'-independent.log');checkrow(u,l,a,b,names)
 three();print('PASS all 63 choices of the weakened vertex: 27 impossible and 28 feasible; sharp total deficit is between two and three.')
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--audit-existing',action='store_true');ap.add_argument('--regenerate-catalog',action='store_true');ap.add_argument('--output');args=ap.parse_args()
 if args.regenerate_catalog:sp.run([sys.executable,'-B',C/'ten/replay_ten_all.py','--stage','geometry'],check=True)
 if args.audit_existing:audit()
 elif args.output:
  out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False);full(out)
 else:
  with tempfile.TemporaryDirectory()as d:full(d)
