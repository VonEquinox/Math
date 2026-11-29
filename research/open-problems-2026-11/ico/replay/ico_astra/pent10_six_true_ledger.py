"""Coverage ACCOUNTING for the remaining exact true-six stratum. Rebuild the complete stabilizer quotient of C(25,6), and union physical-one-stress certificates and strict height-cone capacity. A quota certificate for an allowed superset holds on every contained true subset; singleton true stress NOT propagated to unrelated sub/supersets. --ind only credits independently ray-recomputed quota receipts plus exact physical stress."""
from pent10_global_protected_report import *
from pent10_true_six_global_stress import W0
def main(only):
 D=[tuple(map(int,l.split()))for l in(R/'n6.dat').open()];I={}
 for i,d in enumerate(D):
  for g in g0:I[tuple(sorted(g[t]for t in d))]=i
 assert len(D)==17875 and len(I)==177100
 A={i for i,d in enumerate(D)if len(W0&set(d))==1};assert len(A)==3003;Q=set();units=0;R0=O/'six_replay';verified={l.split()[1] for f in R0.glob('verified*.log')for l in f.open()if l.startswith('VERIFIED ')}
 for p in [O/'gamma_pentline',O/'gamma_pentsup',O/'gamma_cover',O/'gamma_protected6',O/'gamma_game',O/'numeric']:
  for f in p.glob('*.json'):
   if f.stem.startswith(('binary_','joint_')):continue
   key=p.name+'/'+f.stem
   if only and key not in verified:continue
   d=tuple(map(int,f.stem.split('_')))
   if len(d)<6:continue
   try:q=Fraction(json.loads(f.read_text())['q'])
   except Exception:continue
   if q>10:Q.update(I[t]for t in combinations(d,6));units+=1
 for f in R.glob('result_n6_*of*.log'):
  for l in f.open():
   t=l.split()
   if t and t[0]=='COVER':
    if only and 'template/'+t[1]not in verified:continue
    assert int(t[3])>10*int(t[4]);Q.add(int(t[1]));units+=1
 print('PASS','independent receipts only'if only else'primary exact native certificates','true six orbit universe',len(D),'two method sizes: native actual stress',len(A),'cone capacity',len(Q),'deduplicated total',len(A|Q),'remaining',len(D)-len(A|Q),'weak-capacity unknown types by ten-stress support count',dict(sorted(__import__('collections').Counter(len(set(d)&W0)for i,d in enumerate(D)if i not in A|Q).items())),'verified capacity files/instances',units,flush=True)
if __name__=='__main__':main('--ind'in sys.argv)
