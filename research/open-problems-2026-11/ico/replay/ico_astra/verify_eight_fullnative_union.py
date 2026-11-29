"""Union exact individual dictionary exclusions, including source-side Pareto and 18-vertex six-on-plane physical exclusions."""
from verify_eight_three_union import run as old,h,Counter
def run(out=None):
 B,R=old();K={int(t[0]) for l in (h/'eight_axis_fullnative.dat').open() if (t:=l.split()) and t[1]=='1'}
 assert len(K)==129088 and 'PASS exact source-shore native contact budget independently' in (h/'eight_axis_fullnative_independent.log').read_text()
 print('new independent full,29,18-native per-axis source-pair cuts',len(K),'net',len(K-B),flush=True);B|=K
 N={int(t[0]):int(t[4])for l in(h/'eight_reduced_30.dat').open()if(t:=l.split())};R=set(N)-B
 if out:(h/out).write_text(' '.join(map(str,sorted(R)))+'\n')
 print('PASS complete actual eight-direction incumbent covered',len(B),'remaining',len(R),sorted(Counter(N[i]for i in R).items()),flush=True);return B,R
if __name__=='__main__':
 import sys;run(sys.argv[1]if len(sys.argv)>1 else None)
