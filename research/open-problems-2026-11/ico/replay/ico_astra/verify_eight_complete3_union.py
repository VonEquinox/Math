from verify_eight_fullnative_union import run as old,h,Counter
def run(out=None):
 B,R=old();K={int(t[0])for l in(h/'eight_axis_complete3.dat').open()if(t:=l.split())and t[1]=='1'};assert len(K)==129840 and 'PASS exact source-shore native contact budget independently'in(h/'eight_axis_complete3.log').read_text() and 'PASS independent two-prime'in(h/'three_source_nearfull_independent.log').read_text();print('complete3 independent net',len(K-B));B|=K;N={int(t[0]):int(t[4])for l in(h/'eight_reduced_30.dat').open()if(t:=l.split())};R=set(N)-B
 if out:(h/out).write_text(' '.join(map(str,sorted(R)))+'\n')
 print('PASS actually deduplicated cutoff',len(B),len(R), sorted(Counter(N[i]for i in R).items()),flush=True);return B,R
if __name__=='__main__':
 import sys;run(sys.argv[1]if len(sys.argv)>1 else None)
