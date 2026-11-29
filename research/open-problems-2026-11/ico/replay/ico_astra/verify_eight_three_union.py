from verify_eight_total_cut import audit,h,Counter
def run(out=None):
 B,R=audit();K={int(t[0])for l in(h/'eight_axis_threecut.dat').open()if(t:=l.split())and t[1]=='1'};assert len(K)==126385 and 'PASS exact source-shore native contact budget independently'in(h/'eight_axis_threecut_independent.log').read_text() and 'states with >10 raw candidate edges 16 no 12-column 25-contact state'in(h/'three_source_independent.log').read_text()
 print('three-shore exact global cuts',len(K),'net additional',len(K-B),flush=True);B|=K;N={int(t[0]):int(t[4])for l in(h/'eight_reduced_30.dat').open()if(t:=l.split())};R=set(N)-B
 if out:(h/out).write_text(' '.join(map(str,sorted(R)))+'\n')
 print('PASS all physically certified eight-direction necessary cuts',len(B),'excluded',len(R),'remaining',sorted(Counter(N[i]for i in R).items()),flush=True);return B,R
if __name__=='__main__':
 import sys;run(sys.argv[1]if len(sys.argv)>1 else None)
