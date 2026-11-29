from verify_eight_twodefect_union import gather,h,Counter
def check():
 B=gather();N={int(v[0]):int(v[4]) for l in(h/'eight_reduced_30.dat').open()if(v:=l.split())}
 p=(h/'original_three_defect_independent.log').read_text()
 T={int(v[0])for l in(h/'eight_axis_threedefect.dat').open()if(v:=l.split())and v[1]=='1'}
 assert len(T)==119776 and 'PASS independent mixed at-most-three-defect' in(h/'eight_axis_threedefect_independent.log').read_text()
 if 'PASS every original rank-five four-section' in p:
  print('COMPLETE genuine three-defect target audit, extra independent chart closures',len(T-B),flush=True);B|=T
 else: print('Three-defect source corpus validated separately; not yet merged, direct native orbit completion pending',flush=True)
 Q=set()
 for n in (34,35):
  rows={int(l.split()[0]) for l in(h/f'eight_native_focus{n}.dat').open()}
  for j in (0,1):
   for l in(h/f'eight_native_focus{n}_out_{j}.dat').read_text().splitlines(keepends=True):
    if not l.endswith('\n'):continue
    i,s,m,total,checked,rr=map(int,l.split());assert i in rows and N[i]==n and i%2==j and s in (0,1,2) and checked>=0 and rr>=0
    if s==0:Q.add(i)
 print('completed native face-atlas exclusions on residual shortlist',len(Q),'fresh',len(Q-B),flush=True);B|=Q
 print('PASS census',len(B),'excluded',len(N)-len(B),'unresolved',sorted(Counter(N[i]for i in N.keys()-B).items()),flush=True)
 return B
if __name__=='__main__':check()
