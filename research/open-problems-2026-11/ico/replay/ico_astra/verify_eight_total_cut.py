from verify_eight_virtual_union import run,h,Counter
def audit(out=None):
 B,R=run();N={int(t[0]):int(t[4])for l in(h/'eight_reduced_30.dat').open()if(t:=l.split())}
 for nm,ex in [('contactprofile',123945),('pairprofile',125093),('high19',125121)]:
  f='eight_axis_'+nm;K={int(t[0])for l in(h/(f+'.dat')).open()if(t:=l.split())and t[1]=='1'};assert len(K)==ex and 'PASS exact source-shore native contact budget independently'in(h/(f+'_independent.log')).read_text()
  if nm=='high19':assert 'every actual 4D intermediate inside eleven sources with >=8 true vertices in E has >=20 vertices'in(h/'original19_many_native/physical_total.log').read_text()
  print('physical exact cut',nm,'standalone',len(K),'new vs previous by true union of exclusion dictionaries',len(K-B),flush=True);B|=K
 R=set(N)-B
 if out:(h/out).write_text(' '.join(map(str,sorted(R)))+'\n')
 print('PASS full actually disjoint original eight-direction union',len(B),len(R),'by N',sorted(Counter(N[i]for i in R).items()),flush=True)
 return B,R
if __name__=='__main__':
 import sys;audit(sys.argv[1]if len(sys.argv)>1 else None)
