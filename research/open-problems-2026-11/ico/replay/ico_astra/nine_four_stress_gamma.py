from nine_four_split_gamma import *
def go(sh,mod,cap,rev=1):
 h0=h/'nine_four_gamma';fd=h0/'gamma10_dd_certificates';fd.mkdir(parents=True,exist_ok=True);W.here=h0;stats=Counter()
 for i,line in enumerate((h/'nine_four_triple_stress_tens.dat').open()):
  if i%mod!=sh:continue
  d=list(map(int,line.split()));k='_'.join(map(str,d));f=fd/(k+'.json');ext=h/'gamma10_dd_certificates'/(k+'.json');Y,n,m=catalog(d,'/tmp/ico_gam_dd_rank' if rev else'/tmp/ico_gam_dd');p=f if f.exists()else ext
  if p.exists():
   dat=json.loads(p.read_text());w=[(j,Q(z))for j,z in dat['w']];q=audit(Y,w);assert n==dat['rays'] and len(Y)==dat['rects'] and str(q)==dat['q']
  else:
   w=weights(d,Y);q=audit(Y,w);dat=dict(w=[(j,str(x))for j,x in w],q=str(q),rays=n,rects=len(Y))
  if not f.exists():f.write_text(json.dumps(dat,separators=(',',':'))+'\n')
  print('LP',i,k,q,flush=True)
  res='BOUND' if q>11 else (W.go(10,d,cap,rank=bool(rev)) if q>10 else'LOW');print('RES',i,k,res,flush=True);stats[res]+=1
 print('PASS all stress-consistent directed group split exact tree/capacity shard',sh,mod,cap,rev,dict(stats),flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
