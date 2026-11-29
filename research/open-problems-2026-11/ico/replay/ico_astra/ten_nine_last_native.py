from ten_nine_real_native import *
# Conservatively reuse any sufficient disjoint block proof or any full true status proof. Rerun hard cases using complete mode selected explicitly; completely identical signs and directions, only numerical branch budget changed.
def run(sh,nsh,cap):
 Q=summary();X=json.load(gzip.open(P/'native.gz','rt'));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];z=[x for x in X if x[0]in Q and x[1]==11];z.sort(key=lambda l:(-l[2],l[0]));f=(P/f'native_ph_1_deep{sh}.log').open('a')
 for idx,(i,h,n,T,w,g)in enumerate(z):
  if idx%nsh!=sh:continue
  assert g==[2047];m=g[0];row=[f't9p1_{i}_{m}'+T[0],*T[1:]];subprocess.run(['/tmp/ico9sixpure/fixedStatusNative10',str(cap),'8'],input='\n'.join(H+['1']+row)+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,text=True,check=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
