from nine_eight_physical_front import *
T=h/'nine_true_top';need=set(json.load((T/'pending40_final.json').open()));X=json.load(gzip.open(T/'exact_marks_n40.gz','rt'));z={i:{a[0]for a in X[str(i)]}for i in need}
for p in T.glob('exactmarks_n40_*.log'):
 for l in p.open():
  x=l.split()
  if x and x[-1]=='NONE':
   a,i,m=x[0].split('_');i,m=int(i),int(m)
   if i in z:z[i].discard(m)
j,n=map(int,sys.argv[1:3]);H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])]
with(T/f'exactmarks_n40_final{j}.log').open('a')as f:
 for a,i in enumerate(sorted(need)):
  if a%n!=j:continue
  for m,*r in X[str(i)]:
   if m in z[i]:subprocess.run(['/tmp/ico9sixpure/robustNative','300000','8'],input='\n'.join(H+['1',*r])+'\n',text=True,stdout=f,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
