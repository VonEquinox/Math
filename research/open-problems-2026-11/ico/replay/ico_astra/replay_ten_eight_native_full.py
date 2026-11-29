"""Re-run at least one COMPLETE certified physical proof for every one of 14+268 source classes, not a candidate discovery search. Prefer ordinary native branch proof; all 11-failure alternatives are included, or use exhaustive facet-star. A fully matched source's own signature is supplied to the corresponding solver. The plan is reproducible and independent of program dispatch order."""
from ten_eight_all_ledger import *
def plan():
 gr={0:json.load((P/'degree4_equal.json').open())};G=[[(0,i)for i in v]for v in gr[0].values()]+[[(d,i)for d,i,pm in z]for z in json.load((P/'degree3_isomorphic.json').open())];X={de:json.load(gzip.open(P/(f'deg3_e{de}_native.gz'if de else'degree4_full_native.gz'),'rt'))for de in(0,2,3,4)};good={};stars={}
 for de in X:
  for f in list(P.glob(f'geom_e{de}_*.log'))+([]if de else list(P.glob('native?.log'))):
   for l in f.open():
    q=l.split()
    if not q or q[-1]!='NONE':continue
    a,i,m=q[0].split('_');i,m=int(i),int(m);assert str(i)in X[de];k=de,i,m;cycl='cyc' in f.name;v=int(q[q.index('branches')+1]);z=(v+int(cycl)*60000,cycl,v)
    if k not in good or z<good[k]:good[k]=z
  for f in list(P.glob(f'fullstar_e{de}_*.log'))+([]if de else list(P.glob('star?.log'))):
   for l in f.open():
    q=l.split()
    if q and q[0]=='finished'and q[-1]=='NONE':i=int(q[1]);stars[de,i]=int(q[7])
 out=[]
 for g in G:
  opts=[(max(40,3*stars[d,i]),[['star',d,i,stars[d,i]]])for d,i in g if(d,i)in stars]
  ms=[q[0]for q in X[g[0][0]][str(g[0][1])]];cost=0;st=[]
  for m in ms:
   v=[(*good[d,i,m],d,i)for d,i in g if(d,i,m)in good]
   if not v:break
   sc,cy,nd,d,i=min(v);cost+=sc;st.append(['cyclic'if cy else'native',d,i,m,nd])
  if len(st)==len(ms):opts.append((cost,st))
  assert opts;out.append(min(opts,key=lambda q:q[0])[1])
 (P/'full_native_plan.json').write_text(json.dumps(out,separators=(',',':')));print('exact full native plan',len(out),'actual rerun records',sum(map(len,out)),dict(Counter(t[0]for s in out for t in s)),flush=True)
def work(j,n):
 T=json.load((P/'full_native_plan.json').open());H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];X={de:json.load(gzip.open(P/(f'deg3_e{de}_native.gz'if de else'degree4_full_native.gz'),'rt'))for de in(0,2,3,4)};dst=P/f'full_native_replay_{j}.log'
 with dst.open('w')as log:
  for ix,v in enumerate(T):
   if ix%n!=j:continue
   for code,de,i,*rest in v:
    rows=X[de][str(i)]
    if code=='star':
     s=rows[0][1].split();N=int(s[1]);import tempfile
     with tempfile.NamedTemporaryFile('w',dir='/tmp')as f:
      f.write(' '.join(map(str,[i,0,0,0,'cold',N,11 if de else 12,*s[2:2+N]]))+'\n');f.flush();p=subprocess.run(['/tmp/ico9sixpure/fullStars',f.name,'1','0',str(N),str(N),'-'],text=True,capture_output=True,check=True)
     assert p.stdout.splitlines()[0].endswith(' NONE')and int(p.stdout.splitlines()[0].split()[7])==rest[0]
    else:
     m,nd=rest;z=next(a[1:]for a in rows if a[0]==m);p=subprocess.run(['/tmp/ico9sixpure/'+('robustNative10'if code=='native'else'cyclicNative10'),str(nd+5),'8'],input='\n'.join(H+['1',*z])+'\n',text=True,capture_output=True,check=True,env=dict(os.environ,ICO_MINFAILED='11'));assert p.stdout.strip().endswith(' NONE')
   print('PASS actual class',ix,file=log,flush=True)
 print('finished native replay shard',j,n,flush=True)
if __name__=='__main__':plan()if len(sys.argv)==1 else work(*map(int,sys.argv[1:]))
