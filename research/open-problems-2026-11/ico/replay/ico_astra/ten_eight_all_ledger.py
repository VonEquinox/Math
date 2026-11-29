from ten_eight_native_reduced import *
def pack():
 U=json.load((P/'degree3_isomorphic.json').open());R={};nn={};Xall={}
 for de in(2,3,4):
  summary(de);R[de]=set(json.load((P/f'pendingDegree_{de}.json').open()));Xall[de]=json.load(gzip.open(P/f'deg3_e{de}_native.gz','rt'));nn[de]={int(i):int(r[0][1].split()[1])for i,r in Xall[de].items()}
 pend=[];tot=Counter();und=Counter();typ=Counter()
 for g in U:
  assert len({nn[de][i]for de,i,p in g})==1;n=nn[g[0][0]][g[0][1]];tot[n]+=1
  if all(i in R[de]for de,i,perm in g):pend.append([(de,i)for de,i,perm in g]);und[n]+=1;typ[g[0][0]]+=1
 print('FULL ten axes/eight positive lines, A3, matching all 2048 subset ranks, all positive circuits + both sign shores and actual slot-bijection; true native geometry',len(U), 'remaining',len(pend),'all',dict(sorted(tot.items())),'open by N',dict(sorted(und.items())),'E of representative',dict(typ),flush=True)
 (P/'actual_iso_pending.json').write_text(json.dumps(pend,separators=(',',':')))
def run(j,n,cap):
 H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];G=json.load((P/'actual_iso_pending.json').open());X={de:json.load(gzip.open(P/f'deg3_e{de}_native.gz','rt'))for de in(2,3,4)};tasks={de:[]for de in(2,3,4)}
 for nm,g in enumerate(G):
  if nm%n!=j:continue
  de,i=g[-1];tasks[de].append(X[de][str(i)][0][1:])
 for de,op in tasks.items():
  with(P/f'geom_e{de}_iso{j}.log').open('a')as f:
   for k in range(0,len(op),4):
    v=op[k:k+4];subprocess.run(['/tmp/ico9sixpure/robustNative10',str(cap),'8'],text=True,input='\n'.join(H+[str(len(v))]+[u for t in v for u in t])+'\n',stdout=f,stderr=subprocess.DEVNULL,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
if __name__=='__main__':pack()if len(sys.argv)==1 else run(*map(int,sys.argv[1:]))
