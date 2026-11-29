from ten_eight_os_atlas import *
import subprocess,os
def build():
 b=Path('/tmp/ico9sixpure/robustNative.cpp');old=b.read_text();assert old.count('ranks[512]')==1;q=P/'robustNative10.cpp';q.write_text(old.replace('ranks[512]','ranks[1024]'));subprocess.run(['g++','-O2','-std=c++17','-I',str(h),q,'-o','/tmp/ico9sixpure/robustNative10'],check=True);X=json.load(gzip.open(P/'degree4_full_native.gz','rt'));I=json.load(gzip.open(P/'degree4_full_charts.gz','rt'));f=(P/'degree4_star_input.dat').open('w')
 for s,rows in X.items():
  u=rows[0][1].split();n=int(u[1]);C=list(map(int,u[2:2+n]));print(s,0,0,0,'actual10',n,12,*C,file=f)
 f.close();print('built actual 10-axis no longer hardcoded to nine source directions',flush=True)
def run(j,n,cap):
 X=json.load(gzip.open(P/'degree4_full_native.gz','rt'));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=P/f'native{j}.log';done={l.split()[0]for l in dest.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if dest.exists()else set();jobs=[]
 for i,rows in X.items():
  if int(i)%n!=j:continue
  for m,*x in rows:
   if x[0].split()[0]not in done:jobs.append(x)
 with dest.open('a')as f:
  for k in range(0,len(jobs),10):
   B=jobs[k:k+10];subprocess.run(['/tmp/ico9sixpure/robustNative10',str(cap),'8'],input='\n'.join(H+[str(len(B))]+[m for z in B for m in z])+'\n',text=True,check=True,stdout=f,stderr=subprocess.DEVNULL,env=dict(os.environ,ICO_MINFAILED='11'))
def ledger():
 X=json.load(gzip.open(P/'degree4_full_native.gz','rt'));I=json.load(gzip.open(P/'degree4_full_charts.gz','rt'));need={int(i):{q[0]for q in v}for i,v in X.items()};hist=Counter()
 for f in P.glob('native*.log'):
  for l in f.open():
   q=l.split()
   if q and q[-1]=='NONE':
    t,i,m=q[0].split('_');i,m=int(i),int(m);assert m in {w[0]for w in X[str(i)]};need[i].discard(m)
 stars=set()
 for f in P.glob('star*.log'):
  for l in f.open():
   q=l.split()
   if not q or q[0]!='finished' or q[-1]!='NONE':continue
   i=int(q[1]);n=I[str(i)][2];assert int(q[3])==n and int(q[7])==sum(math.comb(12,t)*math.comb(n-12,n-30-t)for t in range(min(1,n-30)+1));stars.add(i);need[i].clear()
 for i,M in need.items():
  if M:hist[I[str(i)][2]]+=1
 print('FULL 10DIRECTIONS EIGHT SIMPLE TRIPLES, DEGREE FOUR/POLARIZED 4-PAIRS, all templates',len(I),'strong signed assignment or full physical star excludes',len(I)-sum(hist.values()),'open',dict(hist),'star only-through count',len(stars),flush=True);(P/'degree4_pending.json').write_text(json.dumps([i for i,v in need.items()if v]))
if __name__=='__main__':build()if sys.argv[1]=='build'else(ledger()if sys.argv[1]=='ledger'else run(*map(int,sys.argv[1:])))
