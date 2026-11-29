from ten_eight_real_native import *
def prep():
 z=json.load(gzip.open(P/'degree4_full_native.gz','rt'));g={}
 for i,v in z.items():
  k=tuple(tuple([m,s[s.index(' '):],*u])for m,s,*u in v);g.setdefault(k,[]).append(int(i))
 cg={v[0]:v for v in g.values()};(P/'degree4_equal.json').write_text(json.dumps(cg,separators=(',',':')));f=P/'degree4_star_input.dat';(P/'degree4_star_unique.dat').write_text(''.join(l for l in f.open()if int(l.split()[0])in cg));print('complete exact source record equality including each signed-side vector and every marked alternative gives',len(cg),'from',len(z),flush=True)
def run2(de,j,n,lim):
 f=P/f'deg3_e{de}_native.gz'if de else P/'degree4_full_native.gz';X=json.load(gzip.open(f,'rt'));U=list(map(int,json.load((P/'degree4_equal.json').open())))if not de else list(map(int,X));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=P/f'geom_e{de}_{j}.log';done={l.split()[0]for l in dest.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if dest.exists()else set();jobs=[z for t,i in enumerate(U)if t%n==j for m,*z in X[str(i)]if z[0].split()[0]not in done]
 with dest.open('a')as fd:
  for k in range(0,len(jobs),8):
   v=jobs[k:k+8];subprocess.run(['/tmp/ico9sixpure/robustNative10',str(lim),'8'],input='\n'.join(H+[str(len(v))]+[u for z in v for u in z])+'\n',text=True,stdout=fd,stderr=subprocess.DEVNULL,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
def summary(de):
 f=P/f'deg3_e{de}_native.gz'if de else P/'degree4_full_native.gz';X=json.load(gzip.open(f,'rt'));gt=json.load((P/'degree4_equal.json').open())if not de else {i:[int(i)]for i in X};inv={j:int(i)for i,ls in gt.items()for j in ls};need={int(i):{r[0]for r in X[str(i)]}for i in map(int,gt)};star=set()
 for f in list(P.glob(f'geom_e{de}_*.log'))+([]if de else list(P.glob('native?.log'))):
  for l in f.open():
   q=l.split()
   if q and q[-1]=='NONE':
    a,i,m=q[0].split('_');i,m=int(i),int(m);need[inv[i]].discard(m)
 for f in (list(P.glob(f'fullstar_e{de}_*.log'))+([]if de else list(P.glob('star?.log')))):
  for l in f.open():
   q=l.split()
   if not q or q[0]!='finished' or q[-1]!='NONE':continue
   i=int(q[1]);n=int(q[3]);sh=11 if de else 12;assert n==int(X[str(i)][0][1].split()[1]) and int(q[7])==sum(math.comb(sh,t)*math.comb(n-sh,n-30-t)for t in range(min(sh-11,n-30)+1))
   need[inv[i]].clear();star.add(inv[i])
 op=[i for i,v in need.items()if v];(P/f'pendingDegree_{de}.json').write_text(json.dumps(op));print('PENCIL geometry native',('A3/E'+str(de)if de else'A4'),'source tables',len(need),'whole original native survivors not excluded',len(op),'star certificates',len(star),'counterexample NOT implied by survivors.',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='prep':prep()
 elif sys.argv[1]=='summary':summary(int(sys.argv[2]))
 else:run2(*map(int,sys.argv[1:]))
