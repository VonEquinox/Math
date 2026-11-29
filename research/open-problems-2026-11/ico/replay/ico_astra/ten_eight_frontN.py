from ten_eight_native_reduced import *
def calc(n,j,st,cap,level=False):
 H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];Q=[];vmap={}
 for de in(2,3):
  X=json.load(gzip.open(P/f'deg3_e{de}_native.gz','rt'));vmap.update({(de,int(i)):r[0][1:]for i,r in X.items()if int(r[0][1].split()[1])==n})
 iso=P/'degree3_isomorphic.json'
 if iso.exists():
  groups=json.load(iso.open());Q=[[(a,b)for a,b,v in g if(a,b)in vmap]for g in groups];Q=[a for a in Q if a]
 else:Q=[[a]for a in vmap]
 hits=set()
 for de in(2,3):
  for f in P.glob(f'geom_e{de}_*.log'):
   for l in f.open():
    t=l.split()
    if t and t[-1]=='NONE':a,i,m=t[0].split('_');hits.add((int(a[1:]),int(i)))
 Q=[u for u in Q if not(set(u)&hits)];print('TEN/EIGHT high N',n,'preexact-open distinct',len(Q),'raw',len(vmap),'isomorphism',iso.exists(),flush=True)
 per={de:[]for de in(2,3)}
 for k,G in enumerate(Q):
  if k%st==j:
   x=G[0];per[x[0]].append(vmap[x])
 for de,v in per.items():
  with(P/f'geom_e{de}_N{n}j{j}.log').open('a')as out:
   for k in range(0,len(v),5):
    sub=v[k:k+5];subprocess.run(['/tmp/ico9sixpure/robustNative10',str(cap),'8'],text=True,input='\n'.join(H+[str(len(sub))]+[a for b in sub for a in b])+'\n',stdout=out,stderr=subprocess.DEVNULL,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
if __name__=='__main__':calc(*map(int,sys.argv[1:]))
