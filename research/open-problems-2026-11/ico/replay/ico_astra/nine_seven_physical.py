"""Verified actual source-to-native filtering for seven triples, square-role transfers and primary global matching. True three-circuit anchor implies a whole plane of zero stress and a nonzero scalar sign on its complement; never impose this for two-slot antipodal source circuits. For a choice h>11 with nothing forced a disjunction of h-10 arbitrary available positive TRIANGLE marks contains at least one genuine, since all but at most h-11 of the shorts must be genuine. Never treats this mark as the only genuine one."""
from verify_nine_six_residual_sources import h,D
from itertools import combinations,permutations
from collections import Counter
import sys,gzip,json,subprocess,os,time
O=h/'nine_seven'
def mk(rec,rank,k=7):
 q=rec.split();i,idx=map(int,q[:2]);G=[(j//2,1-2*(j%2))for j,v in enumerate(q[4])for x in range(ord(v)-97)];C=sorted(map(int,q[7:]),key=lambda x:(x.bit_count(),-x));sg=rank[idx]; tr=list(combinations(range(9),3));z=dict(zip(tr,sg));dt=lambda a,b,c:z.get(tuple(sorted((a,b,c))),0)*(-1 if ((a>b)+(a>c)+(b>c))%2 else 1)
 sh=[j for j,c in enumerate(C)if c.bit_count()<=3];T=[x for x in sh if C[x].bit_count()==3];assert len(sh)>=11 and len(T)>=len(sh)-2
 pure=[i for i in range(9)if len([1 for v,s in G if v==i])==2 and len({s for v,s in G if v==i})==1];U=Counter();sf={};side=[0]*len(C);forms={}
 for j in T:
  c=C[j];t=[v for l,(v,s)in enumerate(G)if c>>l&1];a,b=t[:2];v=[dt(a,b,n)*sn for n,sn in G];plane=sum(1<<l for l,w in enumerate(v)if not w);p=sum(1<<l for l,w in enumerate(v)if w>0);m=2047^p^plane;assert p and m;sf[j]=plane;forms[plane]=set(n for l,(n,sn)in enumerate(G)if plane>>l&1);side[j]=p;U[plane]+=1
 sig=tuple(sorted(U.values(),reverse=True));allSimple=all(len(v)==3 for v in forms.values());roles='';reql=[]
 if len(pure)==2 and allSimple:
  boxes=[i for i,v in U.items()if v==4];pair=[i for i,v in U.items()if v==2];one=[i for i,v in U.items()if v==1]
  good=(len(boxes)==1 and set(pure)<=forms[boxes[0]] and all(len(forms[e]&set(pure))==1 for e in pair) and all(not forms[v]&set(pure)for v in one))
  if good:
   dist=sorted(sum(a in forms[e]for e in pair)for a in pure)
   if sig==(4,2,2,2,1)and dist in ([1,2],[0,3]):roles='42221' # 0+3 impossible by one isolated nonzero stress
   elif sig==(4,2,2,2,2)and dist==[2,2]:roles='42222'
   elif sig==(4,2,2,1,1,1)and dist==[1,1]:roles='422111split'
   elif sig==(4,2,2,2,1,1)and dist==[1,2]:reql=[sum(1<<j for j in T if U[sf[j]]==1)]
   elif sig==(4,2,2,2,2,1)and dist==[2,2]:reql=[sum(1<<j for j in T if U[sf[j]]==1)]
 if roles:return i,roles,[]
 if len(sh)==11:reql=[sum(1<<j for j in T)]
 if not reql:
  # An especially relaxed full-source disjunction with h-10 genuine-triangle alternatives
  jT=sorted(T,key=lambda j:(-U[sf[j]],j));reql=[1<<j for j in jT[:len(sh)-10]]
 assert reql and all(a for a in reql)
 pp=[(u,v)for u,v in combinations(range(11),2)if G[u]==G[v]]
 perms=[[C.index(c^((1<<a)|(1<<b))if((c>>a)^(c>>b))&1 else c)for c in C]for a,b in pp]
 rk=[3 if any(not(sum(1<<e for e in x)&~m)for x in tr if z[x])else min(m.bit_count(),2)for m in range(512)]
 B=[]
 for m in reql:
  B.append([i,m,len(C),len(pure),f'sev{k}_{i}_{m} {len(C)} '+' '.join(map(str,C))+f' {len(pp)}',*[' '.join(map(str,x))for x in perms],str(len(pp))+' '+' '.join(str(a)for x in pp for a in x),' '.join(map(str,[a for a,b in G]+rk)),' '.join(map(str,side))])
 return i,'',B

def prep(k):
 rank={i:list(map(int,l.split()[2:]))for i,l in enumerate((O/f'rankcharts{k}.dat').open())}
 L=[];st={}
 for l in (O/f'reduced{k}.dat').open():
  i,rol,rows=mk(l,rank,k);assert i not in st;st[i]=rol;L.extend(rows)
 (O/f'structure{k}.json').write_text(json.dumps(st,separators=(',',':')))
 with gzip.open(O/f'input{k}.json.gz','wt')as f:json.dump(L,f,separators=(',',':'))
 print('PASS seven-triple actual marked role template transfers',k,dict(Counter(st.values())),'complete three-circuit placement disjunctions',len(L),'mixed-first raw',sum(v[3]!=2 for v in L),flush=True)
def run(k,j,n,cap):
 N=json.load(gzip.open(O/f'input{k}.json.gz','rt'));dest=O/f'phys{k}_{j}.log';out={v.split()[0]for v in dest.read_text().splitlines()if v.split()and v.split()[-1]=='NONE'}if dest.exists()else set();Q=sorted([w for t,w in enumerate(N)if t%n==j and w[4].split()[0]not in out],key=lambda v:(v[3],v[2],-v[1].bit_count(),v[0]))
 hd=(D.__class__('/tmp/ico_gall30.dat')).read_text().splitlines();hd=hd[:3+int(hd[2])]
 with dest.open('a')as f:
  for a in range(0,len(Q),6):
   b=Q[a:a+6];s='\n'.join(hd+[str(len(b))]+[l for w in b for l in w[4:]])+'\n';subprocess.run([D/'reverseNative',str(cap),'8'],input=s,text=True,stdout=f,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
def tally(k):
 if not (O/f'input{k}.json.gz').exists():return
 st=json.loads((O/f'structure{k}.json').read_text());R={int(a):set()for a,v in st.items()if not v};N=json.load(gzip.open(O/f'input{k}.json.gz','rt'));pure={}
 for a,m,_,p,*s in N:R[a].add(m);pure[a]=p
 for f in O.glob(f'phys{k}_*.log'):
  for l in f.open():
   t=l.split()
   if t and t[-1]=='NONE':
    a,i,m=t[0].split('_');i,m=int(i),int(m);assert i in R;R[i].discard(m)
 star=set()
 from math import comb
 inp=(O/'reduced.dat')if k==9 else (O/f'reduced{k}.dat');H={int(q[0]):(int(q[5]),int(q[6]))for l in inp.open()if(q:=l.split())}
 for f in O.glob(f'star{k}_*.log'):
  for l in f.open():
   q=l.split()
   if not q or q[0]!='finished' or q[-1]!='NONE':continue
   j=int(q[1]);n,h=H[j];assert n==int(q[3]) and int(q[7])==sum(comb(h,t)*comb(n-h,n-30-t)for t in range(min(h-11,n-30)+1)if n-30-t<=n-h) and int(q[-2])==0
   star.add(j)
 sa=set()
 for f in O.glob(f'globalFacetSAT{k}_*.log'):
  for l in f.open():
   q=l.split()
   if q and q[0]=='exact'and q[-1]=='VERIFIED':
    assert H[int(q[1])][0]==int(q[3])and len(q[-3])==64;sa.add(int(q[1]))
 last=set()
 if k==9 and (O/'terminal26_allmarks.json.gz').exists():
  ww=json.load(gzip.open(O/'terminal26_allmarks.json.gz','rt'));needed={int(j):{r[0]for r in W}for j,W in ww.items()}
  for f in O.glob('terminal26_?.log'):
   for l in f.open():
    q=l.split()
    if q and q[-1]=='NONE':
     a,b,m=q[0].split('_');b,m=int(b),int(m);assert b in needed;needed[b].discard(m)
  last={j for j,N in needed.items()if not N}
 if k in(4,7)and (O/f'hardtrue{k}.json.gz').exists():
  ww=json.load(gzip.open(O/f'hardtrue{k}.json.gz','rt'));needed={int(j):{r[0]for r in W}for j,W in ww.items()}
  for f in O.glob(f'hardtrue{k}_*.log'):
   for l in f.open():
    q=l.split()
    if q and q[-1]=='NONE':
     a,b,m=q[0].split('_');b,m=int(b),int(m);assert b in needed;needed[b].discard(m)
  last|={j for j,M0 in needed.items()if not M0}
 ct=set()
 if (O/f'contract{k}.json').exists()and 'PASS' in (O/f'contraction{k}.log').read_text():ct=set(map(int,json.loads((O/f'contract{k}.json').read_text())))
 us=set()
 if (O/f'swapUniversal{k}.json').exists()and 'PASS' in (O/f'swapUniversal{k}.log').read_text():us=set(map(int,json.loads((O/f'swapUniversal{k}.json').read_text())))
 before={i for i,v in R.items()if v};unresolved=before-star-sa-last-ct-us
 print('source-wise exact native 3.5.3.5',len(star),'whole source verified face-SAT',len(sa),'all actual terminal subset NONE',len(last),'true residual contraction',len(ct),'literal switchable-block role transfers',len(us),'(overlap accounted)')
 print('exact distinct real relaxed source dictionaries, rich-line count',k,'total',len(st),'structure certified',len(st)-len(R),'additional native whole or exact cross-star full-source exclusions (deduplicated)',len(R)-len(unresolved),'remaining',len(unresolved),'including mixed-double',sum(pure[j]!=2 for j in unresolved))
if __name__=='__main__':
 if sys.argv[1]=='--summary':
  for k in (4,7):tally(k)
 elif len(sys.argv)==2:prep(int(sys.argv[1]))
 else:run(*map(int,sys.argv[1:]))
