"""10 sources, planar quotient, P-polar with exactly one old rhombus inequality no longer imposed. Only the 28 physical points clear of that rhombus are asserted to be extreme; retain all legitimate faces/edges obtained by intersections of the remaining 29 original inequalities. Missing sources/circuits can lie in newly exposed region or above the four not-forced-extreme old marks."""
from pathlib import Path
from itertools import combinations
import sys,subprocess
h=Path(__file__).resolve().parent;D=h/'puncture10';D.mkdir(exist_ok=True)
def make():
 s=(h/'gale_degenerate_catalog.cpp').read_text().replace('i<11','i<10').replace('j<11','j<10').replace('k<11','k<10').replace('cover!=2047','cover!=1023').replace('n=11-z','n=10-z').replace('z<=1','z<=8').replace('if(d<4)return;','/* no pair minimum for 28 partial marks */')
 (D/'types.cpp').write_text(s);exe='/tmp/ico_10puncturetypes';subprocess.run(['g++','-O3','-std=c++17',D/'types.cpp','-o',exe],check=True);subprocess.run([exe,'28',D/'types.dat'],check=True)
 from refined_cnf import load
 from reflection_search import G
 S=load(False);Z={(i,j)for i in range(32)for j in range(30)if S[i][j]==(0,0)};target=[i for i in range(32)if(i,0)not in Z];assert len(target)==28;invc={i:j for j,i in enumerate(target)};R=[{i for i in target if (i,j)in Z}for j in range(1,30)];facets={tuple(sorted(x)) for x in R if x};facets|={tuple(sorted(f&g))for f,g in combinations(R,2)if f&g};F=sorted(set(sum(1<<invc[e]for e in t)for t in facets if len(t)>=2));print('valid 29 traces / pairwise intersections on 28',len(F),flush=True)
 group=[g for g in G if g[32]==0];assert len(group)==4 and all({g[i]for i in target}==set(target)for g in group);orbitreps=sorted(set(min(invc[g[i]]for g in group)for i in target));print('true deleted-facet stabilizer orbits on 28 extreme targets',orbitreps,flush=True)
 qu=[]
 for l in Path('/tmp/ico_gridpolar.dat').read_text().splitlines()[1:]:
  o=list(map(int,l.split()))
  if set(o)<=set(target):qu.append(' '.join(str(invc[i])for i in o))
 head=[f'28 {len(F)}',' '.join(map(str,F)),str(len(qu)),*qu];(D/'header.dat').write_text('\n'.join(head)+'\n')
 raw=Path('/tmp/ico_chords32.dat').read_text().splitlines();pairs0=list(combinations(range(32),2));pairs=list(combinations(range(28),2));cix={p:i for i,p in enumerate(pairs)};data=[]
 for l in raw[1:]:
  a,b,k=map(int,l.split());E=pairs0[a];J=pairs0[b]
  if set(E+J)<=set(target):data.append((cix[tuple(invc[i]for i in E)],cix[tuple(invc[i]for i in J)],k))
 Path('/tmp/ico_chords28.dat').write_text(f'28 {len(pairs)} {len(data)}\n'+''.join(' '.join(map(str,x))+'\n'for x in data))
 s=(h/'gale_cyclic.cpp').read_text();s=s.replace('&&(!a||sz(c[0])>1)','');s=s.replace('for(int t0=0;t0<(n==32?2:1)&&!yes&&!timeout0;t0++){','for(int t0:vector<int>{'+','.join(map(str,orbitreps))+'}){if(yes||timeout0)break;')
 i=s.index(' int rank0[2048];M alltr=0;');j=s.index(' for(int k=0;k<2048;k++){M h=0;',i);s=s[:i]+''' int rank0[2048];for(int k=0;k<2048;k++){cin>>rank0[k];M v=0;for(int j=0;j<N;j++)if((k&c[j])==c[j])v|=bit(j);in[k]=v;}
'''+s[j:];assert 'n==32?2:1'not in s;
 (D/'physical.cpp').write_text(s);subprocess.run(['g++','-O3','-std=c++17',D/'physical.cpp','-o','/tmp/ico10Punc'],check=True)
def run(k,step,cap):
 rows=[]
 for ix,l in enumerate((D/'types.dat').open()):
  if ix%step!=k:continue
  z,desc,N,*C=l.split();z,N=int(z),int(N);C=sorted(map(int,C),key=lambda t:(t.bit_count(),t));gp=[-1]*z;pairs=[]
  for i,e in enumerate(desc.strip(';').split(';')):
   p,m=map(int,e.split(','))
   for w in[p,m]:
    n=len(gp);pairs+=list(combinations(range(n,n+w),2));gp.extend([i]*w)
  assert len(gp)==10;ixc={t:i for i,t in enumerate(C)};A=[[ixc[t^((1<<a)|(1<<b))if(t>>a^t>>b)&1 else t]for t in C]for a,b in pairs]
  rank=[min(2,len({gp[i]for i in range(10)if gp[i]>=0 and t>>i&1}))for t in range(2048)];rows.append([f'punc_{ix} {N} '+' '.join(map(str,C))+f' {len(A)}',*[' '.join(map(str,p))for p in A],' '.join(map(str,rank))])
 head=(D/'header.dat').read_text()
 with(D/f'physical{k}.log').open('a')as fo:
  done={r.split()[0]for r in(D/f'physical{k}.log').read_text().splitlines()if r.split()and r.split()[0].startswith('punc_')}
  r=[v for v in rows if v[0].split()[0]not in done]
  for j in range(0,len(r),4):
   t=r[j:j+4];subprocess.run(['/tmp/ico10Punc',str(cap),'3'],input=head+str(len(t))+'\n'+'\n'.join(w for u in t for w in u)+'\n',text=True,stdout=fo,check=True)
if __name__=='__main__':
 if len(sys.argv)==1:make()
 else:run(*map(int,sys.argv[1:]))
