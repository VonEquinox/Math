"""Opposite enumeration: use every weak signed multiplicity vector of ten slots directly and sum all single, opposite, triangle and four-slot supports, never 'append an extra source' to nine counts. Reads the complete (possibly redundant) 619285 raw nine bracket extensions. Test q after full signed decoding, and independently enumerate all no-native-meeting rich-line partitions plus all orderings/signs of each potential repeated axis group's line. """
from pathlib import Path
from itertools import combinations,product
from functools import cache
import subprocess,sys,tempfile
h=Path(__file__).resolve().parent;D=h/'puncture10';O=Path('/tmp/ico_punc9');N=h/'nine_intersect'
def physicalgroups():
 @cache
 def local(n,u,mix):
  mx=0
  for x in product((0,1),repeat=n):
   v=sum(x[i]==x[k]!=x[j]for i,j,k in combinations(range(n),3));w=x if not mix else tuple(z^(i==u)for i,z in enumerate(x));v+=(u>=0 and mix)+sum(u in(i,j,k)and w[i]==w[k]!=w[j]for i,j,k in combinations(range(n),3));mx=max(mx,v)
  return mx
 def parts(n,old=5):
  if n==0:yield ();return
  for t in range(1,min(old,n)+1):
   if t==2:continue
   yield from((t,*p)for p in parts(n-t,t))
 R=[]
 for P in parts(9):
  v0=0
  for i,g in enumerate(P):
   if g>=5:continue
   for t in range(g):
    for mix in(0,1):v0=max(v0,sum(local(x,-1,0)for j,x in enumerate(P)if j!=i)+local(g,t,mix))
  if v0>=8:R.append((P,v0))
 assert R==[((5,4),9)],R;print('PASS all disjoint-rich partitions of nine distinct axes (degenerate one-axis groups for unused singletons); exact signed halfcircle local upper with at most five slots in any plane. Only (5,4), max short=9.',flush=True)
def check(k):
 s=(h/'facet_puncture_low_dirs.cpp').read_text().replace('array<int,8>,8>,8>','array<int,9>,9>,9>').replace('array<int,16>','array<int,18>').replace('assert(ac==5)','assert(ac==7)');a=s.index(' int ci;int mx=0;while(f>>ci)');b=s.index('auto hh=base;',a);s=s[:a]+r'''
 int sh=atoi(av[5]),step=atoi(av[6]);ifstream ex(av[2]);ifstream orig(av[3]);string path=av[3];ofstream dummy;int ci,oid,z,deg;long long tern;vector<T>bc;while(orig>>ci>>oid>>z>>tern){T q{};for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){int v;orig>>v;q[i][j][k]=q[j][k][i]=q[k][i][j]=v;q[i][k][j]=q[j][i][k]=q[k][j][i]=-v;}bc.push_back(q);}int mx=0,rr=0;while(ex>>ci>>tern>>z>>deg){if(rr++%step!=sh)continue;ct[0]++;T q=bc.at(ci);for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){int v=tern%3-1;tern/=3;q[i][j][8]=q[j][8][i]=q[8][i][j]=v;q[i][8][j]=q[j][i][8]=q[8][j][i]=-v;}
'''+s[b:];s=s.replace('ifstream f(av[2]);ofstream out(av[3]);','ofstream out("/dev/null");');p=O/f'9ind{k}.cpp';p.write_text(s);e=O/f'9ind{k}';subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True)
 for ext in(N/'all_extensions.dat',O/'extra45.dat',O/'ext54'):
  base=O/'base54' if ext==O/'ext54' else N/'eight_all.dat';subprocess.run([e,'9',ext,base,'8',str(k),'2'],check=True)
if __name__=='__main__':
 physicalgroups();check(int(sys.argv[1]))
