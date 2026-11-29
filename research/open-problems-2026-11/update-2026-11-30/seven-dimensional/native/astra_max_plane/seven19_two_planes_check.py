"""Independent exact controls for the two-free-original-plane rank oracle. All 2187 possible three-dimensional demands checked against direct sums of pairs of the 11 actual plane traces, then seven-dimensional planted positives and forced-inconsistent negatives."""
from pathlib import Path
from itertools import combinations_with_replacement,product
from random import Random
from subprocess import run
from seven19_backbone_local import faces
import sys
def test(root):
 p=Path(root);p.mkdir(exist_ok=True,parents=True);cpp=p/'driver.cpp';cpp.write_text('#include <iostream>\n#include <string>\n#include "seven19_two_planes.hpp"\nusing namespace std;int main(){array<signed char,128>s{};string l;while(getline(cin,l)){if(l.empty())break;for(int i=0;i<127;i++)s[i]=2-(l[i]-\'0\');cout<<Native2::allow(s)<<"\\n";}}');exe=p/'driver';run(['c++','-O2','-std=c++17','-I'+str(Path(__file__).resolve().parent),str(cpp),'-o',str(exe)],check=True);f=faces();v=[[(h>>j)&1 for j in range(7)]for h in f];a=[[x+y for x,y in zip(u,w)]for u,w in combinations_with_replacement(v,2)];q=[];ans=[];rng=Random(82791)
 for d in product(range(3),repeat=7):q.append(''.join(map(str,d))+120*'0');ans.append(any(all(x<=y for x,y in zip(d,t))for t in a))
 for _ in range(300):
  normals=[[rng.randint(-3,4)for j in range(7)]for _ in range(2)];z=[sum(sum(x for i,x in enumerate(n)if s>>i&1)==1 for n in normals)for s in range(1,128)];q.append(''.join(str(rng.randint(0,i))for i in z));ans.append(True)
 for _ in range(80):
  z=[0]*127
  for i in range(7):z[2**i-1]=2
  u,v=rng.sample(range(7),2);z[(1<<u)+(1<<v)-1]=1;q.append(''.join(map(str,z)));ans.append(False)
 out=run([str(exe.resolve())],input='\n'.join(q)+'\n',text=True,capture_output=True,check=True);assert list(map(int,out.stdout.split()))==ans;print('PASS',len(q),'checked exact true and false two-hyperplane demand vectors')
if __name__=='__main__':test(sys.argv[1])
