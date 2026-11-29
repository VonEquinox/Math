"""Independent multiplicity/orientation enumerator for every possible nine-direction triple or two opposite pairs. The downstream certified contraction/width caps are the same; native decorations are enumerated by axis and orientation words, not recursively distributing 11 indistinguishable slots."""
from pathlib import Path
import sys,subprocess
h=Path(__file__).resolve().parent;O=h/'nine_nondouble'
def prep():
 s=(O/'scan.cpp').read_text()
 a=s.index('vector<Dec>ds;');b=s.index('int main(',a)
 s=s[:a]+'''vector<Dec>ds;void listall(){
  set<array<int,18>>uniq;auto add=[&](array<int,18> m){auto w=m;for(int i=0;i<9;i++)swap(w[2*i],w[2*i+1]);m=max(w,m);if(uniq.insert(m).second){Dec d{};d.z=0;d.m=m;d.h=0;for(int i=0;i<9;i++)d.h+=m[2*i]*m[2*i+1];ds.push_back(d);}};
  for(int a=8;a>=0;a--)for(int s=0;s<512;s++){array<int,18>u{};for(int i=0;i<9;i++)u[2*i+((s>>i)&1)]=1;int i=2*a+((s>>a)&1);
   auto t=u;t[i]+=2;add(t);t=u;t[i]++;t[i^1]++;add(t);}
  for(int a=8;a>=0;a--)for(int b=0;b<a;b++)for(int u=127;u>=0;u--){int k=0;array<int,18>t{};for(int i=0;i<9;i++){if(i==a||i==b){t[2*i]=t[2*i+1]=1;}else t[2*i+((u>>k++)&1)]=1;}add(t);}
  assert(ds.size()==6912); }\n'''+s[b:]
 s=s.replace('for(int z=0;z<=2;z++)gen(0,11-z,z);','listall();');assert 'gen(0,' not in s
 s=s.replace('#include<bits/stdc++.h>','\n'.join('#include <'+v+'>'for v in 'vector algorithm array numeric cstdint map set unordered_map iostream fstream string cstdlib cmath ctime limits cassert iterator tuple deque queue sstream cstring functional cstdio climits'.split()))
 p=O/'scan_ind.cpp';p.write_text(s);subprocess.run(['g++','-std=c++17','-O2',p,'-o',O/'scan_ind'],check=True)
def go(k):subprocess.run([O/'scan_ind',O/f'ch{k}.dat',O/f'rawind{k}.dat'],check=True)
def check():
 def rd(root):
  out=[]
  for k in range(3):
   for l in(O/f'{root}{k}.dat').open():
    q=l.split();out.append((int(q[0]),q[3],int(q[5]),tuple(sorted(map(int,q[6:])))))
  assert len(out)==len(set(out));return sorted(out)
 a=rd('rows');b=rd('rawind');assert a==b and len(a)==1146; print('PASS independent 39664 charts x 6912 decorations, 274157568 decorated rows and exactly the same 1146 raw retained labels, all 11-slot positive-support sets equal')
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 elif sys.argv[1]=='check':check()
 else:go(int(sys.argv[1]))
