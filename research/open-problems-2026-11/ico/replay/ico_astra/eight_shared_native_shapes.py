"""Use TRUE contact-shape (not just scalar capacity) on every tested underfilled two-shore subgrid of an actual 6D original eleven-source candidate. Independent Boolean DFS required before any accounting."""
from pathlib import Path
import subprocess,tempfile,sys
h=Path(__file__).resolve().parent
def source():
 src=(h/'eight_shared_native_mark_cuts.cpp').read_text().replace('if(p==1)ans=min(ans,q);','if(t<=14&&(p<5||q<8))ans=min(ans,25);if(p==1)ans=min(ans,q);');a=src.index('void separate(');src=src[:a]+(h/'native26_shapes.inc').read_text()+'\n'+src[a:]
 src=src.replace('vector<pair<int,U>>D;','vector<tuple<int,U,int>>D;').replace('D.emplace_back(-c,h);','D.emplace_back(-c,h,j);').replace('U v=0;int count=0,q=0;for(auto [n1,mask]:D){q++;','U v=0,cs=0;int count=0,q=0;for(auto [n1,mask,col]:D){q++;cs|=1ull<<col;');src=src.replace('int b=lim[p][q];if(count>b)',"""int b=lim[p][q];if(b==26&&count>=26&&p+q<=14){if(!shapeOK(A,w,cs,v))b=25;else if(!shapeOK(A,w,cs,v&live)){auto it=out.find(v&live);if(it==out.end()||it->second>25)out[v&live]=25;}}if(count>b)""")
 src=src.replace('if(ord%cnt!=start)continue;Solver','static set<int>used;static bool init=false;if(!init){ifstream f(av[5]);int i;while(f>>i)used.insert(i);init=true;}if(ord%cnt!=start||!used.count(id))continue;Solver')
 return src
def go(k,n):
 with tempfile.TemporaryDirectory()as d:
  t=Path(d);s=t/'s.cpp';s.write_text(source());e=t/'e';subprocess.run(['g++','-O3','-std=c++17',s,'-l:libz3.so.4','-o',e],check=True)
  with(h/'eight_native_circuit_grid.dat').open()as fi,(h/f'eight_shared_native_shape26_{k}.dat').open('w')as fo:subprocess.run([e,str(k),str(n),'1000','13',h/'eight_0657_remaining.dat'],stdin=fi,stdout=fo,check=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
