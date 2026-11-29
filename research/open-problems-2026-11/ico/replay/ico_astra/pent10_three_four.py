"""Three positive native four-point lines, each supplying two positives. Either all lines concur at a marked point (ten-point 1+3+3+3 pencil), or at least two distinct pair intersections are marked (incidence budget 12 on 10 distinct points); delete one such intersection and reinsert it on two old disjoint three-point lines and off the surviving four-point line. Additional collinearities are allowed."""
from pathlib import Path
from itertools import combinations,permutations,product
import sys,subprocess
h=Path(__file__).resolve().parent;O=h/'pent10_three4';O.mkdir(exist_ok=True)
def prep():
 s=(h/'ten_zero_shapes_alternate.py').read_text();s=s.replace('if z<9:continue','if z<6:continue');a=s.index('fs=[(x,y)');b=s.index('\n  if not fs:',a);s=s[:a]+'''fs=[(x,y)for x,y in combinations(small,2)if not(x&y)and any(z!=x and z!=y and z&(x|y) for z in large)]'''+s[b:];e={'__name__':'sub','__file__':str(h/'ten_zero_shapes_alternate.py')};exec(s,e)
 ct=n=0
 with(O/'reinsert.dat').open('w')as f:
  for i,fs,q in e['data']():
   print(i,len(fs),*[x for u in fs for x in u],*[q[x]for x in combinations(range(9),3)],file=f);ct+=1;n+=len(fs)
 print('PASS nonconcurrent 4+4+4: complete 9-dimensional-direction atlas parents',ct,'marked old 3/3-disjoint lines plus old four-line',n,flush=True)
def cpp():
 s=(h/'pent10_five_four.cpp').read_text()
 a=s.index('int knd=stoi(av[1]);gen(knd);')
 s=s[:a]+s[a:].replace('int knd=stoi(av[1]);gen(knd);','int knd=stoi(av[1]);make(knd);')
 s=s.replace('assert(ac==3);int c0','assert(ac==3);int c0').replace('if(!(t==7&&n>=34||t==6&&n>=35))continue;','if(!(t==6&&n==35))continue;')
 s=s.replace('if(seen.insert(C).second){','''map<int,int>planes;for(int u:C)if(pop(u)==3){int a=__builtin_ctz(u),b=__builtin_ctz(u&(u-1)),L=0;for(int v=0;v<10;v++)if(!d(a,b,v))L|=1<<v;planes[L]++;}bool ok=planes.size()==3;for(auto[L,k]:planes)ok=ok&&pop(L)==4&&k==2;if(!ok)continue;if(seen.insert(C).second){''')
 # Do not calculate circuits on abstract charts with a nonpoint or an inconsistent triple-flat closure.
 s=s.replace('vector<Cand>B;array<uint8_t,512>','''bool consistent=1;for(int a=0;a<10&&consistent;a++)for(int b=0;b<a&&consistent;b++){int L=0;for(int i=0;i<10;i++)if(!d(a,b,i))L|=1<<i;if(pop(L)>5){consistent=0;break;}if(pop(L)>2)for(int x=0;x<10&&consistent;x++)if(x!=a&&(L>>x&1))for(int y=0;y<10;y++)if(bool(L>>y&1)!=!d(a,x,y)){consistent=0;break;}}if(!consistent)continue;vector<Cand>B;array<uint8_t,512>''')
 pre=r'''
void make(int kind){
 if(kind==0){vector<V>p={{1,0,0}};for(int i=0;i<3;i++)p.push_back({i+1,1,0});for(int i=0;i<3;i++)p.push_back({i+1,0,1});for(int i=0;i<3;i++)p.push_back({i+1,-1,-1});S s;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)s[at[i][j][k]]=sg(det(p[i],p[j],p[k]));int arr[3][3][3]{};
 auto r=[&](auto&&r,int d)->void{if(d==27){allS.insert(s);nraw++;return;}int i=d/9,j=d/3%3,k=d%3,a=-1;if(i)a=max(a,arr[i-1][j][k]);if(j)a=max(a,arr[i][j-1][k]);if(k)a=max(a,arr[i][j][k-1]);for(int v=a;v<=1;v++){if(!v&&(i&&!arr[i-1][j][k]||j&&!arr[i][j-1][k]||k&&!arr[i][j][k-1]))continue;arr[i][j][k]=v;s[at[1+i][4+j][7+k]]=v;r(r,d+1);}};r(r,0);return;}
 ifstream f("pent10_three4/reinsert.dat");assert(f);int idx,nf;while(f>>idx>>nf){vector<pair<int,int>>P(nf);for(auto&[a,b]:P)f>>a>>b;S s{};for(int a=0;a<9;a++)for(int b=a+1;b<9;b++)for(int c=b+1;c<9;c++){int v;f>>v;s[at[a][b][c]]=v;}if(idx%6!=kind-1)continue;auto d=[&](int a,int b,int c){return a==b||a==c||b==c?0:s[at[a][b][c]]*order[a][b][c];};for(auto[F,G]:P){int a=__builtin_ctz(F),b=__builtin_ctz(F&(F-1)),c=__builtin_ctz(G),e=__builtin_ctz(G&(G-1));int x[9],y0[9],i0[3],n=0;for(int i=0;i<9;i++){x[i]=d(c,e,i)*d(c,e,a);y0[i]=d(a,b,i)*d(a,b,c);if(x[i]&&y0[i])i0[n++]=i;}assert(n==3);int gr=d(a,c,e)*d(b,a,c);
 for(int u=1;u<=3;u++)for(int v=1;v<=3;v++)for(int w=1;w<=3;w++){if(min({u,v,w})!=1||max({u,v,w})==3&&(u!=2&&v!=2&&w!=2))continue;int y[9];copy(y0,y0+9,y);y[i0[0]]*=u;y[i0[1]]*=v;y[i0[2]]*=w;bool ok=1;
 for(int i=0;i<9&&ok;i++)for(int j=i+1;j<9;j++){int h=gr*sg(x[i]*y[j]-x[j]*y[i]),A1=d(a,c,e)*d(b,i,j),A2=-d(b,c,e)*d(a,i,j),B1=d(a,b,e)*d(c,i,j),B2=-d(a,b,c)*d(e,i,j);if(A1*A2>=0&&sg(A1+A2)!=h||B1*B2>=0&&sg(B1+B2)!=h){ok=0;break;}s[at[i][j][9]]=h;}if(ok){allS.insert(s);nraw++;}}}}}
'''
 s=s.replace('int main(int ac',pre+'\nint main(int ac');p=O/'three4.cpp';p.write_text(s);subprocess.run(['g++','-O3','-std=c++17',p,'-o','/tmp/ico_punc9/q444'],check=True)
if __name__=='__main__':
 if sys.argv[1]=='--prep':prep()
 else:cpp()
