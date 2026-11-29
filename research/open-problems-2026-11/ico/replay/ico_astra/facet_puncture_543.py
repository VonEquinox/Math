"""Complete positive 5+4+3 carrier family. A 5/4 nonnative intersection means exactly one outsider. Native nonpencil intersection is added to complete nine catalogs of disjoint parent 4 and 3 rich lines and a third old >=3-line meeting one (at least 6 old triples). Native pencil: all sources are the corner and 4+3+2 groups on three concurrent carriers, mixed 4x3x2 sign-cube separately monotone; allow all weak ternary isotone arrays (safe). All genuine profiles counted even with additional nonpositive rich lines."""
from pathlib import Path
import sys,itertools,subprocess,time
h=Path(__file__).resolve().parent;D=h/'puncture10';O=Path('/tmp/ico_punc543');O.mkdir(exist_ok=True)
def nonconcurrent():
 s=(h/'ten_zero_shapes_alternate.py').read_text();s=s.replace('if z<9:continue','if z<6:continue');a=s.index('fs=[(x,y)');b=s.index('\n  if not fs:',a);s=s[:a]+'''fs=[(x,y)for x in large for y in small if not(x&y) and any(w not in(x,y) and w.bit_count()>=3 and (w&(x|y)) for w in F)]'''+s[b:];a=s.index(' A=set();X=[7,');b=s.index('B=set();charts=0;',a);s=s[:a]+' A=set();'+s[b:];s=s.replace("with(D/'alt_charts.dat')","with(OUT/'p543.dat')").replace("'PASS alternate carrier coverage 321 rank bins; all complete nine-direction parent charts, relevant 5,4,4-minus-one native corner'","'PASS nonconcurrent 5,4,3 via complete nine-chart rank extension, 5/4 native corner deleted; old 4,3 two disjoint and at least a third old three-line' ");env={'__name__':'sub','__file__':str(h/'ten_zero_shapes_alternate.py'),'OUT':O};exec(s,env);env['gather']()
def checks(k):
 s=(h/'ten_zero_final_shapes.cpp').read_text().split('int main(')[0];s=s.replace('if(h<10)','if(h<9)').replace('if(N>=30)','if(N>=32)');s+=r'''
int main(int ac,char**av){assert(ac==4);int tag=atoi(av[1]);ofstream out(av[2]);for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){ix[i][j][k]=T.size();T.push_back({i,j,k});}Rs r;int id=0;
if(tag==1){ifstream f(av[3]);int k;while(f>>k){S q;for(auto&v:q){int x;f>>x;v=x;}check(q,r,out,tag,id++);}}
if(tag==2){vector<int>A,B;auto sep=[&](auto&&f,int a,int b,int k)->void{if(a==5&&b==4){vector<V>p;for(int x:A)p.push_back({x,1,0});for(int y:B)p.push_back({-y,0,1});p.push_back({0,-1,-1});check(physical(p),r,out,tag,id++);return;}for(int t:{1,2,3}){int x=t&1,y=!!(t&2);if(a+x>5||b+y>4)continue;if(x)A.push_back(k);if(y)B.push_back(k);f(f,a+x,b+y,k+1);if(x)A.pop_back();if(y)B.pop_back();}};sep(sep,0,0,0);}
if(tag==3){vector<V>p{{1,0,0}};for(int i=0;i<4;i++)p.push_back({i+1,1,0});for(int i=0;i<3;i++)p.push_back({i+1,0,1});for(int i=0;i<2;i++)p.push_back({i+1,-1,-1});S x=physical(p);int a[4][3][2]{};auto go=[&](auto&&f,int t)->void{if(t==24){check(x,r,out,tag,id++);return;}int i=t/6,j=t/2%3,k=t%2,b=-1;if(i)b=max(b,a[i-1][j][k]);if(j)b=max(b,a[i][j-1][k]);if(k)b=max(b,a[i][j][k-1]);for(int v=b;v<=1;v++){a[i][j][k]=v;x[ix[1+i][5+j][8+k]]=v;f(f,t+1);}};go(go,0);}
cout<<"PASS 5,4,3 carrier subcase "<<tag<<" unquotiented chart count "<<r.charts<<" simple rank/legal planes "<<r.axiom<<" all signs "<<r.od<<" enough protected/valid planes "<<r.hitP<<" max source N excluding dummy zero "<<r.best-1<<" residuals N>=31: "<<r.hitfull<<" by N";for(auto[n,k]:r.hist)cout<<" "<<n-1<<":"<<k;cout<<endl;}
''';p=O/f'check{k}.cpp';e=O/f'c{k}';p.write_text(s);subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);subprocess.run([e,str(k),D/f'facet10_543_{k}.dat',O/'p543.dat'],check=True)
if __name__=='__main__':
 k=int(sys.argv[1]);
 if k==1:nonconcurrent()
 checks(k)
