from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent;D=h/'nine_sixline'
c0=(h/'nine_disjoint_scan.cpp').read_text().split('int main(')[0];assert 'h==10' in c0;c0=c0.replace('h==10','h>=10')
c1=r'''
using P=array<int,3>;int det(P a,P b,P c){return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
int main(int ac,char**av){assert(ac==3);ifstream ch(av[1]);ofstream fo(av[2]);array<P,9>V;vector<Dec>decs;int all=0;for(int A=1;A<=3;A++)for(int B=1;A+B<=4;B++){int C=5-A-B;for(int u=0;u<=A;u++)for(int v=0;v<=B;v++)for(int w=0;w<=C;w++)if(u+v+w==2){for(int s=0;s<64;s++){Dec d{};for(int j=0;j<6;j++)d.m[2*j+(s>>j&1)]=1;d.m[12]=u;d.m[13]=A-u;d.m[14]=v;d.m[15]=B-v;d.m[16]=w;d.m[17]=C-w;decs.push_back(d);}}}
 map<int,int>counts,H,NH;int ci=-1;while(ch>>V[0][0]){ci++;for(int j=1;j<27;j++)ch>>V[j/3][j%3];T q{};for(int i=0;i<9;i++)for(int j=0;j<9;j++)for(int k=0;k<9;k++)q[i][j][k]=sign0(det(V[i],V[j],V[k]));vector<M>A;set<M>axes;auto save=[&](M t){M u=t;for(auto&x:u)for(int&y:x)y=-y;axes.insert(min(t,u));};for(int i=0;i<9;i++){save(q[i]);for(int j=0;j<9;j++)if(i!=j)for(int ss:{-1,1}){M t{};for(int x=0;x<9;x++)for(int y=0;y<9;y++)t[x][y]=sign0(2*q[i][x][y]+ss*q[j][x][y]);save(t);}}
 for(P p:vector<P>{{1,0,0},{0,1,0},{-1,1,0}}){M t{};for(int i=0;i<9;i++)for(int j=0;j<9;j++)t[i][j]=sign0(det(p,V[i],V[j]));save(t);}A.assign(axes.begin(),axes.end());
 vector<array<int,3>>shorts;for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int k=j+1;k<9;k++)if(!q[i][j][k]){int t=0;while(!q[i][j][t])t++;for(int s:{-1,1})shorts.push_back({2*i+(s*q[j][k][t]<0),2*j+(s*q[k][i][t]<0),2*k+(s*q[i][j][t]<0)});}
 int di=-1;for(Dec&d:decs){di++;all++;int h=0;for(int i=0;i<9;i++)h+=d.m[2*i]*d.m[2*i+1];for(auto[i,j,k]:shorts)h+=d.m[i]*d.m[j]*d.m[k];if(h<10){counts[-1]++;continue;}d.h=h;vector<int>C;int r=width(0,0,0,q,d,A,C);counts[r]++;if(r==5){H[h]++;NH[C.size()]++;fo<<ci<<" "<<di<<" 0 ";for(int x:d.m)fo<<char('a'+x);fo<<" "<<C.size()<<" "<<h;for(int c:C)fo<<" "<<c;fo<<"\n";}}
 }cout<<"PASS all actual 9-direction affine-triangle charts with a six-line and >=1 intersection on actual direction "<<ci+1<<" global-reversal decorations "<<decs.size()<<" per chart, raw "<<all<<" status";for(auto[k,v]:counts)cout<<" "<<k<<":"<<v;cout<<" retained by shorts";for(auto[k,v]:H)cout<<" "<<k<<":"<<v;cout<<" by total circuits";for(auto[k,v]:NH)cout<<" "<<k<<":"<<v;cout<<endl;}
'''
if __name__=='__main__':
 (D/'scan.cpp').write_text(c0+c1);subprocess.run(['g++','-O3','-std=c++17',D/'scan.cpp','-o','/tmp/ico_9sixscan'],check=True);subprocess.run(['/tmp/ico_9sixscan',D/'coords.dat',D/'survive.dat'],check=True)
