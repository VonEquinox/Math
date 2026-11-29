from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent;D=h/'nine_fiveline'
base=(h/'nine_disjoint_scan.cpp').read_text().split('int main(')[0].replace('h==10','h>=10')
main=r'''
vector<Dec>ds;int m[18];void gen(int i,int s,int z){if(i==9){if(s)return;
 for(int j=0;j<9;j++)if(m[2*j]!=m[2*j+1]){if(m[2*j]<m[2*j+1])return;break;}Dec d{};d.z=z;d.h=z;for(int i=0;i<18;i++)d.m[i]=m[i];for(int j=0;j<9;j++)d.h+=m[2*j]*m[2*j+1];ds.push_back(d);return;}
 for(int n=1;n<=s-(8-i);n++)for(int u=0;u<=n;u++){m[2*i]=u;m[2*i+1]=n-u;gen(i+1,s-n,z);}}
int main(int ac,char**av){assert(ac==3);ifstream ch(av[1]);ofstream fo(av[2]);for(int z=0;z<=2;z++)gen(0,11-z,z);vector<unsigned char>B;for(auto&d:ds)B.push_back(d.h);
 vector<vector<unsigned char>>L;vector<array<int,3>>T3;for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int k=j+1;k<9;k++){T3.push_back({i,j,k});for(int u:{0,1})for(int v:{0,1}){vector<unsigned char>z;for(auto&d:ds){auto&m=d.m;z.push_back(m[2*i]*m[2*j+u]*m[2*k+v]+m[2*i+1]*m[2*j+(u^1)]*m[2*k+(v^1)]);}L.push_back(move(z));}}
 int ci,old,nz,rich,nch=0;long long cnt=0;map<int,long long>stats,HS,NS;while(ch>>ci>>old>>nz>>rich){assert(ci==nch++);T q{};for(auto[i,j,k]:T3){int v;ch>>v;q[i][j][k]=q[j][k][i]=q[k][i][j]=v;q[j][i][k]=q[k][j][i]=q[i][k][j]=-v;}
 vector<int>terms;set<int>flat;for(int t=0;t<84;t++){auto[i,j,k]=T3[t];if(q[i][j][k])continue;int p=0;while(!q[i][j][p])p++;int x=q[j][k][p],y=q[k][i][p],z=q[i][j][p];terms.push_back(4*t+2*(x!=y)+(x!=z));}
 auto sig=B;for(int t:terms)for(int i=0;i<(int)ds.size();i++)sig[i]+=L[t][i];vector<M>A;set<M>X;auto save=[&](M a){auto b=a;for(auto&r:b)for(int&x:r)x=-x;X.insert(min(a,b));};
 for(int i=0;i<9;i++){save(q[i]);for(int j=0;j<9;j++)if(i!=j)for(int s:{-1,1}){M a{};for(int b=0;b<9;b++)for(int c=0;c<9;c++)a[b][c]=sign0(2*q[i][b][c]+s*q[j][b][c]);save(a);}}A.assign(X.begin(),X.end());
 int fr=0;for(int di=0;di<ds.size();di++){cnt++;int h=sig[di];if(h<10){stats[-1]++;continue;}Dec d=ds[di];d.h=h;vector<int>C;int r=width(0,0,0,q,d,A,C);stats[r]++;if(r!=5)continue;HS[h]++;NS[C.size()]++;fr++;fo<<ci<<" "<<di<<" "<<d.z<<" ";for(int x:d.m)fo<<char('a'+x);fo<<" "<<C.size()<<" "<<d.h;for(int u:C)fo<<" "<<u;fo<<"\n";}if(nch%50==0)cout<<"chart "<<nch<<" survivors "<<stats[5]<<endl;}
 cout<<"PASS all nine-direction exactly-five-on-line and three or more rich lines sign charts "<<nch<<" choices/z/signed slots "<<ds.size()<<" after global sign; candidates "<<cnt<<" status";for(auto[k,v]:stats)cout<<" "<<k<<":"<<v;cout<<" left by short";for(auto[k,v]:HS)cout<<" "<<k<<":"<<v;cout<<" and by size";for(auto[k,v]:NS)cout<<" "<<k<<":"<<v;cout<<endl;}
'''
if __name__=='__main__':
 f=D/'scan.cpp';f.write_text(base+main);e='/tmp/ico_9fiveL';subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,D/'charts.dat',D/'survive.dat'],check=True)
