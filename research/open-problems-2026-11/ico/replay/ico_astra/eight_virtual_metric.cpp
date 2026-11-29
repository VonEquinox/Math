#include<bits/stdc++.h>
using namespace std;using Mat=array<array<signed char,8>,8>;using T=array<Mat,8>;int sn(int x){return(x>0)-(x<0);}int bc(int x){return __builtin_popcount(x);}struct Row{int id,z;string mult;vector<int>shorts;};int main(int ac,char**av){assert(ac==6);ifstream cf(av[1]),raw(av[2]),prov(av[3]),sel(av[4]);ofstream out(av[5]);int id,a,b,c,d,ci,z,N,h;vector<T>CH;while(cf>>id>>a>>b>>c>>d){assert(int(CH.size())==id);CH.emplace_back();auto&q=CH.back();for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){int s;cf>>s;q[i][j][k]=q[j][k][i]=q[k][i][j]=s;q[i][k][j]=q[k][j][i]=q[j][i][k]=-s;}}
 set<int>S;while(sel>>id)S.insert(id);map<int,vector<Row>>rows;string l,m,ss;int cj,zj,Nj,hj,raws=0;while(getline(raw,l)){prov>>id>>cj>>zj>>ss>>Nj>>hj;if(!S.count(id))continue;istringstream f(l);f>>ci>>z>>m>>N>>h;assert(ci==cj&&z==zj&&N==Nj&&h==hj&&m==ss);vector<int>H;for(int i=0,u;i<N;i++){f>>u;if(bc(u)<=3)H.push_back(u);}assert((int)H.size()==h);rows[ci].push_back({id,z,m,move(H)});raws++;}
 map<int,pair<int,int>>res;long long VT=0,orders=0;
 for(auto&[g,R]:rows){auto&q=CH[g];map<int,pair<int,int>>L;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++){int f=0;for(int i=0;i<8;i++)if(!q[a][b][i])f|=1<<i;L.emplace(f,pair{a,b});}
 vector<vector<Mat>>menus;for(auto [A,p]:L)for(auto [B,v]:L)if(A<B&&!(A&B)){
 auto[a,b]=p;auto[c,d]=v;int sx[8],sy[8],u[8],n=0;for(int i=0;i<8;i++){sx[i]=q[c][d][i]*q[c][d][a];sy[i]=q[a][b][i]*q[a][b][c];assert(sx[i]||sy[i]);if(sx[i]&&sy[i])u[n++]=i;}assert(n<=4);
 // Both anchors give literal quotient coordinates via two defining linear forms. In a chart take x= +/-1 except on the y-axis. Rank every unknown |y/x| with ties allowed.
 auto bound=[](int p,int q,int r){return p==-q&&p!=0||sn(p+q)==r;};int f0=q[a][b][c];int o0=-q[b][c][d]*q[a][a][c]+q[a][c][d]*q[b][a][c];assert(o0);int ch=sn(o0);set<Mat>stack;int maxN=1;for(int i=0;i<n;i++)maxN*=n;
 for(int code=0;code<maxN;code++){int y[8];copy(sy,sy+8,y);int rr=code;for(int j=0;j<n;j++){y[u[j]]*=1+rr%n;rr/=n;}Mat t{};bool ok=1;for(int i=0;i<8&&ok;i++)for(int j=0;j<i;j++){
 int det=sn(sx[i]*y[j]-sx[j]*y[i]);int sign3=det*ch;
 if(!bound(q[a][c][d]*q[b][i][j],-q[b][c][d]*q[a][i][j],sign3)||!bound(q[a][b][d]*q[c][i][j],-q[a][b][c]*q[d][i][j],sign3)){ok=0;break;}t[i][j]=det;t[j][i]=-det;}if(ok)stack.insert(t);}
 if(stack.empty()){cerr<<"angular lower oriented chirotype no possible localization "<<g<<" "<<A<<" "<<B<<endl;}menus.emplace_back(stack.begin(),stack.end());VT++;orders+=stack.size();
 }sort(menus.begin(),menus.end(),[](auto&a,auto&b){return a.size()<b.size();});for(auto&r:R){int sg[11]{},x[11],n=r.z;for(int j=0;j<r.z;j++)x[j]=-1;for(int i=0;i<16;i++)for(int j='a';j<r.mult[i];j++)x[n]=i/2,sg[n++]=1-2*(i%2);assert(n==11);bool dead=0;
 for(auto&menu:menus){bool some=false;for(auto&D:menu){int t[11][11]{};for(int i=r.z;i<11;i++)for(int j=r.z;j<11;j++)t[i][j]=D[x[i]][x[j]]*sg[i]*sg[j];int cap=r.z,away=0;
 for(int w:r.shorts){int ranks[3],nr=0;for(int i=r.z;i<11;i++)if((w>>i&1)&&find(ranks,ranks+nr,x[i])==ranks+nr)ranks[nr++]=x[i];if(nr<2||D[ranks[0]][ranks[1]])away++;}
 int req=away<=3?20:18;for(int i=r.z;i<11;i++)for(int j=r.z;j<i;j++)if(!t[i][j]){int k=r.z;while(k<11&&!t[i][k])k++;assert(k<11&&t[j][k]);cap+=t[i][k]!=t[j][k];}
 for(int i=r.z;i<11&&cap<req;i++)for(int j=r.z;j<i;j++)for(int k=r.z;k<j;k++)cap+=t[i][j]&&t[i][j]==t[j][k]&&t[j][k]==t[k][i];if(cap>=req){some=true;break;}}
 if(!some){dead=1;break;}}auto&o=res[r.id];o.first++;o.second+=dead;}
 }int whole=0,par=0;for(auto[i,p]:res){auto[n,e]=p;int te=n==e;whole+=te;par+=e&&!te;out<<i<<" "<<te<<" "<<n<<" "<<e<<"\n";}assert(S.size()==res.size());cout<<"PASS anchor-normal quotient angular weak orders (ties included) "<<orders<<" / "<<VT<<" virtual charts; physically undecided source ids "<<S.size()<<" raw "<<raws<<" newly completely excluded "<<whole<<" partly excluded "<<par<<endl;}
