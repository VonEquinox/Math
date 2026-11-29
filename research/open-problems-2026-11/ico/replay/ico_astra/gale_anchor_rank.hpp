// All inner target homogeneous edge vectors of every fixed independent (c-1)-anchor must form one common projective drawing of its whole graph. Nonzero edge scales must solve every cycle simultaneously.
constexpr int ARP=65521;int ARpoints[32][4],ARinv[ARP],arCod=2;bool arOn=false,arPrinted=false;long long arChecks=0,arFail=0;
struct ARg{vector<array<int,3>>edges;};vector<ARg>arGraphs;vector<int>arByCode[64];
void arRead(){ifstream f(string("/tmp/ico_modpoints")+to_string(n)+".dat");int nn,p,g;f>>nn>>p>>g;assert(f&&nn==n&&p==ARP);for(int i=0;i<n;i++){for(int j=0;j<3;j++)f>>ARpoints[i][j];ARpoints[i][3]=1;}assert(f);ARinv[1]=1;for(int i=2;i<ARP;i++)ARinv[i]=ARP-(int64_t(ARP/i)*ARinv[ARP%i])%ARP;}
void arSetup(){arChecks=arFail=0;arGraphs.clear();for(auto&z:arByCode)z.clear();for(int u=0;u<2048;u++)if(sz(u)==arCod-1){ARg G;int h=arGraphs.size();for(int i=0;i<N;i++)if(sz(c[i])==arCod+1&&(c[i]&u)==u){int w=c[i]^u,a=__builtin_ctz(w),b=__builtin_ctz(w^(1<<a));G.edges.push_back({a,b,i});arByCode[i].push_back(h);}arGraphs.push_back(move(G));}}
int arRank(unsigned(&A)[96][64],int m,int d){int rr=0;for(int c0=0;c0<d;c0++){int i=rr;while(i<m&&!A[i][c0])i++;if(i==m)continue;for(int j=c0;j<d;j++)swap(A[i][j],A[rr][j]);int s=ARinv[A[rr][c0]];for(int j=c0;j<d;j++)A[rr][j]=(uint64_t(A[rr][j])*s)%ARP;for(int a=rr+1;a<m;a++)if(A[a][c0]){int k=ARP-A[a][c0];for(int j=c0;j<d;j++)A[a][j]=(A[a][j]+uint64_t(k)*A[rr][j])%ARP;}rr++;if(rr==m)break;}return rr;}
bool arOne(int G,int newest){
 vector<array<int,3>> E;int NS=-1;for(auto z:arGraphs[G].edges)if(srcImage[z[2]]>=0){if(z[2]==newest)NS=E.size();E.push_back(z);}
 int m=E.size();if(m<6)return true;int f[11],ep[40];iota(f,f+11,0);iota(ep,ep+m,0);auto fr=[&](auto&&self,int a)->int{return f[a]==a?a:f[a]=self(self,f[a]);};auto er=[&](auto&&self,int a)->int{return ep[a]==a?a:ep[a]=self(self,ep[a]);};
 struct L{int v,j,s;};vector<L>T[11];struct Rel{int initial;vector<pair<int,int>> terms;};vector<Rel>C;
 for(int j=0;j<m;j++){auto[u,v,tag]=E[j];int a=fr(fr,u),b=fr(fr,v);
  if(a!=b){f[a]=b;T[u].push_back({v,j,1});T[v].push_back({u,j,-1});continue;}
  int pre[11],pe[11],sg[11],q[11],len=1;fill(pre,pre+11,-1);pre[v]=v;q[0]=v;for(int h=0;h<len&&pre[u]<0;h++)for(auto w:T[q[h]])if(pre[w.v]<0){pre[w.v]=q[h];pe[w.v]=w.j;sg[w.v]=w.s;q[len++]=w.v;}
  assert(pre[u]>=0);Rel z{j,{{j,1}}};for(int h=u;h!=v;h=pre[h]){z.terms.emplace_back(pe[h],sg[h]);ep[er(er,pe[h])]=er(er,j);}C.push_back(move(z));
 }
 if(C.size()<2)return true;assert(NS>=0);int bl=er(er,NS),id[40],d=0,k=0;fill(id,id+m,-1);for(int j=0;j<m;j++)if(er(er,j)==bl)id[j]=d++;for(auto&z:C)if(er(er,z.initial)==bl)k++;
 if(k<2||4*k<d)return true;arChecks++;unsigned A[96][64]={};int off=0;for(auto&z:C)if(er(er,z.initial)==bl){for(auto[j,s]:z.terms){int h=id[j],v=srcImage[E[j][2]];assert(h>=0);for(int a=0;a<4;a++)A[off+a][h]=s>0?ARpoints[v][a]:(ARP-ARpoints[v][a])%ARP;}off+=4;}
 assert(off==4*k&&off<=96);if(arRank(A,off,d)<d)return true;arFail++;
 if(!arPrinted){arPrinted=true;cerr<<"joint anchored cycle rank contradiction, anchor-id "<<G<<" block "<<d<<" edges, "<<k<<" independent cycles, rank "<<d<<", instance "<<typeNow<<" block-assignments ";for(int j=0;j<m;j++)if(id[j]>=0){auto[a,b,s]=E[j];cerr<<a<<":"<<b<<":"<<srcImage[s]<<":"<<c[s]<<",";}cerr<<endl;}
 return false;
}
bool arTest(int s){for(int h:arByCode[s])if(!arOne(h,s))return false;return true;}
