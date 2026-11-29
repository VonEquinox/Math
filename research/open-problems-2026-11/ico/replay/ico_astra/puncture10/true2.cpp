/* Necessary face-subset recognition with surplus dictionary elements. No genericity assumptions in this face-only test.
 C++ finite backtracking, label subsets are actual circuits, global H acts solely on target labels.
 Input (n,#faces,face masks, #types, per-type circuit masks and verified swap permutations). */
#include <bits/stdc++.h>
using namespace std;using M=uint64_t;M bit(int i){return 1ull<<i;}int sz(M m){return __builtin_popcountll(m);}
M geo[32][32][32],allowed[64],nearby[2048];bool geom0=true;int father0[11];int rootx(int i){while(father0[i]!=i)i=father0[i];return i;}int n,N,F,Fac[100],tarSz[100],chosen[40],c[64],member[40][100],dif;M tar[100],in[2048],all,unused,byF[100],unperm[64];int un[100];vector<int>inc[40];vector<vector<int>>gens;long long nodes,limit0;bool timeout0,reduce0=true;
// For a true 2-face and four retained circuits, store the unique intersecting closed diagonals.
M diagTarget[32][32][32],dPart[64][64][64][3];bool doCyclic=false;long long nd4=0,ncyc=0;
int chordix[32][32],cx[496][496],gl[165],gp[165];bool inT[165],concur=false;vector<int>sl[64][64];int prunedCone=0,prunedMeet=0;bool unknownChord[496]{};bool putline(int T,int l){if(unknownChord[l])return true;if(gl[T]<0){gl[T]=l;return true;}if(gl[T]==l)return true;int x=cx[gl[T]][l];if(!x){prunedMeet++;return false;}if(inT[T]&&x<0){prunedCone++;return false;}x=abs(x);if(gp[T]<0){gp[T]=x;return true;}if(gp[T]!=x){prunedMeet++;return false;}return true;}
M domain(int t,M used){
 M av=unused&~used; if(geom0)for(M z=av;z;z&=z-1){int i=__builtin_ctzll(z);if(!(allowed[i]&bit(t)))av^=bit(i);}
 for(int i=0;i<F;i++)if(!member[t][i])av&=~in[un[i]];
 if(!av)return 0;
 for(int i:inc[t]){
  M out=used^byF[i];int v=un[i];
  for(M z=av;z;z&=z-1){int s=__builtin_ctzll(z);M h=in[v|c[s]];if((h&out)||sz(h)>tarSz[i]+dif)av^=bit(s);}
  if(!av)return 0;
 }
 return av;
}
bool rec(M used,M pending){
 if(++nodes>limit0){timeout0=true;return false;}if(!pending)return true;int target=-1;M d=0,uni=0;int best=1000;
 for(M t0=pending;t0;t0&=t0-1){int t=__builtin_ctzll(t0);M av=domain(t,used);if(!av)return false;uni|=av;int k=sz(av);if(k<best){best=k;d=av;target=t;}}
 if(sz(uni)<sz(pending))return false;
 // Simple Hall necessary condition on vertex domains for every clique of two/three identical-size domains.
 if(reduce0&&sz(d)>1){
  for(const auto &p:gens){
   bool fixes=true;for(M u=used;u;u&=u-1){int i=__builtin_ctzll(u);if(p[i]!=i){fixes=false;break;}}
   if(!fixes)continue;for(M u=(all^unused);u;u&=u-1){int i=__builtin_ctzll(u);if(unused&bit(p[i])){fixes=false;break;}}
   if(!fixes)continue;
   for(M v=d;v;v&=v-1){int i=__builtin_ctzll(v);int j=p[i];if(j<i&&(d&bit(j)))d^=bit(i);}
  }
 }
 int lsave[165],psave[165];if(concur){copy(gl,gl+165,lsave);copy(gp,gp+165,psave);}int save[100];M saveAllow[64];if(geom0)copy(allowed,allowed+N,saveAllow);for(M z=d;z;z&=z-1){int s=__builtin_ctzll(z);chosen[target]=s;
  for(int f:inc[target]){save[f]=un[f];un[f]|=c[s];byF[f]|=bit(s);}
  if(geom0){for(int i=0;i<n;i++)if(i!=target&&chosen[i]>=0)for(int j=0;j<i;j++)if(j!=target&&chosen[j]>=0){int u=c[s]|c[chosen[i]]|c[chosen[j]];if(!nearby[u])continue;M pl=geo[target][i][j];for(M k=nearby[u]&~used&~bit(s);k;k&=k-1)allowed[__builtin_ctzll(k)]&=pl;
 if(doCyclic){auto parts=dPart[s][chosen[i]][chosen[j]];M maps[3]={diagTarget[target][i][j],diagTarget[target][j][i],diagTarget[i][j][target]};for(int z=0;z<3;z++)for(M k=parts[z]&~used&~bit(s);k;k&=k-1){M &x=allowed[__builtin_ctzll(k)];if(x&~maps[z])ncyc++;x&=maps[z];}}}}
  bool ok=true;if(concur){for(int i=0;i<n&&ok;i++)if(i!=target&&chosen[i]>=0){int e=chordix[i][target];for(int T:sl[s][chosen[i]])if(!putline(T,e)){ok=false;break;}}}
  if(ok&&rec(used|bit(s),pending^bit(target)))return true;
  for(int f:inc[target]){un[f]=save[f];byF[f]^=bit(s);}
  if(concur){copy(lsave,lsave+165,gl);copy(psave,psave+165,gp);}if(geom0)copy(saveAllow,saveAllow+N,allowed);chosen[target]=-1;if(timeout0)return false;
 }
 return false;
}
int main(int argc,char**argv){limit0=argc>1?stoll(argv[1]):100000;cin>>n>>F;for(int i=0;i<F;i++){cin>>tar[i];tarSz[i]=sz(tar[i]);for(int t=0;t<n;t++)if((member[t][i]=(tar[i]>>t)&1))inc[t].push_back(i);}int nq;cin>>nq;while(nq--){int q[4];for(auto &v:q)cin>>v;sort(q,q+4);do{geo[q[0]][q[1]][q[2]]|=bit(q[3]);}while(next_permutation(q,q+4));}geom0=argc<3||atoi(argv[2]);concur=argc>2&&atoi(argv[2])>=2;doCyclic=argc>2&&atoi(argv[2])>=3;
 if(concur){ifstream fi("/tmp/ico_chords32.dat");int p,k,m;fi>>p>>k>>m;assert(p==n&&k==n*(n-1)/2);int t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)chordix[i][j]=chordix[j][i]=t++;while(m--){int a,b,x;fi>>a>>b>>x;cx[a][b]=cx[b][a]=x;}assert(fi);for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(i==1||i==3||j==1||j==3)unknownChord[chordix[i][j]]=true;if(doCyclic){
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)if(i!=j&&i!=k&&j!=k)for(int h=0;h<n;h++)if(i!=h&&j!=h&&k!=h&&(unknownChord[chordix[i][j]]||unknownChord[chordix[k][h]]||cx[chordix[i][j]][chordix[k][h]]>0))diagTarget[i][j][k]|=bit(h);
 }}
 int nt;cin>>nt;
 for(int m=0;m<nt;m++){string id;int gs;cin>>id>>N;for(int i=0;i<N;i++)cin>>c[i];cin>>gs;gens.assign(gs,vector<int>(N));for(auto&p:gens)for(int&i:p)cin>>i;all=bit(N)-1;dif=N-n;for(int a=0;a<11;a++)father0[a]=a;
 int nonzero=2047;for(int i=0;i<N;i++){if(sz(c[i])==1)nonzero^=c[i];if(sz(c[i])==2){int a=__builtin_ctz(c[i]),b=__builtin_ctz(c[i]^(1<<a));father0[rootx(a)]=rootx(b);}}
 int rank0[2048];for(int k=0;k<2048;k++){cin>>rank0[k];M v=0;for(int j=0;j<N;j++)if((k&c[j])==c[j])v|=bit(j);in[k]=v;}
 for(int k=0;k<2048;k++){M h=0;if(sz(k)<=5)for(int l=0;l<N;l++){int j=k|c[l];if(sz(j)<=3+rank0[j])h|=bit(l);}nearby[k]=h;}
  nd4=ncyc=0;
 if(doCyclic){for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)fill(dPart[i][j][k],dPart[i][j][k]+3,0);
 for(int u=0;u<2048;u++)if(sz(u)<=5&&sz(in[u])>=4){M K=in[u];int v=0;for(M x=K;x;x&=x-1)v|=c[__builtin_ctzll(x)];if(v!=u||sz(u)-rank0[u]-1!=2)continue;
 vector<int>cycle;int first=__builtin_ctzll(K),last=-1,p=first;while(true){cycle.push_back(p);int nn=0,next=-1;for(M x=K&~bit(p);x;x&=x-1){int j=__builtin_ctzll(x),v=c[p]|c[j];if(sz(v)-rank0[v]-1==1){nn++;if(j!=last)next=j;}}
 assert(nn==2&&next>=0);last=p;p=next;if(p==first)break;assert(cycle.size()<sz(K));}assert(cycle.size()==sz(K));
 int m=cycle.size();for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int g=b+1;g<m;g++)for(int d=g+1;d<m;d++){
 int x[4]={cycle[a],cycle[b],cycle[g],cycle[d]},ord[4]={0,1,2,3};nd4++;do{int t=(ord[0]+2)%4;int z=ord[1]==t?0:ord[2]==t?1:2;dPart[x[ord[0]]][x[ord[1]]][x[ord[2]]][z]|=bit(x[ord[3]]);}while(next_permutation(ord,ord+4));}
 }}
  if(concur){
   bool indep[11][11]={},parallelUsed[11]={};bool unif=id.find('_')==string::npos;int maskT[165],numT=0;bool validT[165];
   for(int i=0;i<N;i++){if(sz(c[i])==2){for(int j=0;j<11;j++)if(c[i]&(1<<j))parallelUsed[j]=true;}if(sz(c[i])==3)for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)if((c[i]&(1<<a))&&(c[i]&(1<<b)))indep[a][b]=true;}
   for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)if(unif||(parallelUsed[a]&&parallelUsed[b]&&rootx(a)!=rootx(b)))indep[a][b]=true;
   for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int d=b+1;d<11;d++){int k=(1<<a)|(1<<b)|(1<<d);maskT[numT]=k;inT[numT]=in[k]!=0;validT[numT++]=indep[a][b]||indep[a][d]||indep[b][d];}
   for(int a=0;a<N;a++)for(int b=0;b<N;b++)sl[a][b].clear();
   for(int q=0;q<2048;q++)if(sz(q)==4&&sz(in[q])>=2)for(M v=in[q];v;v&=v-1){int i=__builtin_ctzll(v);for(M h=v&(v-1);h;h&=h-1){int j=__builtin_ctzll(h);for(int l=0;l<numT;l++)if(validT[l]&&(maskT[l]&q)==maskT[l]){sl[i][j].push_back(l);sl[j][i].push_back(l);}}}
   for(int i=0;i<N;i++)for(int j=0;j<N;j++){auto&h=sl[i][j];sort(h.begin(),h.end());h.erase(unique(h.begin(),h.end()),h.end());}
  }
  for(int md=0;md<1;md++){prunedCone=prunedMeet=0;bool yes=false;timeout0=false;nodes=0;int bound0=0;
   for(int a=0;a<=dif&&!yes&&!timeout0;a++){unused=all^((bit(a))-1);dif=N-n-a;for(int t0:vector<int>{0,1,4,5,8,9,11,16,17,18,24,27}){if(yes||timeout0)break;fill(un,un+F,0);fill(byF,byF+F,0);fill(chosen,chosen+n,-1);
     fill(gl,gl+165,-1);fill(gp,gp+165,-1);fill(allowed,allowed+N,bit(n)-1);chosen[t0]=a;for(int f:inc[t0]){un[f]=c[a];byF[f]=bit(a);}
     // lower-index slots are forced omitted. in[...] still contains them, so exact effective budgets in this implementation count all surplus, not reduced a.
     dif=N-n;yes=rec(bit(a),(bit(n)-1)^bit(t0));}
    dif=N-n;
   }
   cout<<id<<" n,circuits "<<n<<" "<<N<<" branches "<<nodes<<" projective-rejections "<<prunedMeet<<" inadmissible-intersections "<<prunedCone<<" cyclic-quads "<<nd4<<" cyclic-mask-trims "<<ncyc<<" "<<(timeout0?"OPEN":yes?"FOUND":"NONE")<<endl;if(yes){cout<<"assignment "<<id;for(int i=0;i<n;i++)cout<<" "<<c[chosen[i]];cout<<endl;}
  }
 }
}
