// Exact private alternating path products; all golden slack quotients are 2^a sqrt(5)^b phi^c. Long paths and multi-label cell capacities at rollback cost.
using BI=mpz_class;
struct EX{int a=0,b=0,c=0;bool operator==(const EX&o)const{return a==o.a&&b==o.b&&c==o.c;}};EX ad(EX a,EX b){return {a.a+b.a,a.b+b.b,a.c+b.c};}EX ng(EX a){return{-a.a,-a.b,-a.c};}EX su(EX a,EX b){return ad(a,ng(b));}
struct Qe{BI a,b;};Qe qmul(Qe x,Qe y){return {x.a*y.a+x.b*y.b,x.a*y.b+x.b*y.a+x.b*y.b};}Qe qpw(Qe x,int n){Qe r{1,0};while(n){if(n&1)r=qmul(r,x);n>>=1;if(n)x=qmul(x,x);}return r;}
int qsg(BI a,BI b){BI x=2*a+b,y=b;if(x==0)return (y>0)-(y<0);if(y==0||(x>0)==(y>0))return (x>0)?1:-1;BI s=x*x-5*y*y;return (x>0?1:-1)*((s>0)-(s<0));}
EX pathS[1024],pt[11][64];int parP[11][64];M memP[11][64];struct Uj{int k,p,q;M old;};vector<Uj>apH;map<tuple<int,int,int>,int>apCache;bool apOn=false,apPrint=false;long long pathCycles=0,pathZero=0,pathOver=0,pathQuota=0,pathEdges=0,pathForce=0;
int apQuota(EX s){auto key=make_tuple(s.a,s.b,s.c);auto it=apCache.find(key);if(it!=apCache.end())return it->second;Qe v=qmul(qpw({-1,2},abs(s.b)),qpw(s.c>=0?Qe{0,1}:Qe{-1,1},abs(s.c)));BI d=1;if(s.b<0)for(int t=0;t< -s.b;t++)d*=5;if(s.a>=0){v.a<<=s.a;v.b<<=s.a;}else d<<=(-s.a);int result;if(qsg(v.a-d,v.b)>0)result=scaleQ+1;else{int lo=0,hi=scaleQ+1;while(lo+1<hi){int m=(lo+hi)/2;if(qsg(v.a*scaleQ-BI(m)*d,v.b*scaleQ)>=0)lo=m;else hi=m;}result=lo;}apCache.emplace(key,result);return result;}
void apRead(){ifstream g(string("/tmp/ico_pathexp")+to_string(n)+".dat");int N,H;g>>N>>H;assert(N==n&&H==nof);for(int i=0;i<n*nof;i++)g>>pathS[i].a>>pathS[i].b>>pathS[i].c;assert(g);}
void apReset(){apH.clear();for(int k=0;k<11;k++)for(int i=0;i<n+nof;i++){parP[k][i]=i;pt[k][i]=EX{};memP[k][i]=bit(i);}}
int apFind(int k,int i,EX&r){r=EX{};while(parP[k][i]!=i){r=ad(r,pt[k][i]);i=parP[k][i];}return i;}
void apUndo(int h){while(apH.size()>h){auto[k,p,q,z]=apH.back();apH.pop_back();parP[k][p]=p;pt[k][p]=EX{};memP[k][q]=z;}}
bool apEdge(int r,int col,int k){
 EX s=pathS[r*n+col];assert(s.a!=999);int c0=nof+col;EX a,b;int p=apFind(k,r,a),q=apFind(k,c0,b);EX delta=ad(s,su(b,a));if(p==q){if(delta==EX{})return true;pathCycles++;return false;}
 if(sz(memP[k][p])>sz(memP[k][q])){swap(p,q);delta=ng(delta);}M L=memP[k][p],R=memP[k][q];apH.push_back({k,p,q,R});parP[k][p]=q;pt[k][p]=delta;memP[k][q]|=L;pathEdges++;
 for(M l=L;l;l&=l-1){int i=__builtin_ctzll(l);for(M rr=R;rr;rr&=rr-1){int j=__builtin_ctzll(rr);if((i<nof)==(j<nof))continue;int h0=min(i,j),v=max(i,j)-nof,h=h0*n+v;EX t=pathS[h];if(t.a==999){pathZero++;return false;}
  EX aa,bb;apFind(k,h0,aa);apFind(k,nof+v,bb);EX ex=su(su(aa,bb),t);int quota=apQuota(ex);if(quota>scaleQ){pathOver++;return false;}if(h==r*n+col)continue;pathForce++;if(!putQ(h,k,quota)){pathQuota++;if(!apPrint){apPrint=true;cerr<<"private-path joint overdraw cell "<<h0<<":"<<v<<" label "<<k<<" ratio expo "<<ex.a<<","<<ex.b<<","<<ex.c<<" instance "<<typeNow<<" assignment ";for(int jj=0;jj<n;jj++)if(chosen[jj]>=0)cerr<<jj<<":"<<c[chosen[jj]]<<",";cerr<<endl;}return false;}
 }}
 return true;}
