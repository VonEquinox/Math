"""Generate a raw-support-only independent terminal replay from the W atlas driver."""
from pathlib import Path
p=Path(__file__).resolve().parent
ss=(p/'concurrent_two_big_transverse_physical.cpp').read_text()
a,b=ss.index('bool testmain('),ss.index('using W=uint64_t;')
ss=ss[:a]+r'''struct Role{B s,p,q;}; // allowed rows, required positive rows, eligible circuits
long long visit=0,matchings=0;
bool couple(const Ch&h,const vector<Role>&R,array<B,10> const&U,const array<B,10>&nzero,B picked,B todo){
 ++visit;
 if(!todo)return true;
 int small=N+1,rr=-1;B opts=0;
 for(B z=todo;z;z&=z-1){
  int i=fst(z);B m=0;
  for(B q=R[i].q&~picked;q;q&=q-1){
   int c=fst(q);B cov=0;bool ok=true;
   for(B u=h.sup[c];u;u&=u-1){
    int k=fst(u);auto a=trim(U[k]&R[i].s,nzero[k]);
    if(!a){ok=false;break;}
    cov|=a;
   }
   if(ok&&!(R[i].p&~cov))m|=1u<<c;
  }
  int n=pc(m);if(!n)return false;
  if(n<small){small=n;rr=i;opts=m;}
 }
 for(B z=opts;z;z&=z-1){
  int c=fst(z);auto V=U;
  for(B u=h.sup[c];u;u&=u-1){int j=fst(u);V[j]=trim(V[j]&R[rr].s,nzero[j]);}
  if(couple(h,R,V,nzero,picked|(z&-z),todo^(1u<<rr)))return true;
 }
 return false;
}
bool partition(const Ch&h,const vector<vector<vector<Role>>>&G0,int t,int d,vector<Role>&R,array<B,10> const&U,const array<B,10>&nz){
 vector<B>J;for(auto e:R)J.push_back(e.q);
 if(!match(J))return false;
 if(t==(int)G0.size()){
   ++matchings;return couple(h,R,U,nz,0,(1u<<R.size())-1);
 }
 for(const auto&S:G0[t]){
  int e=int(S.size())-1;
  if(e>d)continue;
  for(auto r:S)R.push_back(r);
  if(partition(h,G0,t+1,d-e,R,U,nz))return true;
  R.resize(R.size()-S.size());
 }
 return false;
}
bool testmain(const Ch&h,int b,const array<Opt,4>&V,B Fin,const array<B,10>&U0){
 array<B,10> nz{};
 for(int i=0;i<10;i++)for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))nz[i]|=V[k].m;
 auto make=[&](B s,B must,int f)->Role{
  B can=0;
  for(B k=h.ok[f];k;k&=k-1){
   int c=fst(k);B cov=0;bool ok=true;
   for(B u=h.sup[c];u;u&=u-1){
    int j=fst(u);B r=trim(U0[j]&s,nz[j]);if(!r){ok=false;break;}cov|=r;
   }
   if(ok&&!(must&~cov))can|=1u<<c;
  }
  return {s,must,can};
 };
 vector<B> X{0};append_subsets(X,Fin,0,d);
 for(B e:X){
  int f[30]={};vector<Role>R;
  bool ok=true;
  for(int i=0;i<4&&ok;i++)for(B z=V[i].m;z;z&=z-1){
   int j=fst(z);
   if(e>>j&1){
    Role a=make(Cols[j],0,1<<i);
    if(!a.q){ok=false;break;}R.push_back(a);
   }else for(B x=G[j];x;x&=x-1)f[fst(x)]|=1<<i;
  }
  if(!ok)continue;
  int spare=d-pc(e);vector<vector<vector<Role>>> G0;
  for(int j=0;j<n0;j++)if(j!=b){
   B s=Inv[j],must=j<ne?s:0;
   if(j>=ne||!spare||pc(f[j])<=1){
    Role a=make(s,must,f[j]);if(!a.q){ok=false;break;}R.push_back(a);
   }else{
    vector<vector<Role>> O;
    for(const auto &p:parts[f[j]]){
     if(p.size()>size_t(spare+1))continue;
     vector<Role> Z;
     for(int g:p){Role a=make(s,must,g);if(!a.q)break;Z.push_back(a);}
     if(Z.size()==p.size())O.push_back(Z);
    }
    if(O.empty()){ok=false;break;}G0.push_back(O);
   }
  }
  if(ok&&partition(h,G0,0,spare,R,U0,nz))return true;
 }
 return false;
}

'''+ss[b:]
a=ss.index(' cin>>n;\n for(idx=0;',ss.index('int main(){'));b=ss.index('\n cerr<<"final physical spectra',a)
ss=ss[:a]+r''' cin>>n;
 vector<vector<array<int,6>>> key(n);
 int m;cin>>m;
 for(int i=0;i<m;i++){
  int a;cin>>a;array<int,6>x;for(int &v:x)cin>>v;key[a].push_back(x);
 }
 for(idx=0;idx<n;idx++){
  int m;cin>>w>>N>>d>>n0>>ne>>m;vector<int>B0(m);for(int&i:B0)cin>>i;
  for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;for(int i=0;i<n0;i++)cin>>Inv[i];
  for(auto v:key[idx]){
   int id=v[0],b=v[1];assert(C[id].N==N);array<Opt,4>W{};
   for(int k=0;k<4;k++)W[k].m=v[k+2];
   array<B,10>U0;U0.fill(~0u);
   B FF=0;for(auto a:W)FF|=a.m;
   if(testmain(C[id],b,W,internal(FF),U0)){
    ++live;cout<<idx<<" "<<w<<" "<<N<<" "<<d;for(int x:v)cout<<" "<<x;cout<<"\n";
   }
  }
 }
 cerr<<"exact support shared raw row boxes, chart/role keys "<<m<<" feasible role Hall assignments "
     <<matchings<<" coupled nodes "<<visit<<" live "<<live<<"\n";
'''+ss[b:]
(p/'concurrent_two_big_transverse_deep.cpp').write_text(ss)
py=(p/'concurrent_two_big_transverse_physical.py').read_text()
py=py.replace('for U in I:Z0.extend(U)',"""K0=[tuple(map(int,s.split()))for s in (ME/f'concurrent_two_big_transverse_physical{Ptag}_candidates.dat').open() if s.strip()]
Z0.append(len(K0))
for i,w,n,d,j,b,f,g,h,k in K0:Z0.extend((i,j,b,f,g,h,k))
for U in I:Z0.extend(U)""").replace("ME/'concurrent_two_big_transverse_physical.cpp'","ME/'concurrent_two_big_transverse_deep.cpp'").replace("(ME/f'concurrent_two_big_transverse_physical{Ptag}_candidates.dat').open('w')","(ME/f'concurrent_two_big_transverse_deep{Ptag}_candidates.dat').open('w')")
(p/'concurrent_two_big_transverse_deep.py').write_text(py)
