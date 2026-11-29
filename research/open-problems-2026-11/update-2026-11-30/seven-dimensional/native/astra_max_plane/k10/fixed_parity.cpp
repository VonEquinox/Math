// Fixed one or two maximal nonunit traces: all remaining traces are among the 462 unit atoms.
// Has no cutoff. Uses labelled 6-Walsh quotas and modular degree generation of excess, not exhaustive subsets first.
#define main prior_single_fixed_main
#include "../one_nonunit_high.cpp"
#undef main
void init_family(const vector<pair<int,Bv>>& fixed){
 fixedG.clear();for(int g=0;g<(int)pm.size();g++){bool ok=true;for(auto& s:fixed)for(int i=0;i<7;i++)if(s.second[i]!=s.second[permutations7[g][i]])ok=false;if(ok)fixedG.push_back(g);}
 fixedW={};for(auto &s:fixed)for(int m:split){int a=0;for(int i=0;i<7;i++)if(m>>i&1)a+=s.second[i];if(a!=s.first)continue;for(int h=0;h<64;h++)fixedW[h]+=pop(m&walsh[h])%2?-1:1;}
}

using U32=unsigned;int sh[21]{}, ts[128]{}, preD=0,mxcode=(1<<15)-1;array<unsigned char,1<<15> emin;
void initpar(){
 int z=0;for(int j=0;j<21;j++)if(!(edge[j]&64))sh[j]=1<<z++;
 for(int x:tr)for(int j=0;j<21;j++)if((edge[j]&x)==edge[j])ts[x]^=sh[j];
 emin.fill(99);for(unsigned x=0;x<(1u<<21);x++){int y=0,deg=0;for(auto v=x;v;v&=v-1){int j=__builtin_ctz(v);y^=sh[j];deg^=edge[j];}for(int j=0;j<21;j++)if(pop(edge[j]&deg)&1)y^=sh[j];emin[y]=min<int>(emin[y],pop(x));}
}
map<array<int,3>,vector<unsigned char>>reachable;
const vector<unsigned char>& get(int ev,int od,int mask){
 array<int,3>key{ev,od,mask};auto it=reachable.find(key);if(it!=reachable.end())return it->second;
 vector<unsigned char> v(1<<15);for(int i=0;i<(1<<15);i++)v[i]=((emin[i]&1)==0&&emin[i]<=ev)||((emin[i^mxcode]&1)==1&&emin[i^mxcode]<=od);
 int bs[15]{};for(int t:tr)if((t&mask)==t){int h=ts[t],k=h;while(k){int r=__builtin_ctz(k);if(!bs[r]){bs[r]=k;for(int y=0;y<(1<<15);y++){unsigned char u=v[y]|v[y^h];v[y]=v[y^h]=u;}break;}k^=bs[r];}}
 return reachable.emplace(key,move(v)).first->second;
}
void canonFix(const vector<pair<int,Bv>>&fixed){
 preD=0;for(auto&s:fixed)for(int m:split){int d=0;for(int i=0;i<7;i++)if(m>>i&1)d+=s.second[i];if(d!=s.first)continue;
 for(int j=0;j<21;j++){int pos=pop(edge[j]&m);if((pos==0&&pop(m)==2)||(pos==2&&pop(m)==3))preD^=sh[j];}}
}

R imR(const R&v,int g){R im;for(int x:v)im.push_back(sr[pm[g][split[x]]]);sort(im.begin(),im.end());return im;}
bool lead(const R&v,const vector<int>&gr){for(int g:gr)if(imR(v,g)<v)return false;return true;}
Bv imB(Bv t,int g){Bv u{};for(int k=0;k<7;k++)u[permutations7[g][k]]=t[k];return u;}
template<class F>void sparse(const F&fn){
 // singleton rows cost 10 and are included for budgets up to 29; all types have budget<=18 in this 10-cover problem.
 for(int ns=0;10*ns<=budget;ns++)for(int d=0;2*d<=budget-10*ns;d++){
   int q=budget-10*ns-2*d;
   set<R>pats{{}};for(int ix=0;ix<ns+d;ix++){set<R>nex;for(const R&v:pats)for(int rv=0;rv<63;rv++)if(pop(split[rv])==(ix<ns?1:2)){
    R p=v;p.push_back(rv);sort(p.begin(),p.end());R can=p;for(int g:fixedG)can=min(can,imR(p,g));nex.insert(can);
   }pats.swap(nex);}
   for(const R&ep:pats){
    vector<int> sg;for(int g:fixedG)if(imR(ep,g)==ep)sg.push_back(g);
    Bv bas{};int cap=-6*q;for(int i=0;i<7;i++){int chi=127^(1<<i);int h=-targetK-fixedW[wid[chi]]-q;for(int r:ep)h+=(pop(split[r]&chi)%2?-1:1);bas[i]=h;cap-=h;}
    map<Bv,array<int,2>>D;Bv a{},t{};
    for(int A=0;30*A<=cap;A++)for(int B=0;30*A+35*B<=cap;B++){
     if((cap-30*A-35*B)%10)continue;
     auto addA=[&](auto&&self,int i,int r)->void{if(i==6)a[6]=r;else {for(int z=0;z<=r;z++){a[i]=z;self(self,i+1,r-z);}return;}
      auto addt=[&](auto&&rec,int v,int sum,int shortfall)->void{
       if(v==7){if(sum==3*q){auto it=D.emplace(t,array<int,2>{-1,-1}).first;int L=B+(cap-30*A-35*B)/10;it->second[L&1]=max(it->second[L&1],L);}return;}int rem=-4*A-5*B-2*a[v]-bas[v];if(rem%2)return;
       for(int x=(rem%10+10)%10/2;x<=q&&x+sum<=3*q;x+=5){int need=(rem-2*x)/10;if(shortfall+max(0,-need)>B)continue;t[v]=x;rec(rec,v+1,sum+x,shortfall+max(0,-need));}
      };addt(addt,0,0,0);
     };addA(addA,0,A);
    }
    int mask0=preD^(((targetK+d)&1)?mxcode:0),de=0;
    for(int erow:ep){int x=split[erow];if(pop(x)==2){mask0^=sh[er[x]];de^=x;}}
    for(int j=0;j<21;j++)if(pop(edge[j]&de)&1)mask0^=sh[j];
    for(auto&dd:D){auto tv=dd.first;int Le=dd.second[0],Lo=dd.second[1];
     vector<int>st;bool ok=true;for(int g:sg){auto u=imB(tv,g);if(u<tv){ok=false;break;}if(u==tv)st.push_back(g);}if(!ok)continue;
     R r=ep;int parity=mask0;auto gen=[&](auto&&rec,Bv demand)->void{
      int available=0;for(int i=0;i<7;i++)if(demand[i])available|=1<<i;
      if(!get(Le,Lo,available)[parity])return;int left=accumulate(demand.begin(),demand.end(),0)/3;
      if(!left){R p=r;sort(p.begin(),p.end());if(lead(p,st))fn(p);return;}
      if(*max_element(demand.begin(),demand.end())>left)return;int v=-1;for(int i=0;i<7;i++)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
      vector<int>op;for(int h:tr)if(h>>v&1){bool ok=true;for(int i=0;i<7;i++)if(h>>i&1&&!demand[i])ok=0;if(ok)op.push_back(h);}
      auto star=[&](auto&&s,int start,Bv a)->void{if(a[v]==0){rec(rec,a);return;}for(int j=start;j<(int)op.size();j++){auto b=a;bool ok=true;for(int i=0;i<7;i++)if(op[j]>>i&1){if(--b[i]<0)ok=false;}if(!ok)continue;r.push_back(sr[op[j]]);parity^=ts[op[j]];s(s,j,b);parity^=ts[op[j]];r.pop_back();}};star(star,0,demand);
     };gen(gen,tv);
    }
   }
 }
}
int main(int ac,char**av){
 if(ac!=3)return 2;init();initpar();targetK=10;ifstream in(av[1]);string pre=av[2];ofstream low(pre+"-lower"),hi(pre+"-high");int id=0,nf,fid=0;while(in>>budget>>nf){vector<pair<int,Bv>>fx(nf);for(auto&s:fx){in>>s.first;for(int&v:s.second)in>>v;}init_family(fx);canonFix(fx);
 int st=id;ll nraw=0,nsw=0,nh=0;sparse([&](const R&p){Cases c(id,p,low,hi);cout.setstate(ios::failbit);c.run();cout.clear();nraw+=c.raw;nsw+=c.seenSwitch;nh+=c.finalset.size();id++;});
 cout<<"family="<<fid++<<" budget="<<budget<<" extras="<<id-st<<" raw="<<nraw<<" switch="<<nsw<<" high="<<nh<<endl;low.flush();hi.flush();
 }
}
