#define main hidden_moments_main
#include "sig_moments.cpp"
#undef main
struct Cc{vector<int>v;unsigned al;int score;};
void cutone(Cas&c,const vector<int>&d,ostream&ou,int limit){
 int G=c.n.size(),E[4]={};for(int l=1;l<=3;l++){for(int i=0;i<63;i++)if(lay[l]>>i&1)E[l]-=d[i];for(int g=0;g<G;g++)E[l]+=c.n[g]*pc(AS[c.cols[g][0]]&lay[l]);}
 map<vector<int>,unsigned>cuts;for(int q=0;q<(int)F.size();q++){
  // Features with exact layers first; skip redundant layer choices outside hard profile.
  int eb=inner_product(d.begin(),d.end(),F[q].coeff.begin(),0);B x;x[0]=1;
  for(int l=1;l<=3;l++){auto w=ehit[q][l];eb+=w[0]*E[l];int m=w[0];for(int&v:w)v-=m;x=power(x,w,E[l]);}
  array<vector<int>,24>opts;array<int,24>mu;int b0=0;
  for(int g=0;g<G;g++){set<int>xx;for(int j:c.cols[g])xx.insert(tab[j][q]);mu[g]=*xx.begin();b0+=mu[g]*c.n[g];for(int v:xx)opts[g].push_back(v-mu[g]);}
  B target=eb>=b0?x<<(eb-b0):x>>(b0-eb);B all;all[0]=1;for(int g=0;g<G;g++)all=power(all,opts[g],c.n[g]);
  if(!(all&target).any()){ou<<c.g<<" "<<c.o<<" -1\n";return;}
  // Cross-group threshold counts. D[p] is the exact possible
  // feature score if p of the chosen planes lie in the specified union.
  // No assumption that different group quotas can be tightened independently.
  for(int variant=0;variant<3;variant++){
   vector<int>vs;vector<B>dp(1);dp[0][0]=1;int ctr=0,nvary=0;
   for(int g=0;g<G;g++){int d=opts[g].size(),thr=100000;
    if(d>1){nvary++;thr=variant==0?opts[g][1]:variant==1?opts[g].back():opts[g][d/2];}
    for(int j:c.cols[g])if(tab[j][q]-mu[g]>=thr)vs.push_back(j);
    for(int sl=0;sl<c.n[g];sl++){vector<B>ndp(dp.size()+1);for(int a=0;a<(int)dp.size();a++)for(int z:opts[g])ndp[a+(z>=thr)]|=dp[a]<<z;dp.swap(ndp);}
    if(thr<100000)ctr+=c.n[g];
   }
   if(nvary<2||!ctr||vs.empty())continue;unsigned mask=0;for(int a=0;a<=ctr;a++)if((dp[a]&target).any())mask|=1u<<a;
   if(!mask){ou<<c.g<<" "<<c.o<<" -1\n";return;}unsigned free=(1u<<(ctr+1))-1;
   if(mask!=free){sort(vs.begin(),vs.end());auto it=cuts.find(vs);if(it==cuts.end())cuts.emplace(vs,mask);else{it->second&=mask;if(!it->second){ou<<c.g<<" "<<c.o<<" -1\n";return;}}}
  }
  for(int g=0;g<G;g++)if(c.n[g]>=2&&opts[g].size()>1){int ng=c.n[g];B rest;rest[0]=1;for(int a=0;a<G;a++)if(a!=g)rest=power(rest,opts[a],c.n[a]);const unsigned orig=(1u<<(ng+1))-1;
   for(int split=1;split<(int)opts[g].size();split++){vector<int>lo(opts[g].begin(),opts[g].begin()+split),hi(opts[g].begin()+split,opts[g].end());unsigned ok=0;
    for(int t=0;t<=ng;t++){B v=power(rest,lo,ng-t);v=power(v,hi,t);if((v&target).any())ok|=1u<<t;}
    if(!ok){ou<<c.g<<" "<<c.o<<" -1\n";return;}if(ok==orig)continue;
    vector<int>vs;for(int j:c.cols[g])if(tab[j][q]-mu[g]>=hi[0])vs.push_back(j);sort(vs.begin(),vs.end());
    auto it=cuts.find(vs);if(it==cuts.end())cuts.emplace(vs,ok);else{it->second&=ok;if(!it->second){ou<<c.g<<" "<<c.o<<" -1\n";return;}}
   }
  }
 }
 vector<Cc>Z;for(auto &[a,ok]:cuts){int lo=__builtin_ctz(ok),hi=31-__builtin_clz(ok);int parity=(ok&0x55555555)&&!(ok&0xaaaaaaaa)||(!(ok&0x55555555)&&(ok&0xaaaaaaaa));int mx=0;
   for(int g=0;g<G;g++){bool any=false;for(int j:c.cols[g])if(binary_search(a.begin(),a.end(),j)){any=true;break;}if(any)mx+=c.n[g];}
  int width=hi-lo+1;int score=(mx+1-width)*500/(mx+1)+200*(width-__builtin_popcount(ok))/width+100*(parity||width==1);
  Z.push_back({a,ok,score});}sort(Z.begin(),Z.end(),[](auto&a,auto&b){return a.score!=b.score?a.score>b.score:a.v<b.v;});
 if((int)Z.size()>limit)Z.resize(limit);ou<<c.g<<" "<<c.o<<" "<<Z.size()<<"\n";for(auto&z:Z){ou<<z.al<<" "<<z.v.size();for(int j:z.v)ou<<" "<<j;ou<<"\n";}
}
int main(int ac,char**av){string pre=av[1],input=av[2],output=av[3];int cap=atoi(av[4]);ifstream ff(pre+".graphs");int id,gg,e,o,n;vector<vector<int>>D;while(ff>>id>>gg>>e>>o>>n){D.emplace_back(63);for(int&v:D.back())ff>>v;}
 {ifstream is("nonedge.bin",ios::binary);U z;while(is.read((char*)&z,8))AS.push_back(z);}make();vector<Cas>cs;set<int>used;ifstream is(input);while(is>>id>>o>>n){Cas x;x.g=id;x.o=o;x.cols.resize(n);for(int i=0;i<n;i++){int t,v,nj;is>>t>>v>>nj;x.t.push_back(t);x.n.push_back(v);x.cols[i].resize(nj);}for(auto&v:x.cols)for(int&j:v)is>>j,used.insert(j);cs.push_back(move(x));}
 tab.resize(AS.size());for(int j:used){auto&v=tab[j];for(auto&f:F)v.push_back(val(f,AS[j]));}ofstream out(output);int no=0;for(auto&c:cs){cutone(c,D[c.g],out,cap);out.flush();no++;}cout<<"frequency moment rows for "<<no<<" profiles"<<endl;return 0;}
