from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'near19.cpp').read_text();s=s[:s.index('int main(int ac,char**av)')];
s=s.replace('void witness(const R&ar', 'R specialhit;A specialcoef{};int specialden=0;\nvoid witness(const R&ar')
s=s.replace('assert(V.size()==27);int cc[128]{};', 'assert(V.size()+!!specialden==27);int cc[128]{};for(int v:specialhit)cc[v]++;')
s=s.replace('cout<<" SHORT";','if(specialden){cout<<" FIXED denom "<<specialden<<" coeff";for(int t:specialcoef)cout<<\' \'<<t;}cout<<" SHORT";')
s+='''
int main(int ac,char**av){if(ac<2)return 2;init();ifstream in(av[1]);set<pair<int,A>>sh;int dd;A v;uint64_t st;while(in>>dd){for(int k=0;k<6;k++)in>>v[k];in>>st;v[6]=2*dd-accumulate(v.begin(),v.begin()+6,0);sort(v.begin(),v.end());sh.insert({dd,v});}assert(sh.size()==243);
for(int gr=0;gr<2;gr++){graph(gr);for(auto [d,c]:sh){A ax=c;int counts[3]={},price=0;for(int e=1;e<128;e++){if(pc(e)>3)continue;int sm=0;for(int i=0;i<7;i++)if(e>>i&1)sm+=ax[i];if(sm==d)counts[pc(e)-1]++,price+=pc(e)==1?10:pc(e)==2?2:1;}
 if(price<37||price==60&&!(c==A{0,0,0,0,0,1,1}&&d==1))continue;
 vector<array<int,6>>jobs;array<int,6>ch;auto shapes=[&](auto&&self,int i,int n)->void{if(i<6){for(int t=0;t<=n;t++)ch[i]=t,self(self,i+1,n-t);return;}if(n)return;int u=-39+counts[0],v=-41+counts[1],w=-5+counts[2];int inc[][3]={{6,0,0},{5,5,0},{5,0,10},{4,8,4},{4,4,12},{3,9,12}};for(int j=0;j<6;j++)u+=ch[j]*inc[j][0],v+=ch[j]*inc[j][1],w+=ch[j]*inc[j][2];
 if(max(0,-u)+max(0,-v)+max(0,-w)<=limit)jobs.push_back(ch);};shapes(shapes,0,7);if(jobs.empty())continue;
 vector<A>Gax;for(int g:G){A ff;for(int j=0;j<7;j++){int id=pm[g][s5[j]];ff[j]=find(s5,s5+7,id)-s5;}Gax.push_back(ff);}
 vector<pair<A,vector<int>>>colored;do{vector<int>stab;bool ok=true;for(int g:G){A im;for(int j=0;j<7;j++)im[Gax[g][j]]=ax[j];if(im<ax){ok=false;break;}if(im==ax)stab.push_back(g);}if(ok)colored.push_back({ax,stab});}while(next_permutation(ax.begin(),ax.end()));
 for(auto str:jobs){q=str;L=q[1];F=q[0];tarHigh.clear();for(int j=2;j<=5;j++)for(int a=0;a<q[j];a++)tarHigh.push_back(j);highN=tries=degN=arcN=0;
 for(auto[g,norm]:colored){specialcoef=g;specialden=d;specialhit.clear();for(int z=1;z<128;z++)if(pc(z)<=3){int s=0;for(int i=0;i<7;i++)if(z>>i&1)s+=g[i];if(s==d)specialhit.push_back(z);}for(int v:specialhit)cov[v]++;hard(0,norm);for(int v:specialhit)cov[v]--;if(done)return 0;}
 cout<<"STRICT19 "<<gr<<" rhs "<<d<<" special";for(int i:c)cout<<' '<<i;cout<<" profile";for(int a:q)cout<<' '<<a;cout<<" colored "<<colored.size()<<" high "<<highN<<" triplefeasible "<<tries<<" deg "<<degN<<" arcs "<<arcN<<endl;
 }}
 }return 0;}
'''
(p/'near19_full.cpp').write_text(s)
