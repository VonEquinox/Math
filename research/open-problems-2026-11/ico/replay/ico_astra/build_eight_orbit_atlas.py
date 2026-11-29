"""Compile the known surplus atlas with exact physical saturation, genuine ten-short loss count and exact automorphism reduction of omitted circuits. The old complete N=33 stream is kept separate for comparison."""
from pathlib import Path
h=Path(__file__).resolve().parent;s=(h/'eight_medial_atlas.cpp').read_text()
a=s.index('else for(int j=0;j<(int)omissions.size();j++)if(sz(omissions[j]&m)==q)')
b=s.index('return &b;}',a)
s=s[:a]+'''else for(int u=0;u<bs;u++){if(q==sz(m)){U v=UN[u];for(U c=m;c;c&=c-1)v&=om[ct(c)][u];b[u]=v;}else{U a[6]={UN[u],0,0,0,0,0};for(U c=m;c;c&=c-1){U v=om[ct(c)][u];for(int j=min(q+1,d0);j>=1;j--)a[j]|=a[j-1]&v;}b[u]=a[q]&~a[q+1];}}'''+s[b:]
s=s.replace('assert(ac==7);n0','assert(ac==10);n0')
s=s.replace('ifstream fin(av[1]);','''struct RK{bool dt[8][8][8]={};};vector<RK>DD;ifstream rk(av[7]);int rc,aa,bb,cc,dd;while(rk>>rc>>aa>>bb>>cc>>dd){assert(rc==(int)DD.size());DD.emplace_back();for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){int t;rk>>t;DD.back().dt[i][j][k]=t!=0;}}vector<U>allom=omissions;
 ifstream fin(av[1]);''')
a=s.index('if(N!=n0||id%mod!=sh)');b=s.index('for(int j=0;j<11;j++)for(int m=0;m<2048;m++)',a)
s=s[:a]+'''if(N!=n0||id%mod!=sh||id<atoi(av[8])||id>atoi(av[9]))continue;++all;U v[2048]={};vector<int>C(N),g(zz,-1);for(int j=0;j<N;j++)src>>C[j];stable_sort(C.begin(),C.end(),[](int a,int b){return make_pair(sz(a),a)<make_pair(sz(b),b);});int csix[2048]={};U sht=0,single=0;for(int i=0;i<N;i++){csix[C[i]]=i;v[C[i]]|=U(1)<<i;if(sz(C[i])<=3)sht|=U(1)<<i;if(sz(C[i])==1)single|=U(1)<<i;}assert(sz(sht)==shorts);for(int i=0;i<16;i++)for(int j=0;j<mult[i]-'a';j++)g.push_back(i);assert(g.size()==11);
 vector<vector<int>>gen;for(int a=0;a<10;a++)if(g[a]==g[a+1]){vector<int>p;for(int c:C){int w=c;if(((c>>a)^(c>>(a+1)))&1)w^=3<<a;assert(C[csix[w]]==w);p.push_back(csix[w]);}gen.push_back(p);}
 omissions.clear();for(U o:allom){if(o&single||sz(o&sht)>shorts-10)continue;bool keep=true;for(auto&p:gen){U y=0;for(U a=o;a;a&=a-1)y|=U(1)<<p[ct(a)];if(y<o){keep=false;break;}}if(keep)omissions.push_back(o);}
 bs=(omissions.size()+63)/64;UN.assign(bs,0);for(int i=0;i<n0;i++)om[i].assign(bs,0);for(int o=0;o<(int)omissions.size();o++){U t=U(1)<<(o%64);UN[o>>6]|=t;for(U x=omissions[o];x;x&=x-1)om[ct(x)][o>>6]|=t;}
 int srank[2048];for(int mask=0;mask<2048;mask++){int u=0;for(int i=0;i<11;i++)if((mask>>i&1)&&g[i]>=0)u|=1<<(g[i]/2);int r=min(2,sz(u));if(r==2)for(int i=0;i<8&&r==2;i++)if(u>>i&1)for(int j=i+1;j<8&&r==2;j++)if(u>>j&1)for(int k=j+1;k<8;k++)if((u>>k&1)&&DD[chart].dt[i][j][k]){r=3;break;}srank[mask]=r;}
 '''+s[b:]
s=s.replace('if(h<0||h>d0)continue;int j=F.size();','int ll=0;for(U x=f;x;x&=x-1)ll|=C[ct(x)];int dim=sz(ll)-srank[ll]-1;if(h<0||h>d0||dim<2||dim==2&&h)continue;int j=F.size();')
s=s.replace('<<rr<<"\\n";','<<rr<<"\\n";if((id/32)%7==0)out.flush();')
s=s.replace('<<" omitted masks "<<omissions.size()', '<<" original omitted masks per chart "<<allom.size()')
(h/'eight_medial_orbit_atlas.cpp').write_text(s)
