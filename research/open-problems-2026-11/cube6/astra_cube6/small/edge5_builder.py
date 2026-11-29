from pathlib import Path
s=Path('edge4_orbits.cpp').read_text().replace('struct Row{int id,c,w;','struct Row{int id,c,w,s,p,t;')
s=s.replace("Row r{j0,24-n,0,m};","Row r{j0,24-n,0,0,0,0,m};")
s=s.replace('r.w+=t==1?10:t==2?2:1;','r.w+=t==1?10:t==2?2:1;if(t==1)r.s++;if(t==2)r.p++;if(t==3)r.t++;')
s=s.replace('assert(Ed==3||Ed==4);','assert(Ed>=3&&Ed<=7);')
a=s.index('void test(')
s=s[:a]+'''long long spectra=0;vector<array<int,3>>typ;vector<int>wt,los;vector<vector<int>>child;vector<int>zflag;int tri[35],miss[42];
bool nativeM(int A,int B,int C,int q){int h=B-A-C;int d6[7]={},k[7],r[35],rr[7][7]{},bmod[7]{};for(int t=35;t<42;t++)d6[miss[t]]=7+sf[t];for(int i=0;i<7;i++){if((d6[i]-h)%2)return false;k[i]=(d6[i]-h)/2;}
 for(int t=0;t<35;t++){int n=7+sf[t]+2*h,T=tri[t];for(int u=T;u;u&=u-1)n-=d6[__builtin_ctz(u)];if(n%4)return false;r[t]=n/4;for(int u=T;u;u&=u-1){int i=__builtin_ctz(u);bmod[i]+=r[t];for(int v=T&(T-1);v;v&=v-1){}for(int j=i+1;j<7;j++)if(T>>j&1)rr[i][j]+=r[t];}}
 int ba[7],ca[7],pa[7],z0[7][7]{},z1[7][7]{},order[7];for(int i=0;i<7;i++)bmod[i]=(bmod[i]-B)%3,bmod[i]=(bmod[i]+3)%3,order[i]=i;
 sort(order,order+7,[&](int i,int j){return k[i]>k[j];});auto go=[&](auto&&rec,int u,int bleft,int aleft)->bool{if(u==7){if(bleft||aleft)return false;for(int i=0;i<7;i++){int m=0,n=0;for(int j=0;j<7;j++)m+=z0[i][j],n+=z1[i][j];if(2*ca[i]<m||2*ca[i]>n)return false;}return true;}
 int i=order[u];for(int b=bmod[i];b<=min(B,bleft);b+=3){for(int a=max(0,b+k[i]-C);a<=min(aleft,b+k[i]);a++){ba[i]=b;ca[i]=b+k[i]-a;bool ok=1;for(int x=0;x<u;x++){int j=order[x];int m=b+ba[j]-2*ca[i]-2*ca[j]-rr[min(i,j)][max(i,j)];m=(m%3+3)%3;int z=max(0,ca[i]+ca[j]-C),y=min(ca[i],ca[j]);z+=((m-z)%3+3)%3;y-=((y-m)%3+3)%3;if(z>y){ok=0;break;}z0[i][j]=z0[j][i]=z;z1[i][j]=z1[j][i]=y;}if(ok&&rec(rec,u+1,bleft-b,aleft-a))return true;}}return false;};return go(go,0,2*B,A);}
''' +s[a:]
s=s.replace('void test(int loss,int bw){','void test(int loss,int bw,int flag){')
s=s.replace('int d=2*z-h;', 'if(!(flag>>z&1))continue;int d=2*z-h;')
s=s.replace('if(check)yes=1;','if(check){spectra++;if(nativeM(r1,r2,r3,q))yes=1;}')
a=s.index('void dfs(');b=s.index('int main(',a)
s=s[:a]+'''vector<int>lens;long long raw=0,profile=0;void trie(int no,int prev,int loss,int bw,int a,int b,int t,int q){int h=slots-q;for(int z=0;z<=min(h,(51-bw)/30);z++)if(2*Ed+3*(h-z)+a>=49&&10*Ed+9*(h-z)+6*z+b>=147&&20*Ed+12*(h-z)+18*z+t>=245){zflag[no]|=1<<z;profile++;}
 for(int i=max(0,prev);i<typ.size();i++){if(loss+los[i]>D||bw+60-wt[i]>51)continue;int j=child.size();child.push_back(vector<int>(typ.size(),-1));zflag.push_back(0);trie(j,i,loss+los[i],bw+60-wt[i],a+typ[i][0],b+typ[i][1],t+typ[i][2],q+1);if(zflag[j]||any_of(child[j].begin(),child[j].end(),[](int v){return v>=0;}))child[no][i]=j;else{assert(j+1==child.size());child.pop_back();zflag.pop_back();}}}
void walk(int no,int g,int last,int jlast,int loss,int bw){raw++;if(zflag[no])test(loss,bw,zflag[no]);for(auto [typ,j]:vector<pair<int,int>>{}){}for(int ty=0;ty<typ.size();ty++){int nn=child[no][ty];if(nn<0)continue;bool sub=any_of(child[nn].begin(),child[nn].end(),[](int x){return x>=0;});auto&ops=reps(g,ty);for(auto it=lower_bound(ops.begin(),ops.end(),ty==last?jlast:0);it!=ops.end();++it){int j=*it;auto&r=R[j];for(int t=0;t<42;t++)sf[t]+=r.F[t];selector.push_back(j);if(sub)walk(nn,fix(g,r.H),ty,j,loss+r.c,bw+60-r.w);else if(zflag[nn])test(loss+r.c,bw+60-r.w,zflag[nn]);selector.pop_back();for(int t=0;t<42;t++)sf[t]-=r.F[t];}}}
'''+s[b:]
a=s.index('by.resize(D+1);');b=s.index('vector<int>p={0,1,2,3,4,5,6}',a)
s=s[:a]+'''map<array<int,3>,int>ct,idx;for(auto&r:R)ct[{r.s,r.p,r.t}]++;for(auto [t,_]:ct)typ.push_back(t);sort(typ.begin(),typ.end(),[&](auto a,auto b){return ct[a]!=ct[b]?ct[a]<ct[b]:a<b;});by.resize(typ.size());for(int j=0;j<typ.size();j++){auto a=typ[j];idx[a]=j;wt.push_back(10*a[0]+2*a[1]+a[2]);los.push_back(24-a[0]-a[1]-a[2]);}for(int i=0;i<R.size();i++){auto&r=R[i];index_[r.H]=i;by[idx[{r.s,r.p,r.t}]].push_back(i);}for(int i=0;i<35;i++)tri[i]=127^F[i];for(int i=35;i<42;i++)miss[i]=__builtin_ctz(127^F[i]);child.emplace_back(typ.size(),-1);zflag.push_back(0);trie(0,0,0,0,0,0,0,0);cout<<"precomputed joint cardinal/weight/global layer census "<<profile<<" feasible patterns, trie nodes "<<child.size()<<endl;''' +s[b:]
s=s.replace('dfs(0,-1,0,0);','walk(0,0,-1,0,0,0);cout<<"pre-marginal spectra "<<spectra<<", expanded internal prefixes "<<raw<<endl;')
Path('edge5_orbits.cpp').write_text(s)
