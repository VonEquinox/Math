from pathlib import Path
s=Path('edge4_excess.cpp').read_text();u=s.index('int main(')
s=s[:u]+'''long long dgsets=0,pairsets=0,triangs=0;V21 lowC,hiC;V7 bmod,k6;V21 rs;
void triDecomp(V21 pair){int best=-1,fre=50;vector<int>opts;for(int j=0;j<21;j++)if(pair[j]){vector<int>t;int cap=0;for(int k=0;k<35;k++)if((T[k]&E[j])==E[j]){int u=T[k]^E[j],a=__builtin_ctz(E[j]),b=__builtin_ctz(E[j]&(E[j]-1));int v=min(pair[ei[u|(1<<a)]],pair[ei[u|(1<<b)]]);if(v){t.push_back(k);cap+=v;}}if(cap<pair[j])return;if(t.size()<fre){best=j;fre=t.size();opts=t;}}
 if(best<0){triangs++;fromsmall();return;}int l=pair[best];pair[best]=0;auto dfs=[&](auto&&f,int j,int need)->void{if(j==opts.size()){if(!need)triDecomp(pair);return;}int k=opts[j],u=T[k]^E[best],a=__builtin_ctz(E[best]),b=__builtin_ctz(E[best]&(E[best]-1));int x=ei[u|(1<<a)],y=ei[u|(1<<b)],m=min({need,pair[x],pair[y]});for(int h=(j+1==opts.size()?need:0);h<=m;h++){c[k]+=h;pair[x]-=h;pair[y]-=h;f(f,j+1,need-h);pair[x]+=h;pair[y]+=h;c[k]-=h;}};dfs(dfs,0,l);}
void addC(int j,V21 cm,V7 rem){if(j==21){if(any_of(rem.begin(),rem.end(),[](int x){return x!=0;}))return;pairsets++;triDecomp(cm);return;}int u=__builtin_ctz(E[j]),v=__builtin_ctz(E[j]&(E[j]-1));for(int t=0;t<=min({rem[u],rem[v],hiC[j]-lowC[j]});t+=3){cm[j]=lowC[j]+t;rem[u]-=t;rem[v]-=t;addC(j+1,cm,rem);rem[u]+=t;rem[v]+=t;}}
void DfsMarg(int i,int rb,int ra){if(i==7){if(rb||ra)return;V7 s{};for(int j=0;j<7;j++)s[j]=2*cg[j];for(int j=0;j<21;j++)for(int k=0;k<7;k++)if(E[j]>>k&1)s[k]-=lowC[j];if(any_of(s.begin(),s.end(),[](int a){return a<0||a%3;}))return;dgsets++;addC(0,lowC,s);return;}
 for(int b=bmod[i];b<=min(t2,rb);b+=3)for(int aa=max(0,b+k6[i]-t3);aa<=min(ra,b+k6[i]);aa++){a[i]=aa;dg[i]=b;cg[i]=b+k6[i]-aa;bool ok=1;for(int j=0;j<i;j++){int t=ei[(1<<i)|(1<<j)],rr=mod(b+dg[j]-2*cg[i]-2*cg[j]-rs[t],3);int u=max(0,cg[i]+cg[j]-t3),v=min(cg[i],cg[j]);u+=mod(rr-u,3);v-=mod(v-rr,3);lowC[t]=u;hiC[t]=v;if(u>v){ok=0;break;}}if(ok)DfsMarg(i+1,rb-b,ra-aa);}}
void check5(){bmod={};rs={};for(int k=0;k<35;k++){for(int i=0;i<7;i++)if(T[k]>>i&1)bmod[i]+=r[k];for(int j=0;j<21;j++)if((T[k]&E[j])==E[j])rs[j]+=r[k];}for(int i=0;i<7;i++)bmod[i]=mod(bmod[i]-t2,3),k6[i]=(s6[i]-c0)/2;DfsMarg(0,2*t2,t1);}
'''+s[u:]
s=s.replace('slots=14;', 'slots=18-atoi(av[3]);')
s=s.replace('if(t3<=3)smallC(0,t3);else{assert(t1==0&&t2==6&&t3==9);bigB(0,t2);}', 'check5();')
s=s.replace('cout<<"TOTAL "<<sid', 'cout<<"exact codegree-degree systems "<<dgsets<<", edge-codegree multigraphs "<<pairsets<<", actual triple decompositions "<<triangs<<endl;cout<<"TOTAL "<<sid')
Path('edge5_excess.cpp').write_text(s)
