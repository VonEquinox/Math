from pathlib import Path
p=Path(__file__).resolve().parent.parent
top='''int CM,CS,RR,LL,UU,HC,FEE,GMAX,FX[128],INC0[128],cfg_h;
void loadcfg(ifstream&f){f>>cfg_h>>CM>>CS>>RR>>LL>>UU>>HC>>FEE>>GMAX;assert(1<=GMAX&&GMAX<=240);for(int&x:FX)f>>x;for(int&x:INC0)f>>x;}
'''
s=(p/'pair_boundary_guard_prep.cpp').read_text().replace('void save(){','void save(){')
s=s.replace('int h,B,C,a,b,c,e,dd,xc;',top+'int h,B,C,a,b,c,e,dd,xc;')
s=s.replace('if(n>h-2||f>3*h)','if(n>HC||f>FEE)').replace('array<int,8>dp','array<int,16>dp').replace('int x=h-2;x>=0','int x=HC;x>=0').replace('<=3*h;}','<=FEE;}')
s=s.replace(']]+11+dd-2*dd*(j<2)-B+C',']]-FX[127^(1<<j)]+11+dd-2*dd*(j<2)-B+C')
s=s.replace(']]+11+dd-2*dd*(i<2)-B+C',']]-FX[127^(1<<i)]+11+dd-2*dd*(i<2)-B+C')
s=s.replace('v=w[wid[m]]+11','v=w[wid[m]]-FX[m]+11').replace('q=127^m,v=-11','q=127^m,v=FX[q]-11')
s=s.replace('240%G.size()','GMAX%G.size()').replace('240/G.size()','GMAX/G.size()')
s=s[:s.index('int main(int ac')]+'''int main(int ac,char**av){assert(ac==2);targetK=11;init();setguard();map<G,int>pi;for(int j=0;j<5040;j++)pi[permutations7[j]]=j;for(int i=0;i<21;i++)for(int j=0;j<7;j++)if(edge[i]>>j&1)inc[j]|=1<<i;for(int i=0;i<35;i++){int z=0;for(int j=0;j<21;j++)if((tr[i]&edge[j])==edge[j])triE[i][z++]=j;assert(z==3);}
for(int j=0;j<462;j++){auto t=cols[j];sort(t.begin(),t.end());if(t[6]==5)pool[0].push_back(j);if(t[6]==4)pool[1].push_back(j);if(t[6]==3&&t[5]==2)pool[2].push_back(j);}
ifstream jobs(av[1]);string cfgname,out;while(jobs>>cfgname>>a>>b>>c>>e>>B>>out){ifstream config(cfgname);loadcfg(config);h=cfg_h;dd=11-h;C=RR-2*B;g240.clear();for(int k=0;k<GMAX;k++){G g;for(int&j:g)config>>j;int v=pi.at(g);assert(pm[v][3]==3);g240.push_back(v);}assert(config);n[0]=a;n[1]=0;n[2]=c;full=0;nrecord=0;fix.clear();H.clear();Z.clear();cent41.clear();base0.clear();string t=out+".part";body.open(t);if(4*a+3*b<=FEE)go(0,0,a);body.close();ofstream o(out);o<<h<<' '<<a+b+c<<' '<<e<<' '<<B<<' '<<C<<' '<<full<<' '<<nrecord<<'\\n';{ifstream src(t);o<<src.rdbuf();}o.close();remove(t.c_str());cout<<"HIGH "<<out<<" rows "<<nrecord<<" labelled "<<full<<endl;}return 0;}
'''
(p/'pair_unified_high.cpp').write_text(s)
s=(p/'pair_guard_second_low_v2.cpp').read_text();s=s.replace('int Hh,C32,N22,Bn,Cn,gi;',top+'int Hh,C32,N22,Bn,Cn,gi,TAmax;int fees[462],zfee[7];')
s=s.replace('array<unsigned char,12>ts','array<unsigned char,16>ts').replace('&&m<=12','&&m<=15').replace('bool dp[21][13][128]','bool dp[21][16][128]')
s=s.replace('void terminal(){ttotal++;','void terminal(){int ta=0;for(int tt=0;tt<35;tt++)if((tr[tt]&3)==3)ta+=Tm[tt];if(ta>TAmax)return;ttotal++;')
s=s.replace('assert(H.size()==27);','assert(H.size()==27-CM);').replace('for(int v:split){int y=0;','for(int v:split){int y=INC0[v];').replace('if(!q.sol)return;','if(!q.sol)abort();')
s=s.replace('y4base[t]=-11-','y4base[t]=FX[127^tr[t]]-11-').replace('y2base[k]=-11-','y2base[k]=FX[edge[k]]-11-')
s=s.replace('assert(G*o==240);','assert(G*o==GMAX);')
s=s.replace('auto before=ttotal;', '''TAmax=FEE;for(int ix:hi)TAmax-=fees[ix];for(int j:zeros)TAmax-=zfee[j];assert(TAmax>=0);auto before=ttotal;''')
f=s.index('int main(int ac,char**av)');m=s.index('for(int t=0;t<35;t++){ri',f);u=s.index('int sum=0;for(gi=',m);z=s.index('assert(sum==nl)',u)
s=s[:f]+'''int main(int ac,char**av){assert(ac==2);targetK=11;init();L::init();I::init();assert(I::Y.size()==105);init22();for(int ii=0;ii<462;ii++){auto &b=cols[ii];auto hit=[&](int s){int K=0;for(int j=0;j<7;j++)if(s>>j&1)K+=1-b[j];return int(K==1);};int gam=0;for(int j=2;j<7;j++)gam+=hit(3|1<<j)-hit(1<<j);fees[ii]=3*hit(3)-gam;assert(fees[ii]>=0);}for(int j=0;j<7;j++){zfee[j]=100;for(int id:c221[j])zfee[j]=min(zfee[j],fees[id]);}'''+s[m:u]+'''ifstream jobs(av[1]);string cfgname,input,out;streambuf* orig=cout.rdbuf();while(jobs>>cfgname>>input>>out){ifstream config(cfgname);loadcfg(config);ifstream f(input);int nl,nc,first=0;f>>Hh>>C32>>N22>>Bn>>Cn>>nl>>nc;assert(f&&cfg_h==Hh&&Cn==RR-2*Bn);int last=nc;ofstream ofs(out);cout.rdbuf(ofs.rdbuf());pvis=pcan=pre=compv=ttotal=cand3=whole=lower=ns=0;P={};pd={};Tm={};bb={};chosen22.clear();'''+s[u:z]+'''assert(sum==nl);cout<<"COMPLETE "<<Hh<<" range 0 "<<nc<<" labels "<<nl<<" marks "<<ttotal<<" checked upper "<<cand3<<" terminal "<<whole<<" independent lower nodes "<<lower<<" native systems zero"<<endl;cout.rdbuf(orig);ofs.close();cout<<"LOW "<<out<<" reps "<<nc<<" marks "<<ttotal<<" final "<<whole<<" native zero"<<endl;}return 0;}
#endif
'''
# Avoid storing all unbounded nonroot constellations of size >=10. Enumerate only those compatible with requested vertex degrees and exact parity, with repetition.
k=s.index('void endpair(')
large=r'''void streamlarge(int r,int m,int par,u32 A){assert(m<=15);vector<int>op;for(int t=0;t<35;t++)if(!(tr[t]>>r&1))op.push_back(t);bool dp[21][16][128]{};dp[20][0][0]=1;for(int j=19;j>=0;j--)for(int n=0;n<=m;n++)for(int x=0;x<128;x++)dp[j][n][x]=dp[j+1][n][x]||(n&&dp[j][n-1][x^tr[op[j]]]);NR z;auto g=[&](auto&&self,int st,int n,int v,int TA)->void{if(!n){roots(r,m,z,A);return;}for(int j=st;j<20;j++){int t=op[j],k=tr[t];if(!dp[j][n-1][v^k])continue;int T=TA+((k&3)==3);if(T>TAmax)continue;bool good=true;for(int i=0;i<7;i++)if((k>>i&1)&&z.de[i]>=td[i])good=false;if(!good)continue;z.ts[m-n]=t;for(int e:te[t])z.boundary^=1u<<e;for(int i=0;i<7;i++)z.de[i]+=k>>i&1;self(self,j,n-1,v^k,T);for(int i=0;i<7;i++)z.de[i]-=k>>i&1;for(int e:te[t])z.boundary^=1u<<e;}};if(dp[0][m][par])g(g,0,m,par,0);}
'''
s=s[:k]+large+s[k:];s=s.replace('for(auto&v:(m<=6?getnr(r,m)[par]:getbig(r,m,par)))roots(r,m,v,A);','if(m>=10)streamlarge(r,m,par,A);else for(auto&v:(m<=6?getnr(r,m)[par]:getbig(r,m,par)))roots(r,m,v,A);')
(p/'pair_unified_low.cpp').write_text(s)
