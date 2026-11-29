from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'atoms_extended.cpp').read_text()
i=s.index('vector<pair<int,int>> atom;')
s=s[:i]+'''unsigned cycleSwap[35][4];long long semivalid=0,parpass=0;
void preSwap(){for(int t=0;t<35;t++){int u=-1;auto &c=rr[ff[t][0]].c;for(int k=0;k<7;k++)if(c[k]<0)u=k;assert(u>=0);for(int a=1;a<4;a++){int v=-1;for(int k=0;k<7;k++)if(rr[ff[t][a]].c[k]<0)v=k;assert(v>=0&&v!=u);for(int k=0;k<7;k++)if(c[k]!=0&&k!=u&&k!=v)cycleSwap[t][a]^=(1u<<ep[u][k])|(1u<<ep[v][k]);assert(__builtin_popcount(cycleSwap[t][a])==4);}}}
void parityOrient(){for(int t:zz)add(ff[t][0],1);I7 t1{},D;I21 t2{};for(int t=0;t<35;t++){for(int i:tc[t])t1[i]+=tris[t];for(int e:te[t])t2[e]+=tris[t];}bool ok=true;unsigned target=0;for(int i=0;i<7;i++){int v=dT[i]+15*k-8*z-t1[i];if(v%2){ok=false;break;}D[i]=v/2;int od=D[i]-k+ones[i]+b;if(od<0||od>b){ok=false;break;}}
 if(ok){for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1],v=2*(D[i]+D[j])+2*z+t2[e]-5*k-coT[e];if(v%3){ok=false;break;}if((v/3)%2)target|=1u<<e;}}
 for(int t:zz)add(ff[t][0],-1);if(!ok)return;semivalid++;int n=zz.size(),m=n/2;vector<pair<unsigned,int>>p0;p0.reserve(1u<<(2*m));auto emit=[&](auto&&rec,int i,int end,unsigned h,int cd,auto&&f)->void{if(i==end){f(h,cd);return;}for(int a=0;a<4;a++)rec(rec,i+1,end,h^cycleSwap[zz[i]][a],(cd<<2)+a,f);};
 emit(emit,0,m,0,0,[&](unsigned h,int cd){p0.push_back({h,cd});});sort(p0.begin(),p0.end());emit(emit,m,n,0,0,[&](unsigned h,int cd){unsigned z=target^h;auto it=lower_bound(p0.begin(),p0.end(),make_pair(z,0));for(;it!=p0.end()&&it->first==z;it++){parpass++;int ini=selected.size();unsigned long long joint=((unsigned long long)it->second<<(2*(n-m)))|cd;for(int i=0;i<n;i++){int row=ff[zz[i]][(joint>>(2*(n-1-i)))&3];add(row,1);selected.push_back(row);}recover();while(selected.size()>ini){add(selected.back(),-1);selected.pop_back();}if(got)return;}});}
'''+s[i:]
s=s.replace('if(i==(int)atom.size()){orientZ(0,0);return;}','if(i==(int)atom.size()){parityOrient();return;}').replace('preAtoms();if(ac==5)','preAtoms();preSwap();if(ac==5)').replace('leaf=matched=oriented=validX=0;','leaf=matched=oriented=validX=semivalid=parpass=0;').replace('<<" cut-graphs "<<validX','<<" semi "<<semivalid<<" parity "<<parpass<<" cut-graphs "<<validX')
(p/'atoms_parity.cpp').write_text(s)
