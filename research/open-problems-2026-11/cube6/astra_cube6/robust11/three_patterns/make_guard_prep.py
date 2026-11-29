from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'pair_boundary_slots_prep.cpp').read_text()
t=r'''
// Gamma is row(B\{j}) minus row({j}), summed j in B. A feasible system has
// sum gamma=T_01>=0. Only crossing-edge rows have gamma>0 (+3), and they all hit q.
// Hence cost=3*[hits q]-gamma is nonnegative on every row with total <=3h.
// There are at least two distinct crossing edges, so marked noncuts can spend at most h-2 hole hits.
int inh[462],fee[462],min41[7][2],min22[7][2];
void setguard(){for(int j=0;j<7;j++)for(int k=0;k<2;k++)min41[j][k]=min22[j][k]=999;
 for(int i=0;i<462;i++){auto b=cols[i];int aa=2-b[0]-b[1],g=0;for(int j=2;j<7;j++)g+=int(1-b[j]==1-aa)-int(b[j]==0);inh[i]=(aa==1);fee[i]=3*inh[i]-g;auto p=b;sort(p.begin(),p.end());bool cross=(p[6]==1&&inh[i]);assert(fee[i]>=0);assert(g<=0||cross&&g==3);if(p[6]==5)assert(fee[i]>=4);if(p[6]==4)assert(fee[i]>=3);}
 for(int j=0;j<7;j++){for(int k=0;k<7;k++)if(k!=j){int i=c41[j][k];min41[j][inh[i]]=min(min41[j][inh[i]],fee[i]);}for(int k=0;k<15;k++){int i=c221[j][k];min22[j][inh[i]]=min(min22[j][inh[i]],fee[i]);}}}
bool guard(bool complete){int n=0,f=0;for(int i:complete?H:base0)n+=inh[i],f+=fee[i];if(n>h-2||f>3*h)return false;
 array<int,8>dp;dp.fill(999);dp[n]=f;auto add=[&](int* c){for(int x=h-2;x>=0;x--)dp[x]=min(dp[x]+c[0],x?dp[x-1]+c[1]:999);};if(!complete)for(int j:cent41)add(min41[j]);for(int j:Z)add(min22[j]);return *min_element(dp.begin(),dp.end())<=3*h;}
'''
s=s.replace('void save(){','extern vector<int>cent41,base0;\n'+t+'\nvoid save(){if(!guard(true))return;')
s=s.replace('bool margin(){','bool margin(){if(!guard(false))return false;')
s=s.replace('init();for(int i=0;', 'init();setguard();for(int i=0;')
s=s.replace('body.open(bodyfile);go(0,0,a);','body.open(bodyfile);if(4*a+3*b<=3*h)go(0,0,a);')
(p/'pair_boundary_guard_prep.cpp').write_text(s)
