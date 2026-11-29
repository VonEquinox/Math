"""Generate a separate exact LOW with target triangle orbit quotient and bitset private-incidence impossibility; leaves all frozen sources intact."""
from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent
src=p.parents[1]/'strict_search'; f=src/'src/low.cpp'; s=f.read_text()
def replace(x,y):
 global s
 assert s.count(x)==1,x;s=s.replace(x,y)
replace('void finish_generic(I21 const&y2){', '''vector<I35> tperm;unsigned long long footprints[21];
bool bitScreen(){
 uint64_t emp=0,one=0,mod1=0,mod2=0;int ub[21];for(int t=0;t<35;t++){int v=cap4[t];if(!v)emp|=1ull<<t;if(v<=1)one|=1ull<<t;if(v%3==1)mod1|=1ull<<t;if(v%3==2)mod2|=1ull<<t;}
 uint64_t cov=0,twocov=0;uint32_t valid=0;
 for(int e=0;e<21;e++){uint64_t f=footprints[e];if((f&emp)||!(f&~one))continue;valid|=1u<<e;twocov|=f&cov;cov|=f;}
 if((mod1|mod2)&~cov)return false;
 // If just one eligible Y-edge e can affect a non-3-divisible triangle, and e's multiplicity is <=1, a residue 2 forces its only distinguished centre.
 for(uint32_t h=valid;h;h&=h-1){int e=__builtin_ctz(h);uint64_t f=footprints[e];if(!(f&one))continue;uint64_t must=f&~twocov&mod2;if(must&(must-1))return false;}
 return true;
}
void finish_generic(I21 const&y2){if(!bitScreen())return;''')
replace('void terminal(){int ta=0;', '''void terminal(){for(auto const&v:tperm){for(int j=0;j<35;j++){int x=Tm[v[j]];if(x<Tm[j])return;if(x>Tm[j])break;}}int ta=0;''')
replace('pcan++;\nu32 A=', '''pcan++;tperm.clear();for(auto const&g:trans){bool fixes=true;for(int i=0;i<21;i++)if(P[i]!=P[g[i]]){fixes=false;break;}if(!fixes)continue;I35 map3;for(int i=0;i<35;i++){int s=edge[g[te[i][0]]]|edge[g[te[i][1]]];assert(pop(s)==3);map3[i]=ri[s];}tperm.push_back(map3);}assert(!tperm.empty());
u32 A=''')
replace('stdnullptr_invalid','neverseen') if False else None
replace('ifstream jobs(av[1]);', '''for(int e=0;e<21;e++)for(auto t:L::e5[e])footprints[e]|=1ull<<t;
ifstream jobs(av[1]);''')
for h in ['unit_columns','primal_recover','native_search']:s=s.replace(f'../include/{h}.hpp',str(src/'include'/f'{h}.hpp'))
out=Path(sys.argv[1]);cc=out.with_suffix('.cpp');cc.write_text(s);subprocess.run(['g++','-O3','-std=c++17',cc,'-o',out],check=True)
