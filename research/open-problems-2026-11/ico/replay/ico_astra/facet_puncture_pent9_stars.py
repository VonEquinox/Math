"""Exact rooted-star Hall after cheap cofacet counts for the remaining 9-direction pentagon holes. Stream the existing compact records, do not materialize millions of 30-row cases in workspace. Local bit positions may change with missing masks and are recomputed every time."""
from pathlib import Path
from itertools import combinations
import subprocess,sys
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h.parent/'ico_mining'),str(h)]
from reflection_search import fs
D=h/'puncture10';O=Path('/tmp/ico_punc9')
def run(k):
 src=(h/'facet_puncture_pent7_independent.cpp').read_text()
 a=src.index('f>>n;int op=0;');b=src.index('vector<M>ok(T.size());')
 old=src[a:b];src=src[:a]+'''int total=0,op=0;map<pair<int,int>,int>dead;ifstream dd("/tmp/ico_punc9/pent9iso.dat"),tbl(av[3]);map<int,vector<int>>CS;int np,nb,hx,ix;while(dd>>ix>>hx>>np){vector<int>c(np);for(int&v:c)dd>>v;if(np>31)CS[ix]=c;}int cid=-1,tag;uint64_t miss;vector<uint64_t>tr;long long iter=0;while(tbl>>tag>>miss){iter++;total++;const auto&C0=CS.at(tag);if(cid!=tag){cid=tag;set<uint64_t>z;for(int mask=0;mask<1024;mask++){uint64_t a=0;for(int i=0;i<C0.size();i++)if(!(C0[i]&~mask))a|=1ull<<i;if(__builtin_popcountll(a)>=3&&__builtin_popcountll(a)<=5+C0.size()-30)z.insert(a);}tr.assign(z.begin(),z.end());}vector<int>C;vector<int>idx;M sh=0;for(int j=0;j<C0.size();j++)if(!(miss>>j&1)){int b=C.size();idx.push_back(j);C.push_back(C0[j]);if(pc(C0[j])<=3)sh|=1u<<b;}assert(C.size()==30&&pc(sh)==6);set<M>all;for(auto v:tr){v&=~miss;int n=__builtin_popcountll(v);if(n!=3&&n!=5)continue;M m=0;for(int j=0;j<30;j++)m|=((v>>idx[j])&1)<<j;all.insert(m);}''' +src[b:]
 src=src.replace('if(yes)op++;','if(yes){op++;cout<<"OPEN "<<tag<<" "<<miss<<"\\n";}').replace('<<n<<" shard "', '<<total<<" shard "')
 p=O/f'pent9Root{k}.cpp';e=O/f'pent9Root{k}';p.write_text(src);subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True)
 target=O/'pent9star_native_target.dat';target.write_text('1 '+str(31)+' '+' '.join(str(sum(1<<i for i in g))for g in fs[1:])+'\n');subprocess.run([e,target,str(sum(1<<i for i in fs[0])),O/f'large{k}.dat'],check=True)
if __name__=='__main__':run(int(sys.argv[1]))
