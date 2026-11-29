"""Specialize the original raw seven-label enumerator to a prescribed small cyclic automorphism."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/"chain.cpp").read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("struct Bin{vector","struct Bin{bool fixed=false;vector<vector<int>>orb;vector")
sub("string","string") if False else None
sub("vector<Atom>A;","int opdim=3;int stopcy(){return 7-opdim;}long long cyclicDrops=0,termNodes=0;vector<Atom>A;")
sub("int fm=0;for(int l=0;", """map<array<int,7>,int> place;for(int j=0;j<A.size();j++)place[A[j].a]=j;
 vector<int> img(A.size());for(int j=0;j<A.size();j++){auto ac=A[j].a;for(int i=stopcy();i<7;i++)ac[order[i]]=A[j].a[order[i==6?stopcy():i+1]];img[j]=place.at(ac);}
 int fm=0;for(int l=0;""")
sub("for(auto&b:o.b){U a=A[b.atoms[0]].h;", """for(auto&b:o.b){if(l<=stopcy()){set<int>avail(b.atoms.begin(),b.atoms.end());while(!avail.empty()){int a=*avail.begin(),n=a;b.orb.emplace_back();do{assert(avail.erase(n));b.orb.back().push_back(n);n=img[n];}while(n!=a);int z=b.orb.back().size();assert(z==1||z==opdim);if(z==1)b.fixed=true;}}
 U a=A[b.atoms[0]].h;""")
sub("op.q[j]=n;op.qv.assign(", """op.q[j]=n;if(l+1<=stopcy())for(int a=0;a<ids.size();a++)if(op.q[a]%opdim&&!L[l+1].b[ids[a]].fixed){cyclicDrops++;return;}op.qv.assign(""")
sub("for(auto[j,n]:sel){auto&b=o.b[j];for(int c=0;c<cm.size();c++)", """for(auto[j,n]:sel){auto&b=o.b[j];if(l<=stopcy()&&n%opdim&&!b.fixed){cyclicDrops++;return false;}for(int c=0;c<cm.size();c++)""")
sub("void run(int l,Nec const&sel)",r"""struct CO{array<short,63>v{};vector<int>idx;};
void final_cyc(Nec const&sel){vector<vector<CO>> seg;for(auto [j,q]:sel){auto&b=L[stopcy()].b[j];vector<CO>opts;CO co;auto r=[&](auto&&go,int t,int qr)->void{if(t==b.orb.size()){if(!qr)opts.push_back(co);return;}auto &grp=b.orb[t];int w=grp.size();int limit=qr/w;size_t l=co.idx.size();for(int n=0;n<=limit;n++){go(go,t+1,qr-n*w);if(n<limit)for(int id:grp){co.idx.push_back(id);for(U x=A[id].h;x;x&=x-1)co.v[__builtin_ctzll(x)]++;}}
 co.idx.resize(l);for(int id:grp)for(U x=A[id].h;x;x&=x-1)co.v[__builtin_ctzll(x)]-=limit;};r(r,0,q);if(opts.empty())return;seg.push_back(move(opts));}
 sort(seg.begin(),seg.end(),[](auto&a,auto&b){return a.size()<b.size();});
 vector<array<int,63>>cap(seg.size()+1);for(int i=seg.size()-1;i>=0;i--)for(int x=0;x<63;x++){int m=0;for(auto&o:seg[i])m=max(m,int(o.v[x]));cap[i][x]=cap[i+1][x]+m;}
 array<int,63> cv{};vector<int> chosen;auto dfs=[&](auto&&rec,int t)->void{if(win)return;termNodes++;for(int x=0;x<63;x++)if(cv[x]+cap[t][x]<D[x])return;
 if(t==seg.size()){win=true;writes++;for(int i:chosen)wit.push_back(A[i].id);return;}
 for(auto &o:seg[t]){int n=chosen.size();for(int i:o.idx)chosen.push_back(i);for(int x=0;x<63;x++)cv[x]+=o.v[x];rec(rec,t+1);for(int x=0;x<63;x++)cv[x]-=o.v[x];chosen.resize(n);if(win)return;}};dfs(dfs,0);}
void run(int l,Nec const&sel)""")
sub("cnt[l]++;\n if(l==stopLevel)", "cnt[l]++;if(l==stopcy()&&stopLevel==6){final_cyc(sel);return;}\n if(l==stopLevel)")
sub("int main(int ac,char**av){ifstream", "int main(int ac,char**av){if(ac>5)opdim=atoi(av[5]);assert(opdim==2||opdim==3||opdim==5);ifstream")
sub('" cap-open "<<partial', '" cyc-drops "<<cyclicDrops<<" term "<<termNodes<<" cap-open "<<partial')
Path(sys.argv[1]).write_text(s)

