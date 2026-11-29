from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'atoms.cpp').read_text()
def sub(a,b):
 global s
 assert s.count(a)==1;s=s.replace(a,b)
sub('void checkleaf(U64 key){leaf++;','int largerY=0;vector<int>zpre;void checkleafPart(U64 key){')
sub('assert(!u);if(plantMode)', 'assert(!u);if(!zpre.empty()&&!zz.empty()&&zpre.back()>zz.front())continue;zz.insert(zz.begin(),zpre.begin(),zpre.end());if(plantMode)')
sub('inline int distance','void checkleaf(U64 target){leaf++;auto f=[&](auto&&self,int st,int n,U64 val)->void{if(!n){checkleafPart(val);return;}for(int j=st;j<35;j++){zpre.push_back(j);self(self,j,n-1,val+3*g[j]);zpre.pop_back();if(got)return;}};f(f,0,largerY,target);}\ninline int distance')
sub('tabulate(cnt[5]);orderAtoms.clear();','largerY=max(0,cnt[5]-6);tabulate(min(6,cnt[5]));orderAtoms.clear();')
(p/'atoms_extended.cpp').write_text(s)
