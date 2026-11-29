from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'cut_virtual_mitm.cpp').read_text()
s=s.replace('vector<pair<U,uint32_t>>tmp;','U hashk(U a){a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;a*=0x94d049bb133111ebULL;return a^(a>>31);}\nvector<int32_t>head,links;vector<pair<U,uint32_t>>tmp;')
s=s.replace('sort(tmp.begin(),tmp.end());auto goal','int hsz=1;while(hsz<2*int(tmp.size()))hsz*=2;head.assign(hsz,-1);links.resize(tmp.size());for(int j=0;j<int(tmp.size());j++){auto k=hashk(tmp[j].first)&(hsz-1);links[j]=head[k];head[k]=j;}auto goal')
a='auto i=lower_bound(tmp.begin(),tmp.end(),make_pair(q,uint32_t(0)));while(i!=tmp.end()&&i->first==q){emit(L,i->second);i++;}'
b='for(int j=head[hashk(q)&(hsz-1)];j>=0;j=links[j])if(tmp[j].first==q)emit(L,tmp[j].second);'
assert a in s;s=s.replace(a,b);(p/'cut_fast_virtual.cpp').write_text(s)
