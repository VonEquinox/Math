"""Use coordinate twin classes of given simple graph as a stabilizer flag. No symmetry imposed on any completion; the mark order is a mere indexing choice."""
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text();s=s.replace('int pkey(int i,int fm)',r'''vector<vector<int>>tw;vector<int>marks;int lastL;
int pointkey(int i,int l){int a=i+1;auto ch=[&](int u){int fm=0,k=0;for(int j=0;j<l;j++){fm|=1<<marks[j];k=2*k+((u>>marks[j])&1);}for(auto&t:tw){int s=0,free=0;for(int h:t)if(!(fm>>h&1)){s+=(u>>h)&1;free++;}k=(1+free)*k+s;}return k;};return min(ch(a),ch(255^a));}
int ignorekey(int i,int fm)''')
s=s.replace('for(int l=0;l<8;l++){auto&o=L[l]','for(int l=0;l<=lastL;l++){auto&o=L[l]').replace('int k=pkey(i,fm);','int k=pointkey(i,l);')
a='map<array<int,9>,int>mp;for(int i=0;i<A.size();i++){auto k=A[i].a;for(int j=0;j<8;j++)k[1+j]=A[i].a[1+ord[j]];sort(k.begin()+1+l,k.end());'
b='map<pair<array<int,9>,int>,int>mp;for(int i=0;i<A.size();i++){int fm=0;auto c=A[i].a;for(int j=0;j<l;j++)fm|=1<<marks[j];int pos=1;for(int j=0;j<l;j++)c[pos++]=A[i].a[1+marks[j]];for(auto&t:tw){int st=pos;for(int h:t)if(!(fm>>h&1))c[pos++]=A[i].a[1+h];sort(c.begin()+st,c.begin()+pos);}assert(pos==9);auto k=make_pair(c,A[i].type);'
assert a in s;s=s.replace(a,b).replace('if(l==7){win=true;','if(l==lastL){win=true;')
s=s.replace('for(int&i:ord)f>>i;for(int&i:D)', '''for(int&i:ord)f>>i;int adj[8]={},bit=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,bit++)if(g>>bit&1){adj[i]|=1<<j;adj[j]|=1<<i;}for(int j:ord){bool ok=false;for(auto&t:tw){int i=t[0];if(((adj[i]^adj[j])&~((1<<i)|(1<<j)))==0){t.push_back(j);ok=true;break;}}if(!ok)tw.push_back({j});}for(int i:ord)for(auto&t:tw)if(find(t.begin(),t.end()-1,i)!=t.end()-1)marks.push_back(i);lastL=marks.size();for(int&i:D)''')
s=s.replace('int m=o.b.size(),nc=K+o.P.size();','int m=o.b.size(),nc=K+o.P.size();vector<int>nper(quota.size());for(auto&b:o.b)nper[b.ty]++;')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);','int mi=nper[b.ty]==1?max(0,quota[b.ty]):0,mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);')
s=s.replace('Sel s;vector<int>y(nc);auto root=', 'Sel s;vector<int>y(nc),left=quota;vector<int>last(quota.size(),-1);for(int i=0;i<m;i++)last[o.b[ids[i]].ty]=i;auto root=')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min({rem,b.cap,quota[b.ty]>=0?quota[b.ty]:h});for(int z=mi;z<=mx;z++){if(z)s.emplace_back(j,z);','int mi=last[b.ty]==i?max(0,left[b.ty]):0,mx=min({rem,b.cap,quota[b.ty]>=0?left[b.ty]:h});for(int z=mi;z<=mx;z++){if(quota[b.ty]>=0)left[b.ty]-=z;if(z)s.emplace_back(j,z);')
s=s.replace('r(r,i+1,rem-z);for(int k=0;k<nc;k++)','r(r,i+1,rem-z);if(quota[b.ty]>=0)left[b.ty]+=z;for(int k=0;k<nc;k++)')
# Always expose general-cap parent composition branches with exact available residuals.
Path(sys.argv[2]).write_text(s)
