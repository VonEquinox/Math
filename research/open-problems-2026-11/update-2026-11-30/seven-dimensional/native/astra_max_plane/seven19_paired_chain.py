"""Replace the universal S8 flag by the four-pair wreath-product stabilizer flag. Leaf is still the same labelled 127 point capacities; every child allocation is enumerated. Used only for the perfect matching cut graph."""
from pathlib import Path
import sys
s=(Path(sys.argv[1])).read_text()
s=s.replace('int pkey(int i,int fm)',r'''array<array<int,2>,4>pairs;
int pairkey(int i,int l){int a=i+1;auto tag=[&](int t){array<int,4>v;for(int j=0;j<4;j++){int x=t>>pairs[j][0]&1,y=t>>pairs[j][1]&1;v[j]=j<l?2*x+y:x+y;}sort(v.begin()+l,v.end());int k=0;for(int z:v)k=4*k+z;return k;};return min(tag(a),tag(255^a));}
int ignorekey(int i,int fm)''')
s=s.replace('for(int l=0;l<8;l++){auto&o=L[l]','for(int l=0;l<5;l++){auto&o=L[l]').replace('int k=pkey(i,fm);','int k=pairkey(i,l);')
a='map<array<int,9>,int>mp;for(int i=0;i<A.size();i++){auto k=A[i].a;for(int j=0;j<8;j++)k[1+j]=A[i].a[1+ord[j]];sort(k.begin()+1+l,k.end());'
b='map<pair<array<int,9>,int>,int>mp;for(int i=0;i<A.size();i++){auto c=A[i].a;array<array<int,2>,4>p;for(int j=0;j<4;j++){p[j]={A[i].a[1+pairs[j][0]],A[i].a[1+pairs[j][1]]};if(j>=l)sort(p[j].begin(),p[j].end());}sort(p.begin()+l,p.end());for(int j=0;j<4;j++){c[1+2*j]=p[j][0];c[2+2*j]=p[j][1];}auto k=make_pair(c,A[i].type);'
assert a in s;s=s.replace(a,b).replace('assert(s.size()==1||s.size()==2);','assert(s.size()>=1&&s.size()<=4);').replace('if(l==7){win=true;','if(l==4){win=true;')
a='if(o.kid[x].size()==2){int a=o.kid[x][0],b=o.kid[x][1];if(pc(nx.P[a])>pc(nx.P[b]))swap(a,b);axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[x]-nx.de[b]);}'
b='if(o.kid[x].size()>1){int rem=cm[x]-o.de[x];for(int j:o.kid[x]){axis.push_back(j);lo.push_back(nx.de[j]);hi.push_back(nx.de[j]+rem);}}'
assert a in s;s=s.replace(a,b)
s=s.replace('for(int&i:ord)f>>i;for(int&i:D)', 'for(int&i:ord)f>>i;int ma[8];fill(ma,ma+8,-1);int bit=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,bit++)if(g>>bit&1){assert(ma[i]<0&&ma[j]<0);ma[i]=j;ma[j]=i;}int pn=0;for(int i:ord)if(ma[i]>=0){int j=ma[i];pairs[pn++]={i,j};ma[i]=ma[j]=-1;}assert(pn==4);for(int&i:D)')
# For multiple distinct root bins satisfying ONE feature quota, never demand the whole quota in each bin.
s=s.replace('int m=o.b.size(),nc=K+o.P.size();','int m=o.b.size(),nc=K+o.P.size();vector<int>nper(quota.size());for(auto&b:o.b)nper[b.ty]++;')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);','int mi=nper[b.ty]==1?max(0,quota[b.ty]):0,mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);')
s=s.replace('Sel s;vector<int>y(nc);auto root=', 'Sel s;vector<int>y(nc),left=quota;vector<int>last(quota.size(),-1);for(int i=0;i<m;i++)last[o.b[ids[i]].ty]=i;auto root=')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min({rem,b.cap,quota[b.ty]>=0?quota[b.ty]:h});for(int z=mi;z<=mx;z++){if(z)s.emplace_back(j,z);','int mi=last[b.ty]==i?max(0,left[b.ty]):0,mx=min({rem,b.cap,quota[b.ty]>=0?left[b.ty]:h});for(int z=mi;z<=mx;z++){if(quota[b.ty]>=0)left[b.ty]-=z;if(z)s.emplace_back(j,z);')
s=s.replace('r(r,i+1,rem-z);for(int k=0;k<nc;k++)','r(r,i+1,rem-z);if(quota[b.ty]>=0)left[b.ty]+=z;for(int k=0;k<nc;k++)')
Path(sys.argv[2]).write_text(s)
