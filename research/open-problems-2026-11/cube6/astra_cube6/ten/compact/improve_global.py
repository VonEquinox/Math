"""Strengthen the new graph-free exact solver by common marginal and a planted path test."""
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'global.cpp').read_text()
assert 'fullDescriptor' not in s
s=s.replace('bool isoViable(int l,Nec const&sel){','array<int,120>fullDescriptor{};\nbool isoViable(int l,Nec const&sel){')
s=s.replace('if(labels[i-1]<labels[i])return false;\n return true;','''if(labels[i-1]<labels[i])return false;
 if(l>singletonSur&&l<7){array<int,120> residual=fullDescriptor,upper{};for(int k=0;k<120;k++){
    for(int i=0;i<l;i++)residual[k]-=labels[i][k];upper[k]=(7-l)*labels[l-1][k];
  }if(upper<residual)return false;}
 return true;''')
a='int ones=0,sp=0;for(int j=0;j<12;j++){auto at=find_if(A.begin(),A.end(),[j](auto&t){return t.fam==j;});'
assert a in s
s=s.replace(a,a+'''for(auto c:at->a)if(j==11)fullDescriptor[0]+=(c==1)*reservePlan[j];else fullDescriptor[1+9*j+4+c]+=reservePlan[j];''')
needle='setup();cout<<g<<" split levels";'
assert needle in s
s=s.replace(needle,'''setup();if(ac>=7){string planted=av[6];replace(planted.begin(),planted.end(),',',' ');stringstream ss(planted);vector<int> ids;for(int ti;ss>>ti;)ids.push_back(ti);assert(ids.size()==25);array<int,12>q{};for(int id:ids){assert(id>=0&&id<A.size()&&A[id].id==id);q[A[id].fam]++;}
for(int j=0;j<12;j++)assert(q[j]==reservePlan[j]);
for(int l=0;l<7;l++){map<int,int>u;for(int id:ids)u[L[l].id[id]]++;Nec sel(u.begin(),u.end());vector<int>cm;assert(isoViable(l,sel)&&viable(l,sel,cm));for(int i=0;i<L[l].P.size();i++)if((L[l].P[i]&singleMask)==L[l].P[i])assert(cm[i]==singletonDemand(L[l].P[i]));
 if(l<6){map<int,int>nx;for(int id:ids)nx[L[l+1].id[id]]++;for(auto[j,n]:sel){auto&b=L[l].b[j];vector<unsigned char>dest;for(int z:b.child)dest.push_back(nx[z]);const auto&v=options(l,j,n);assert(any_of(v.begin(),v.end(),[&](auto&c){return c.q==dest;}));}
 for(int i=0;i<L[l].P.size();i++)if(L[l].kid[i].size()==2){int a=L[l].kid[i][0],b=L[l].kid[i][1];if(pc(L[l+1].P[b])<pc(L[l+1].P[a]))swap(a,b);int h=0;for(auto[j,m]:nx)h+=m*L[l+1].b[j].qt[a];if((L[l+1].P[a]&singleMask)==L[l+1].P[a])assert(h==singletonDemand(L[l+1].P[a]));else assert(h>=L[l+1].de[a]&&cm[i]-h>=L[l+1].de[b]);}}
}cout<<"PASS: exact planted 25-plane assignment admitted at all 7 cut-graph-free levels incl. options, split intervals, symmetry, quota, all price tests"<<endl;return 0;}cout<<g<<" split levels";''')
(p/'global2.cpp').write_text(s)
