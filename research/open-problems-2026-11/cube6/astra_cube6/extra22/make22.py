from pathlib import Path
p=Path(__file__).parent
s=(p.parent/'upper_independent.cpp').read_text().replace('#include <vector>','#include <vector>\n#include <unordered_set>')
s=s.replace('int targetK=31;','int targetK=22;')
start=s.index('vector<pair<R,int>> defects(){');end=s.index('struct Cases',start)
new=r'''
using code=uint64_t;
code toCode(const R&p){code a=0;for(int j:p)a=(a<<6)+j;return a;}
bool poss(const R&p){
 int d=0;Bv v{};for(int j:p){int u=split[j];int w=pop(u)==3?1:-1;d+=(w<0);for(int i=0;i<7;i++)if(u>>i&1)v[i]+=w;}
 int cap=(7*targetK+6-5*d)/30;for(int a=0;a<5;a++){int s=0;for(int i=0;i<7;i++)s+=((a-v[i])%5+5)%5;if(s<=cap)return true;}return false;
}
vector<R> extend(const vector<R>& prev,const vector<int>& add,bool last){
 unordered_set<code> seen;vector<R> next;
 for(auto &r:prev)for(int val:add){
  R w=r;w.push_back(sr[val]);sort(w.begin(),w.end());if(last&&!poss(w))continue;
  if(seen.count(toCode(w)))continue;
  R best=w,im(w.size());
  for(auto&perm:pm){
   for(size_t i=0;i<w.size();i++)im[i]=sr[perm[split[w[i]]]];
   sort(im.begin(),im.end());seen.insert(toCode(im));if(im<best)best=im;
  }
  next.push_back(best);
 }sort(next.begin(),next.end());return next;
}
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;for(int d=0;d<=3;d++){
  int n=6-2*d;vector<R> s(1);for(int j=0;j<d;j++)s=extend(s,edge,j+1==d&&!n);
  for(int j=0;j<n;j++)s=extend(s,tr,j+1==n);
  for(auto&r:s)ret.push_back({r,0});cerr<<"d="<<d<<" permitted-profile-orbits="<<s.size()<<endl;
 }sort(ret.begin(),ret.end());return ret;
}
'''
s=s[:start]+new+s[end:]
s=s.replace('7*targetK+3-5*d','7*targetK+6-5*d')
s=s.replace('for(int i=0;i<(int)d.size();i++){Cases h(i,d[i].first,f,cs);h.run();}',r'''int lo=ac>2?atoi(av[2]):0,hi=ac>3?atoi(av[3]):(int)d.size();
 ofstream prof(pre+"-defects.txt");for(int i=0;i<(int)d.size();i++){
 prof<<i;for(int j:d[i].first)prof<<' '<<split[j];prof<<'\n';
 if(i<lo||i>=hi)continue;Cases h(i,d[i].first,f,cs);h.run();f.flush();cs.flush();}''')
(p/'upper22.cpp').write_text(s)
