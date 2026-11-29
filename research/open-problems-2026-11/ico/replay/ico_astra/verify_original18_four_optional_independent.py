"""Drop one arbitrary nonfailure from each exact native endpoint partition, here identified by literal 32-vectors. Coupled second-prime positive/negative high-star enumeration independent of the initial merged quota and its canonical-star checker."""
import verify_original18_four_slopes_independent as v
from verify_original18_four_slopes_independent import *
def main():
 src=inspect.getsource(v.comp);mark=" s=s[:a]+st+s[b:]";ins=""" st=st.replace('set<array<K,32>>L[2];','set<array<K,32>>L[2];vector<array<K,32>>seq[2];').replace('L[0].insert(a);L[1].insert(b);','L[0].insert(a);L[1].insert(b);seq[0].push_back(a);seq[1].push_back(b);').replace('if(x+y<=14)cout', 'for(int it=0;it<C.size();it++){x=(int)L[0].size()-(count(seq[0].begin(),seq[0].end(),seq[0][it])==1);y=(int)L[1].size()-(count(seq[1].begin(),seq[1].end(),seq[1][it])==1);if(x>y)swap(x,y);if(x+y<=13)cout').replace('<<y<<endl;}', '<<y<<endl;}}')
""";assert mark in src;src=src.replace(mark,ins+mark);ns={};exec(src,v.__dict__,ns)
 rr=inspect.getsource(v.main).replace("raw=inspect.getsource(one);","raw=inspect.getsource(one).replace(\"m+'_real.json'\",\"m+'_one_direct_real.json'\");").replace("f.name.replace('_flats.json','_real.json')","f.name.replace('_flats.json','_one_direct_real.json')").replace(".replace('if(!nd||inc[i][l])','if(true)')",".replace('if(!nd||inc[i][l])','if(true)').replace('int x=sets[0].size(),y=sets[1].size();if(x>y)swap(x,y);G[{x,y}]++;','for(int j=0;j<n;j++){int x=sets[0].size()-sets[0].count(1u<<j),y=sets[1].size()-sets[1].count(1u<<j);if(x>y)swap(x,y);G[{x,y}]++;}')").replace('PASS separate side quotas','PASS one additional direct target, separate side quotas')
 out={};exec(rr,dict(v.__dict__,comp=ns['comp']),out);out['main']()
if __name__=='__main__':main()
