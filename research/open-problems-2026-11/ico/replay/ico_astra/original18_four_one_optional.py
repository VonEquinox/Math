"""Exactly four true height failures, up to one further direct original point. If actual model has 18 generators and five in E, it needs 25 remaining native crosses for its 13 off-plane points. SAME full rich-star locus (indeed the true surplus rises from ten to eleven) then drop one specified native before counting endpoints. It is not legitimate to infer this from no fourteen-endpoint crossing model without rechecking every open pencil."""
import original18_four_real_slopes as m,inspect
from original18_four_real_slopes import *
def main():
 s=inspect.getsource(m.compile1);old="if(id[0]+id[1]<=14)";new="int orig0=set<U>(G[0].begin(),G[0].end()).size(),orig1=set<U>(G[1].begin(),G[1].end()).size();for(int m0=0;m0<C.size();m0++){int a=orig0-(__builtin_popcount(G[0][m0])==1),b=orig1-(__builtin_popcount(G[1][m0])==1);if(a>b)swap(a,b);id[0]=a;id[1]=b;if(a+b<=13)";s=s.replace(old,new).replace('<<id[1]<<endl;\')','<<id[1]<<endl;}\')')
 ns={};exec(s,m.__dict__,ns);f1=ns['compile1'];ss=inspect.getsource(m.one).replace("m+'_real.json'","m+'_one_direct_real.json'").replace('TRUE18 D','TRUE18-oneDIRECT D').replace('TRUE18 REAL PLANE','TRUE18-oneDIRECT REAL PLANE');nn={};exec(ss,m.__dict__,nn);one=nn['one']
 with TemporaryDirectory()as td:
  t=Path(td);ex={i:f1(i,t)for i in [4,5]};cpp=t/'plane.cpp';pl=t/'plane';c=(h/'nearfull_grid_extremal_planes.cpp').read_text();a=c.index('int x=sets[0].size()');b=c.index('++',a);c=c[:a]+'for(int j=0;j<n;j++){int x=sets[0].size()-sets[0].count(1u<<j),y=sets[1].size()-sets[1].count(1u<<j);if(x>y)swap(x,y);G[{x,y}]++;}'+c[c.index(';',b)+1:];cpp.write_text(c);subprocess.run(['g++','-O3','-std=c++20','-I',h,'-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',cpp,'-o',pl],check=True)
  for f in sorted((h/'original18_fourdef').glob('*_flats.json')):one(f,ex,pl)
if __name__=='__main__':main()
