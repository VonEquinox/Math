"""All nine-direction actual one-zero 6D-original-shore candidates. The at-most-one-zero deletion theorem already handles z>1; z=0 remains open. Exact six-triple and six-line old strata are discharged independently, not silently omitted."""
from pathlib import Path
import subprocess,sys,os
h=Path(__file__).resolve().parent;D=h/'nine_zero9'
def run(shard,shards):
 from nine_two_rich_scan import base,main
 s=base+main;s=s.replace('assert(ac==3);','assert(ac==5);int shard=atoi(av[3]),shards=atoi(av[4]);').replace('for(int z=0;z<=2;z++)gen(0,11-z,z);','gen(0,10,1);assert(ds.size()==3456);')
 key='int ci,old,nz,rich,nch=0;';S=r'''
 map<int,vector<uint64_t>>plane;int words=(ds.size()+63)/64;
 auto planehash=[&](const array<int,9>& v)->int{int h=0;for(int s:v)h=3*h+1+s;return min(h,19682-h);};
 auto fetch=[&](const array<int,9>&v){int h=planehash(v);auto [it,n]=plane.try_emplace(h);if(n){auto&m=it->second;m.assign(words,0);for(int j=0;j<ds.size();j++){int p=0,q=0;for(int i=0;i<9;i++)if(v[i]){p+=ds[j].m[2*i+(v[i]<0)];q+=ds[j].m[2*i+(v[i]>0)];}if(11-p-q+p*q>=12)m[j>>6]|=1ull<<(j&63);}}return &it->second;};
 '''
 s=s.replace(key,S+key).replace('assert(ci==nch++);T q{}','assert(ci==nch++);T q{}').replace(' vector<int>terms;',' if(ci%shards!=shard)continue;vector<int>terms;')
 search='vector<M>A;set<M>X;'
 s=s.replace(search,r'''
 vector<uint64_t>fit(words,~0ull);for(int x=0;x<9;x++)for(int y=0;y<x;y++){auto p=fetch(q[x][y]);for(int w=0;w<words;w++)fit[w]&=(*p)[w];}
 vector<int>live;for(int j=0;j<ds.size();j++){cnt++;if(sig[j]<10)stats[-1]++;else if((fit[j>>6]>>(j&63))&1)live.push_back(j);else stats[0]++;}if(live.empty())continue;
 '''+search)
 s=s.replace('for(int di=0;di<ds.size();di++){cnt++;int h=sig[di];if(h<10){stats[-1]++;continue;}','for(int di:live){int h=sig[di];assert(h>=10);').replace('if(nch%50==0)','if(nch%5000<shards)').replace('all nine-direction two-intersecting-rich sign charts','all remaining actual zero-slot nine-direction intersecting native sign charts')
 f=D/f'scan{shard}.cpp';f.write_text(s);exe=f'/tmp/ico_9z1_{shard}';subprocess.run(['g++','-O3','-std=c++17',f,'-o',exe],check=True)
 subprocess.run([exe,D/'charts.dat',D/f'survive{shard}.dat',str(shard),str(shards)],check=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
