from ten_eight_native_reduced import *
def compile0():
 f=(P/'robustNative10.cpp').read_text();assert f.count('bool rec(M used,M pending)')==1;f=f.replace('bool rec(M used,M pending)',(h/'ten_eight_native_genuine.hpp').read_text()+'\nbool rec(M used,M pending)')
 f=f.replace('if(sz(uni)<sz(pending))return false;',"""if(!supportCyc(used,pending))return false;best=1000;uni=0;for(M tt=pending;tt;tt&=tt-1){int v=__builtin_ctzll(tt);uni|=domAll[v];if(sz(domAll[v])<=best){best=sz(domAll[v]);d=domAll[v];target=v;}}if(sz(uni)<sz(pending))return false;""")
 f=f.replace('for(M z=mustNative&~used;z;z&=z-1){int s=','for(M z=(sz(offA&used)<2?offA:mustNative)&~used;z;z&=z-1){int s=')
 f=f.replace('if(forced>=0&&(win<=best+2||sz(used)<=3))','if(forced>=0&&(win<=best+2||sz(used)<=3||sz(offA&used)<2))')
 f=f.replace('int nt;cin>>nt;','buildGenuine();int nt;cin>>nt;');f=f.replace('assert(mustNative);int anc=',"offA=0;for(int i=0;i<N;i++)if(sz(c[i])==3&&!(c[i]&3))offA|=bit(i);offCt=sz(offA);assert((offCt==4||offCt==5)&&!(offA&~mustNative));genuineFails=genuineTrim=0;assert(mustNative);int anc=")
 needle='for(int a=anc;';assert f.count(needle)==1;f=f.replace(needle,'anc=__builtin_ctzll(offA);'+needle)
 f=f.replace('<<"fiber-empty "','<<"source-genuine-fails "<<genuineFails<<" native-image-domain-trim "<<genuineTrim<<" fiber-empty "');q=P/'cyclicNative10.cpp';q.write_text(f);subprocess.run(['g++','-O2','-std=c++17','-I',str(h),q,'-o','/tmp/ico9sixpure/cyclicNative10'],check=True)
def runs(de,j,n,lim):
 import inspect
 s=inspect.getsource(run2).replace("dest=P/f'geom_e{de}_{j}.log'","dest=P/f'geom_e{de}_cyc{j}.log'").replace('/tmp/ico9sixpure/robustNative10','/tmp/ico9sixpure/cyclicNative10')
 s=s.replace('H=Path(','''pending=P/f'pendingDegree_{de}.json';U=[i for i in U if not pending.exists() or i in set(json.load(pending.open()))];H=Path(''')
 env=globals().copy();exec(s,env);env['run2'](de,j,n,lim)
if __name__=='__main__':compile0()if sys.argv[1]=='build'else runs(*map(int,sys.argv[1:]))
