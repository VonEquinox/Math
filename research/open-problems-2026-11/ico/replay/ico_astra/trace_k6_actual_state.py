"""Record one registry-originated true source and an actual partial native branch whose K6 constraints independently require opposite pair amplitude signs. Not a made-up full factor. The input, exact allowed target domains, and full search result are retained for separate algebraic verification."""
from pathlib import Path
import os,sys,json,subprocess
p=Path(__file__).resolve().parent;D=p/'ten_nine';T=p/'nine_true_top'
def make():
 s=(D/'k6AmplitudeNative9.cpp').read_text();src='if(!acValid(eq,g)){if(!sampleAC)';s=s.replace(src,'int oldconf=acPair+acGeneral;if(!acValid(eq,g)){if(!sampleAC && acPair+acGeneral>oldconf)');assert 'oldconf' in s
 token='cerr<<" real labels ";for(M v=used&mustNative;';assert token in s;s=s.replace(token,'cerr<<" candidateDomains ";for(M v=mustNative;v;v&=v-1){int j=__builtin_ctzll(v);cerr<<j<<":"<<dp[j]<<",";}cerr<<" real labels ";for(M v=used&mustNative;')
 o=D/'k6TraceActual.cpp';o.write_text(s);subprocess.run(['g++','-O1','--param','ggc-min-expand=10','--param','ggc-min-heapsize=16384','-std=c++17','-I',str(p),o,'-o','/tmp/ico9sixpure/k6TraceActual'],check=True)
def run(i,m):
 v=next(w[4:]for w in json.load((T/'run38.json').open())if w[0]==i);v[0]=f'xs38_{i}_{m} '+v[0].split(' ',1)[1];H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];arg='\n'.join(H+['1',*v])+'\n'
 with(D/f'K6z{i}_{m}.log').open('w')as w,(D/f'K6z{i}_{m}.trace').open('w')as f:subprocess.run(['/tmp/ico9sixpure/k6TraceActual','75000','8'],input=arg,text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=w,stderr=f,check=True)
if __name__=='__main__':
 if len(sys.argv)==1:make();run(222,4091);run(4514,2047)
 else:run(*map(int,sys.argv[1:]))
