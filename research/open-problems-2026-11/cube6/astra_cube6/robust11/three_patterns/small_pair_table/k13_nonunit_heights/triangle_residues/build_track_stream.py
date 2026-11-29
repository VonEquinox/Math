from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else dst.with_name(dst.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_track41.py',src.with_suffix('')],check=True)
s=src.read_text();aa=s.index('int main(int ac,char**av)');bb=s.index('assert(S<=capR',aa);s=s[:aa]+'''int main(){init();pre("'''+str(p.parent/'native_layers/ternary_parity.txt')+'''",nullptr);preAtoms();preSwap();Quota::prep();PJoint::prep();PJoint::starprep();QBridge::prep();cout<<"READY OWNERSTREAM"<<endl;while(cin>>name>>k>>h){for(int&i:cnt)cin>>i;I35 w{};for(int &n:w)cin>>n;assert(cin);seeds={w};setup();int S=T+cnt[3]+cnt[4];capR=S;Kr=k%3;'''+s[bb:];f=dst.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-mpopcnt',str(f),'-o',str(dst)],check=True)
