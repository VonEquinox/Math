from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else d.with_name(d.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_owner_first.py',src.with_suffix('')],check=True)
s=src.read_text();a=s.index('int main(int argc,char**argv)');s=s[:a]+r'''int main(){init();ReverseZero::prep();ReverseZero::initializeU();cout<<"READY OWNERSTREAM"<<endl;while(cin>>name>>k>>h){for(int&i:cnt)cin>>i;ReverseZero::ZZ w{};for(int &n:w)cin>>n;assert(cin);ReverseZero::roots={w};ReverseZero::kr=k%3;setup();ReverseZero::capR=T+cnt[3]+cnt[4];PJoint::memo.clear();PJoint::visits=PJoint::pass=0;ReverseZero::run();}return 0;}''';f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
