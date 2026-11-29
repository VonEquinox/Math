from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'build_reverse_joint.py').read_text().replace("str(p/'orientation_xor.hpp')", "str(p/'orientation_xor.hpp')").replace("s+='#include '", "s+='#include '")
a=s.index("out=Path(sys.argv[1]);")
s=s[:a]+'''sx=s.index('#include "'+str(p/'orientation_xor.hpp')+'"')+len('#include "'+str(p/'orientation_xor.hpp')+'"')
s=s[:sx]+chr(10)+'#include "'+str(p/'degree_join.hpp')+'"'+s[sx:]
s=s.replace('Joint::run();atom.resize(save)','Quota::run();atom.resize(save)').replace('preSwap();Joint::prep();readSeeds','preSwap();Quota::prep();readSeeds').replace('ww=ne=ny=nd=ew=et=semivalid','Quota::raw=Quota::mod3=Quota::decks=Quota::degreepat=Quota::parmatch=0;ww=ne=ny=nd=ew=et=semivalid').replace('<<Joint::tot','<<Quota::raw').replace('<<Joint::filter3','<<Quota::mod3').replace('<<" span "<<Joint::spanpass<<" parity "<<Joint::mitm','<<" degrees "<<Quota::degreepat<<" native-decks "<<Quota::decks<<" parity "<<Quota::parmatch')
s=s.replace('cnt[5]<=12','cnt[5]<=16').replace('tabulate(min(5,cnt[5]))','tabulate(min(cnt[5]>=9?6:5,cnt[5]))')
'''+s[a:]
exec(compile(s,str(p/'build_reverse_joint.py'),'exec'),{'__file__':str(p/'build_reverse_joint.py')})
