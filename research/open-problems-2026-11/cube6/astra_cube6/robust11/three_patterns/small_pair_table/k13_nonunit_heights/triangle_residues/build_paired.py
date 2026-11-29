from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/'build_reverse_degrees.py').read_text();u=s.index('exec(compile(s,str(p');extra='''a=s.index("out=Path(sys.argv[1]);")
# The Quota layer is embedded to keep the original independently tested engine unmodified.
s=s[:a]+"""qa=(p/'degree_join.hpp').read_text().replace('decks++;rebuildY();','decks++;if(!PJoint::test(rows,high,omit))return;rebuildY();').replace('fs[i]=f;vertices','fs[i]=f;PJoint::actualdeg[i]=q-f;vertices')
s=s.replace('#include "'+str(p/'degree_join.hpp')+'"','#include "'+str(p/'pair_residue.hpp')+'"'+chr(10)+qa)
s=s.replace('Quota::prep();readSeeds','Quota::prep();PJoint::prep();PJoint::starprep();readSeeds').replace('if(!n){ww++;Rem=W0;','if(!n){PJoint::initPrice(W0,k);ww++;Rem=W0;').replace('ww=ne=ny=nd=ew=et=semivalid','PJoint::memo.clear();PJoint::visits=PJoint::pass=0;ww=ne=ny=nd=ew=et=semivalid').replace('<<" parity "<<Quota::parmatch','<<" signed-pair "<<PJoint::pass<<" parity "<<Quota::parmatch')
"""+s[a:]
''';s=s[:u]+extra+s[u:];exec(compile(s,str(p/'build_reverse_degrees.py'),'exec'),{'__file__':str(p/'build_reverse_degrees.py')})
