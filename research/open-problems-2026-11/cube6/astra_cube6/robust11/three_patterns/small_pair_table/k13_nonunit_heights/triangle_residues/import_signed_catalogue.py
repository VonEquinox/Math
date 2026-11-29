"""Independent coverage of signed-potential tiers. Only full native YES/NO accepted, after real B-only witness controls and independent orbit-count audit. Partial tiers cannot complete a native d suite."""
from pathlib import Path
from collections import defaultdict
import ast,re,json,sys
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';J=json.loads((p.parent/'k13m32/all.json').read_text());schedules={v[0]:list(map(int,v[1:]))for q in (p/'degrees-wide.jobs',p/'zero-wide.jobs')for v in(map(str.split,q.read_text().splitlines()))};out=[];groups=defaultdict(dict)
def audit(id,L,e):
 if id=='839-6':src='signed839d6-cold-audit.log'
 elif id=='839-5':src='signed839d5-cold-audit.log'
 else:src=f'signed-L{L}E{e}.audit'
 txt=(p/src).read_text();assert txt.startswith('PASS all signed potentials via independent 60x');line=txt.splitlines()[1];assert line.startswith(f'parameters 13 {L} {e} unlabelled ');total=int(line.split(' unlabelled ')[1].split()[0]);kind=dict(ast.literal_eval(line.split('by mandatory E cost ')[1].split(' labelled ')[0]));assert sum(kind.values())==total;return total,kind
def probe(f):
 zz=f.read_text().splitlines()
 if not zz:return
 z=zz[-1].split()
 if not z or z[0]!='SIGNED_POTENTIAL':return
 assert z[4:8]==['mode','1','verdict','NO'],(str(f),z[:12]);id=z[1];d=int(id.split('-')[-1]);tier=int(z[3]);m={z[i]:int(z[i+1])for i in range(8,len(z),2)};assert m['actual-oriented']==0 and len(m)==len(z[8:])//2
 i=int(id.split('-')[0]);_,a,b,c,e,P,T,h,_,RR,_,ss=J[i];k,hf,af,bf,cf,df,ef,y,q=schedules[id];assert (k,h,hf,a,b,c,d,e)==(13,8,8,af,bf,cf,df,ef) and not RR[0]and not ss and a+b+c+d+e+y+q==32
 total,kind=audit(id,T+d-2*e+3*y,e);assert m['allB']==total and m['tierB']==m['ternary'] and m['tierB']==(total if tier<0 else kind.get(e-tier,0))
 ctl='ylate-signed-controls.log'if '-ylate-'in f.name else 'incident-signed-controls.log'if '-incident-'in f.name else 'cutfirst-signed-controls.log'if '-cutfirst-'in f.name else 'release-signed-controls.log'if '-release-'in f.name else 'indexop-signed-controls.log'if '-indexop-'in f.name else 'graph-signed-controls.log'if '-graph-'in f.name else 'lean-signed-controls.log'if '-lean-'in f.name else 'binary-signed-controls.log'if '-binary-'in f.name else 'signed-unpinned-controls.log'
 v=(p/ctl).read_text();assert v.count('full128 independently multiplied')==3 and 'genuine decks 64' in v
 groups[id][tier]=(m,f.name);return True
for f in sorted([*p.glob('signed-fibres-*.log'),*p.glob('signed839d6-*tier*.log'),*p.glob('signed839d5-*tier*.log')]):probe(f)
for id,G in sorted(groups.items()):
 i,d=map(int,id.split('-'));_,a,b,c,e,P,T,h,_,RR,_,ss=J[i];_,_,_,_,_,_,_,y,q=schedules[id];allB,K=audit(id,T+d-2*e+3*y,e);must={e-k for k,c in K.items()if c};sel=[-1]if -1 in G else sorted(set(G)&must)
 covered=sum(G[j][0]['tierB']for j in sel);print('signed-native',id,'finished tiers',sel,'count',covered,'/',allB,'source',[G[j][1]for j in sel]);assert covered<=allB
 if covered==allB:out.append(f'COMPLETE {id} NO P {P} T {T} frames {allB+1} signed-potentials {allB} native-tiers {len(sel)} orientations 0')
if len(sys.argv)>1 and sys.argv[1]=='save':(n/'h8-signed-catalogue-complete.log').write_text(''.join(u+'\n'for u in out))
print('PASS completed signed native d-suites',len(out))
