"""Six UNKNOWN ordinary support rectangles. Their true compulsory cells are obtained from fixed/upper magnitude of five balanced heights on one quotient line; no assumption that other labels are balanced or belong to Gamma at other defect vertices."""
from polar_ranktwo_five_relaxed import S,O
from pathlib import Path
import subprocess,sys,json
from itertools import combinations
A0={'k22a8':[(28,13),(3,28),(15,31),(22,22),(27,15),(1,14)],'k22a16':[(13,17),(2,27),(7,11),(6,9),(18,24),(1,8)],'k23':[(10,19),(16,13),(3,26),(12,29),(24,15),(1,12)]}
def gen(tag,path,E=None,anchors=None,q=6):
 if E is None:E=list(map(tuple,json.loads(Path('polar_ranktwo5_'+tag+'.json').read_text())['E']))
 if anchors is None:anchors=A0[tag]
 assert all(e in E for e in anchors);assert all(S[i][b]==O or S[a][j]==O for (i,j),(a,b)in combinations(anchors,2))
 clauses=[];vs={}
 def v(*a):
  if not a in vs:vs[a]=len(vs)+1
  return vs[a]
 def add(*a):clauses.append(a)
 for l in range(q):
  for i in range(30):
   for j in range(32):
    if S[i][j]==O:add(-v('u',i,l),-v('v',l,j))
  if l<len(anchors):
   i,j=anchors[l];add(v('u',i,l));add(v('v',l,j))
  # Maximalization safe ONLY for the bare binary cover here.
  for i in range(30):add(v('u',i,l),*(v('v',l,j)for j in range(32)if S[i][j]==O))
  for j in range(32):add(v('v',l,j),*(v('u',i,l)for i in range(30)if S[i][j]==O))
 for e,(i,j)in enumerate(E):
  qq=[v('z',e,l)for l in range(q)];add(*qq)
  for l,z in enumerate(qq):a=v('u',i,l);b=v('v',l,j);add(-z,a);add(-z,b);add(z,-a,-b)
 text='p cnf %d %d\n'%(len(vs),len(clauses))+''.join(' '.join(map(str,a))+' 0\n'for a in clauses);Path(path).write_text(text);print(tag,f'unrestricted anchored {q}-cover CNF',len(vs),len(clauses),'cells',len(E),flush=True)
if __name__=='__main__':gen(sys.argv[1],sys.argv[2])
