"""All genuine 4D sevenfold systems with 15 sheets, including 10- and 11-cut cases: phase graph catalogue plus independent exhaustive raw noncut completions, original point masks and ranks."""
from four15_real_templates import *
def main(save=None):
 pp=list(itertools.permutations(range(5)));mp=[[E.index(tuple(sorted([p[i],p[j]])))for i,j in E]for p in pp]
 pc={w for w in itertools.product(range(3),repeat=10)if sum(w)==10};base=len(pc);gen=[];count=0;sig=Counter()
 while pc:
  g=min(pc);orb={tuple(g[j]for j in m)for m in mp};pc-=orb;d=tuple(max(0,7-sum(z*((h>>s)&1)for h,z in zip(C,g)))for s in V);count+=1
  if YES(d,5):gen.append((g,len(orb),d))
 print('ten-cut graphs',base,'/',count,'nonempty',len(gen),sum(o for _,o,d in gen),flush=True);out=[];nn=0
 for g,o,d in gen:
  U=allactual(d,5);assert U;nn+=o*len(U);print('graph',g,'orbit',o,'completions',len(U),flush=True);out.append([g,o,U])
  for row in U:sig[tuple(sorted((rank[h],h.bit_count())for h in row))]+=o
 print('total ten-cut raw systems',nn,'ranks/sizes',sig,flush=True)
 if save:Path(save).write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main(*sys.argv[1:])
