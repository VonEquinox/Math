from native_k6_dual_sign_atlas import *
def normal_type(o):
 m,n0,qs,sig,circ,marks,ori=o;ds={k:v for k,v in circ};r=3 if any(t in(1,4)for t in ds.values())else 2;pco=set();pairs=set();eye=[]
 if r!=3:return (m,r,None,0)
 if m<=4:return(m,r,'projective frame',sum(v==2 for v in ds.values()))
 if m==5:
  # Gale dual has rank 2. A nonloop pair a,b is parallel iff its complementary triple is not a basis of N. Loops = every Gale basis misses a. At most three residual projective directions ⇒ representation is unique up to projective transformation / diagonal scalar gauges, over R.
  pair={(a,b):ds[tuple(j for j in range(m)if j not in(a,b))]!=2 for a,b in combinations(range(m),2)};active={i for (a,b),v in pair.items()if v for i in(a,b)};dirs=[]
  for i in sorted(active):
   if all(pair[tuple(sorted((i,c)))]for c in dirs):dirs.append(i)
  return(m,r,len(dirs),len(active))
 return(m,r,-1,0)
def prepare(outname):
 U=set(json.load((T/'live37.json').open()));Z={int(s[0]):s for l in(p/'nine_allpure/byN/n37.dat').open()if(s:=l.split())and int(s[0])in U};rid={int(s[1])for s in Z.values()};D={j:list(map(int,l.split()[2:]))for j,l in enumerate((p/'nine_one_opp/rankcharts.dat').open())if j in rid};stats=Counter();out={}
 for i,_,n,ng,*v in json.load((T/'run37.json').open()):
  if i not in U or i in out:continue
  c=list(map(int,v[0].split()[2:2+n]));g=list(map(int,v[-2].split()));s=list(map(int,v[-1].split()));d=sign_num(D[int(Z[i][1])],Z[i]);b=bounds(d,c,s,g[:11],g[11:]);assert b is not None and not any(k not in(1,2,4)for k in b[2]);stats[normal_type(b)]+=1;out[i]=b
 (T/outname).write_text(json.dumps(out,separators=(',',':')));print('actual joint normal projective types of remaining physical nine-axis N37',len(out),'Gale-dual record m/r/#directions/active',dict(stats),flush=True)
if __name__=='__main__':prepare('dualMatroid37.json')
