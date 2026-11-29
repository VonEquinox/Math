from gale_map_data import *
def gen0(n):
 S=load(False);S=list(zip(*S))if n==32 else S;faces={tuple(i for i,v in enumerate(r)if v==(0,0))for r in S};edges={tuple(sorted(set(f)&set(g)))for f,g in combinations(faces,2)if len(set(f)&set(g))==2};F=sorted(faces|edges)
 W=[]
 for w,c0 in sorted(ordertypes().items(),key=lambda x:len(x[1])):
  if len(c0)<n:continue
  c=[sum(1<<v for v in q)for q in c0];cs=set(c);D={v:i for i,v in enumerate(c)};gens=[]
  for a,b in combinations(range(11),2):
   r=[x^(1<<a|1<<b)if (x>>a^x>>b)&1 else x for x in c]
   if set(r)==cs:gens.append([D[x]for x in r])
  # Dihedral cyclic relabelings of projective directions when they preserve the positive circuits.
  for sg in(1,-1):
   for j in range(11):
    r=[sum(1<<((sg*i+j)%11)for i in q)for q in c0]
    if set(r)==cs and r!=c:gens.append([D[x]for x in r])
  W.append((w,c,gens))
 with open(f'/tmp/ico_galegeneral{n}.dat','w')as f:
  print(n,len(F),file=f);print(*(sum(1<<v for v in p)for p in F),file=f);f.write(Path('/tmp/ico_grid'+('polar'if n==32 else'')+'.dat').read_text());print(len(W),file=f)
  for w,c,gs in W:
   print(w,len(c),*c,len(gs),file=f)
   for g in gs:print(*g,file=f)
if __name__=='__main__':gen0(int(sys.argv[1]))
