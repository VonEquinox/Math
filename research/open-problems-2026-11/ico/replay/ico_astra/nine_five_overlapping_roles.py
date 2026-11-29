"""Same actually shared A1,A2 and three folded height vectors, but two projected opposite edges now share one ORIGINAL generator. This occurs when a second doubled axis lies in the same positive source plane as a. Reuse only sound five-height conditions; reprice the six native marks for the seven DISTINCT original label roles."""
from ten_seven_role_quota import *
from concurrent.futures import ThreadPoolExecutor
def allmenus(D,P,r):
 T=tuple(sorted([*D,*(i for p in P for i in p)]));V=cat(T);R=cat(D);h1=sum(1<<i for i,j in P);h2=sum(1<<j for i,j in P);mx=h1|h2;dd=sum(1<<i for i in D);ii=[(1<<i)|(1<<j)for i,j in P];z=list(range(3));z.remove(r);u,v=z
 def pick(A,m,drop):return sorted({(p,c&~drop)for p,c in A if c&m==m and c&~drop})
 return [pick(R,h1,h2|dd),pick(R,h2,h1|dd),pick(V,ii[u]|ii[v],ii[r]),pick(V,ii[u],mx^ii[u]),pick(V,ii[v],mx^ii[v]),pick(V,ii[r],mx^ii[r]),pick(V,0,mx)]
def go(ix,step):
 Z=json.loads((h/'ten_seven_box_all.json').read_text());fd=h/'nine_five_overlap_quota';fd.mkdir(exist_ok=True);M=[1,1,1,1,1,2,4];ct=Counter()
 for i,(k,st)in enumerate((x for x in Z.items()if x[1][0]=='open')):
  if i%step!=ix:continue
  a=list(map(int,k.split()));D=tuple(a[:4]);P=tuple(zip(a[4::2],a[5::2]))
  for s in range(3):
   G=allmenus(D,P,s);f=fd/(k.replace(' ','_')+'_'+str(s)+'.json');cp=h/'ten_seven_role_native'/(k.replace(' ','_')+'.json')
   if f.exists():
    L=json.loads(f.read_text());w=[(i,F(q))for i,q in L['w']];status=L['status']
   else:
    w=[];status='none'if not all(G) else'open'
    if cp.exists()and status=='open':
     l=json.loads(cp.read_text());w=[(i,F(q))for i,q in l['w']]
     if w:
      a0,b0,_=audit(G,M,w)
      if a0>b0:status='strict'
    if status=='open':w,status=weight(G,M)
   if status=='strict':
    a0,b0,_=audit(G,M,w);assert a0>b0
   if not f.exists():f.write_text(json.dumps(dict(status=status,w=[(i,str(q))for i,q in w]),separators=(',',':'))+'\n')
   ct[status]+=1
  if i%20==ix:print('overlapping shared original source roles',ix,i+1,ct,flush=True)
 print('PASS nine true shared a/b source slot role quota shard',ix,step,ct,flush=True)
if __name__=='__main__':go(*(map(int,sys.argv[1:3])))
