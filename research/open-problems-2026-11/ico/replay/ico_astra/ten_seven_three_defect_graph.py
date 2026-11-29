from original_twodef_width20_locus import geom,h,Q,combinations,json
def go():
 for k in ('0_6_9','0_8_17','0_8_20','0_18_21'):
  raw=json.loads((h/f'original_small_{k}_basis.json').read_text());I=[j for j,v in raw];u=[[[tuple(map(Q,t))for t in row]for row in v]for j,v in raw];arr=[]
  for l in(h/f'original_small_{k}.log').read_text().splitlines():
   if not l.startswith('test 20 '):continue
   r=list(map(Q,l.split()[2:10]));b=tuple(zip(r[::2],r[1::2]));e,N=geom(b,I,u);data=[]
   for s in (0,1):
    d={}
    for j,z in enumerate(e):d.setdefault(z[s],{})[z[1-s]]=I[j]
    data.extend((len(a.keys()&bb.keys()),sorted((a[x],bb[x])for x in a.keys()&bb.keys()))for a,bb in combinations(d.values(),2))
   mx=max(n for n,p in data);arr.append((mx,len([1 for n,p in data if n>=3])));print('D',k,'min20 extremum',l.split()[2:10],'max K23 common native neighbors',mx,'#anchors >=3',arr[-1][1],flush=True)
  print('summary',k,arr,flush=True)
if __name__=='__main__':go()
