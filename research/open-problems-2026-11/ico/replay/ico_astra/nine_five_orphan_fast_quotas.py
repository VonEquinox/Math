from nine_five_true_three_k24 import *
import sys,os
def go(sh=0,mod=1):
 Dct=json.loads((h/'nine_five_orphan_boxes.json').read_text());items=[k for k,v in Dct.items()if v[0]=='open'];fd=h/'nine_five_orphan_quota';ct=Counter();M=[1,1,1,1,1,2,2,2]
 for it in range(len(items)-1-sh,-1,-mod):
  key=items[it];z=list(map(int,key.split()));D=tuple(z[:3]);P=tuple(zip(z[3:9:2],z[4:9:2]));o=z[9];n0,n1=zip(*P);n0=(*n0,o);P=(*P,(o,));ww=[]
  for u,v in combinations(range(4),2):
   f=fd/(key.replace(' ','_')+f'_{u}_{v}.json');G=menus(D,P,n0,n1,(u,v))
   if f.exists():
    rec=json.loads(f.read_text());w=[(i,F(q))for i,q in rec['w']];st=rec['status']
   else:
    st='none'if not all(G)else'open';w=[]
    if st=='open':
     for wi in ww:
      a,b,_=audit(G,M,wi)
      if a>b:st='strict';w=wi;break
    if st=='open':w,st=weight(G,M)
   if st=='strict':
    a,b,_=audit(G,M,w);assert a>b
    if w not in ww:ww.append(w)
   if not f.exists():
    temp=f.with_suffix(f'.{os.getpid()}.tmp');temp.write_text(json.dumps({'status':st,'w':[(i,str(q))for i,q in w]},separators=(',',':'))+'\n');temp.replace(f)
   ct[st]+=1
  if it%20==sh:print('backward exact seven genuine marks',it,ct,flush=True)
 print('PASS reverse role completion',sh,mod,ct,flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
