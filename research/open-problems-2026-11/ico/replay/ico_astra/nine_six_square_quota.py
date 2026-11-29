"""Necessary quota for eleven genuine marks in the 4+2+2+2+1 stratum. Two a height vectors are balanced except on E and f; two b except on C,D,f. The heavy singleton c is required for all 4 square vertices and cannot serve the pair vertices. The 6 outside slots cannot cover any of the 4 square vertices. Conservatively leave the physical singleton unallocated."""
from nine_six_triangle_roles import cat,menu,H,h,O,weight,audit,F
import json,sys
def form(s,c,d,e,f):
 allv=tuple(sorted((*s,*c,*d,*e,f)));D1=tuple(sorted((*e,f)));D2=tuple(sorted((*c,*d,f)));D3=tuple(sorted((*c,*d,*e,f)))
 return [menu(cat(D1),0,H(D1)),menu(cat(D2),0,H(D2)),menu(cat(D3),H(s),H((*c,*d,*e))),menu(cat(allv),0,H(s))],[2,2,1,6]
def go(k,step):
 rows=json.loads((O/'square2211_native.json').read_text());fd=O/'square2211_quota';fd.mkdir(exist_ok=True);C={}
 for i,row in enumerate(rows):
  if i%step!=k:continue
  s,c,d,e,f=row;G,M=form(s,c,d,e,f);FP=fd/f'{i}.json'
  if FP.exists():
   dct=json.loads(FP.read_text());assert row==dct['r'];w=[(i,F(t))for i,t in dct['w']];st=dct['st']
  else:w,st=weight(G,M)
  if st=='strict':de,ca,_=audit(G,M,w);assert de>ca
  if st=='none':assert not all(G)
  if not FP.exists():FP.write_text(json.dumps({'r':row,'st':st,'w':[(a,str(t))for a,t in w]},separators=(',',':'))+'\n')
  C[st]=C.get(st,0)+1;print('row',i,'status',st,'largest unrestricted',len(G[-1]),flush=True)
 print('PASS all tested marked square and disjoint pairs native quotas exact',C,flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
