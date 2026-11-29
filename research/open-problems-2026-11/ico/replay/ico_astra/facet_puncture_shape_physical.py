from facet_puncture_n31_face import *
O0=Path('/tmp/ico_punc543');k,step=map(int,sys.argv[1:]);rows=(O0/'reduced_full.dat').read_text().splitlines();lf=D/f'facet10_native_{k}.log';end={int(l.split()[1])for l in lf.read_text().splitlines()if l.startswith('case ')}if lf.exists()else set()
with lf.open('a')as out:
 for i in range(k,len(rows),step):
  if i in end:continue
  C=circuits(list(map(int,rows[i].split())));res=Counter();li=[]
  for j,t in targets():
   st,n=cmp(C,t);res[st]+=1
   if st=='SAT':li.append(j)
  print('case',i,'physical triangular omitted facet all 8 legal cap-side equality masks',dict(res),'SAT',li,flush=True,file=out)
