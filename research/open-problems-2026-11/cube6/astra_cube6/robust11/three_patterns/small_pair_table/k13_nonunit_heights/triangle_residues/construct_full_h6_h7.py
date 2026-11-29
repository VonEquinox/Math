from pathlib import Path
import sys,math,json,collections,subprocess
p=Path(__file__).resolve().parent;k=p.parent;J=json.loads((k/'k13m32/all.json').read_text());A=collections.defaultdict(list)
for i,(_,a,b,c,e,P,T,h,G,H,l,s)in enumerate(J):
 if h not in(6,7)or H[0]:continue
 for d in range(33):
  pre=32-a-b-c-d-e;y=91+len(s)-6*a-5*(b+c)-4*(d+e)-2*pre;z=pre-y
  if min(y,z)>=0 and 5*b+8*d+4*e+9*y+10*z==260+h+P and 10*c+4*d+12*e+12*y+20*z==455+T:A[h,a,b,c,d,e,y,z,len(s),P,T].append(i)
Q=[]
for M,ids in A.items():
 h,a,b,c,d,e,y,z,l,P,T=M
 if all(any((x/f'{i}.done').exists()for x in[k/'k13m32',k/'transport9/receipts',k/'boundary_link/receipts'])for i in ids):continue
 est=math.prod(math.comb(v+n-1,n)for v,n in zip((7,42,42,105,105,21,7),(a,b,c,d,e,P,l)))*(21 if h==6 else 1)
 name='Hs'+str(h)+'_'+'_'.join(map(str,[a,b,c,d,e,y,z,l]))
 sc=est*(1+max(0,(T-13)//3)**2)*(2.2 if h==7 else .5)
 Q.append((sc,name,(name,13,h,a,b,c,d,e,y,z),ids,P,T))
Q.sort();save=p/'surplus-h6-h7-ordered.json';js=json.dumps(Q,separators=(',',':')); 
if not save.exists():save.write_text(js)
else:assert save.read_text()==js
print('unrestricted real rare/support orientation searches within all seven shape classes, not all 6 and 7 height shapes; total candidates',len(Q),flush=True)
for seconds in (2,8,35,120,700):
 known=set();f=p/'surplus-construct-full.log'
 if f.exists():known|={l.split()[1]for l in f.read_text().splitlines()if l.startswith('COMPLETE ')}
 rows=[row for _,name,row,_,_,_ in Q if name not in known]
 # Batch serially into 15 true structures to avoid 5040-symmetry setup per structure.
 for j in range(0,len(rows),8):
  st=''.join(' '.join(map(str,q))+'\n'for q in rows[j:j+8])
  try:run=subprocess.run([sys.argv[1],'/dev/stdin'],input=st,capture_output=True,text=True,timeout=seconds)
  except subprocess.TimeoutExpired as e:
   txt=e.stdout.decode()if isinstance(e.stdout,bytes)else(e.stdout or '');txt='\n'.join(txt.splitlines()[:-1])+'\n'if txt and not txt.endswith('\n')else txt
  else:assert run.returncode==0,run.stderr;txt=run.stdout
  if txt:
   with f.open('a')as o:o.write(txt)
  if 'TRUE 'in txt:
   (p/'surplus-new-positive.rows').write_text(txt);print(txt,flush=True);sys.exit(0)
