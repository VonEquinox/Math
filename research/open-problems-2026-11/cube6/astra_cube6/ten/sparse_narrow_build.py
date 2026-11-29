from pathlib import Path
p=Path(__file__).resolve().parent;s=(p.parent/'small/ten_sparse.cpp').read_text()
s=s.replace('int q){int h=slots-q;', 'int q,int nb){int h=slots-q;')
s=s.replace('if(loss+los[i]>D||bw+60-wt[i]>30)continue;', 'if((wt[i]!=60&&nb>=1) || loss+los[i]>D||bw+60-wt[i]>30)continue;')
s=s.replace('t+typ[i][2],q+1);','t+typ[i][2],q+1,nb+(wt[i]!=60));');s=s.replace('trie(0,0,0,0,0,0,0,0);','trie(0,0,0,0,0,0,0,0,0);');s=s.replace('R.push_back(r);','if(r.w==60||r.w==48||r.w==46||r.w==45)R.push_back(r);')
s=s.replace('(!((flag>>z)&1))','(!((flag>>z)&1))')
# z>0 would itself introduce a weight30 anomaly, already ruled out. Restrict all loops to z=0.
s=s.replace('z<=min(h,(30-bw)/30)','z<=0')
(p/'sparse_narrow.cpp').write_text(s)
