from verify_eight_midnight import go,h,Counter
def main():
 B=go();N={int(v[0]):int(v[4])for l in(h/'eight_reduced_30.dat').open()if(v:=l.split())};assert 'PASS independent connected physical-set replay'in(h/'eight_dense_motif_independent.log').read_text();p={int(v[0]):int(v[2])for l in(h/'eight_dense_motif_profile.dat').open()if(v:=l.split())};R={int(v[0])for l in(h/'eight_dense_root_flow.dat').open()if(v:=l.split())and int(v[2])>=0 and not p[int(v[2])]};assert len(R)==33763;print('PASS source motif quota-33,763, additional in this dedup union',len(R-B),flush=True);B|=R
 if (h/'eight_source_triple_independent.log').exists()and'PASS independent two-pencil'in(h/'eight_source_triple_independent.log').read_text()and(h/'eight_triple_source_status.dat').exists():
  T={int(v[0])for l in(h/'eight_triple_source_status.dat').open()if(v:=l.split())and int(v[2])};print('PASS exact no-five common source contexts additional exclusions',len(T-B),'total such charts',len(T));B|=T
 if (h/'eight_partial_triple_independent.log').exists()and 'PASS independent exterior-polar matching'in(h/'eight_partial_triple_independent.log').read_text():
  T={int(v[0])for l in(h/'eight_triple_source_status.dat').open()if(v:=l.split())and int(v[1])};assert len(T)==21752;print('PASS independently checked disjoint-pair capacity on 3--4 complete triple contexts, additional exclusions',len(T-B));B|=T
 print('PASS native weighted-source-motif union all distinct excluded',len(B),'remaining',151197-len(B),'unresolved N',sorted(Counter(N[i]for i in N.keys()-B).items()),flush=True)
 return B
if __name__=='__main__':main()
