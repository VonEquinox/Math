from verify_eight_motif_union import main as prior,h,Counter
def run():
 B=prior();N={int(v[0]):int(v[4])for l in(h/'eight_reduced_30.dat').open()if(v:=l.split())};R={int(w[0])for l in(h/'eight_triple_tangent_status.dat').open()if(w:=l.split())and w[1]=='1'};assert len(R)==27478 and 'PASS independent exterior-polar matching'in(h/'eight_triple_tangent_independent.log').read_text();print('PASS tangent+rank10 three-source exterior corpus',len(R),'new',len(R-B));B|=R
 assert 'PASS independent true exterior pair'in(h/'eight_external_pair_independent.log').read_text()
 P={int(w[0])for l in(h/'eight_external_pair_status.dat').open()if(w:=l.split())and w[1]=='0'};R={int(w[0])for l in(h/'eight_external_source_profile_map.dat').open()if(w:=l.split())and any(int(j)in P for j in w[2:])};assert len(R)==20116;print('PASS two common exterior pencils corpus',len(R),'new',len(R-B));B|=R
 f=h/'eight_three_pole_independent.log'
 if f.exists()and'PASS complete independent three-pole frame'in f.read_text():
  P={int(w[0])for l in(h/'eight_three_pole_status.dat').open()if(w:=l.split())and w[1]=='1'};R={int(w[0])for l in(h/'eight_three_pencil_source_map.dat').open()if(w:=l.split())and int(w[1])in P};print('PASS three-common-frame exterior pencil corpus',len(R),'new',len(R-B));B|=R
 print('PASS actual exterior-polar union',len(B),'excluded;',len(N)-len(B),'remaining. Unresolved by N',sorted(Counter(N[i]for i in N.keys()-B).items()),flush=True);return B
if __name__=='__main__':run()
