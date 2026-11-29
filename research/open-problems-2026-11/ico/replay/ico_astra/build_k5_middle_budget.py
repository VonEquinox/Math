from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'native_graph_k5_two_exclusive_half.py').read_text()
a="""# Both independently width>=10 half-lifts need the single opposite-exclusive label and ALL nine of the rest. The true central ten columns need >=7 labels by archived width-six DRAT, and every width-eleven original factor hits >=2 columns by single-column deletion rank+. All are monotone support constraints and remain necessary under enlargement inside the true zero pattern.
 X=json.load((D/'forced233699955_1.json').open());rt=[{j for j,x in enumerate(r)if any(x)}for r in X['S']];TT=[r for r in rt if len(r)==10];assert len(TT)==2 and not TT[0]&TT[1];mid=set(range(30))-TT[0]-TT[1];assert len(mid)==10
 for k in H:
  for ss in TT:add(*(bt[j][k]for j in sorted(set(range(30))-ss)))
  for j in range(30):add(*(bt[l][k]for l in range(30)if j!=l))
 for s in combinations(H,3):add(*(bt[j][k]for k in s for j in sorted(mid)))
 """
s=s.replace('for k,(i,j)in enumerate(A):add(at[i][k]);add(bt[j][k])',a+'for k,(i,j)in enumerate(A):add(at[i][k]);add(bt[j][k])');s=s.replace("D/'K5twoShoreH.json'","D/'K5twoShoreHM.json'");(p/'native_graph_k5_two_halfmid.py').write_text(s)
