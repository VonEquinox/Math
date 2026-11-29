from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'ten_ten_real_native.py').read_text().replace("/'ten_ten'","/'ten_rich10'").replace("f't0p","f'r0p");a=s.index(' R=[min(');b=s.index('\n perm=',a);s=s[:a]+''' four=[m for m in range(1024)if m.bit_count()==4 and all((m^(1<<j))in Z for j in range(10)if m>>j&1)];assert len(four)==1;L=four[0]
 R=[min(m.bit_count(),2+bool(m not in Z and m&~L))for m in range(1024)];assert R[L]==2 and all(R[m]==2 for m in Z)
'''+s[b:];(p/'rich10_real_native.py').write_text(s)
