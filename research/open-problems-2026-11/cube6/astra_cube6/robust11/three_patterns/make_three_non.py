from pathlib import Path
p=Path(__file__).resolve().parent;s=(p.parent/'two_budget.cpp').read_text().replace('"../','"../../');s=s.replace('marks[2]{}','marks[3]{}').replace('marks[0]=x;marks[1]=y;','assert(x==y);marks[0]=x;marks[1]=x;marks[2]=x;').replace('C=3+cost(x)+cost(y)-2*B','C=3+3*cost(x)-2*B').replace('for(int v:{x,y})','for(int v:{x,y,x})');(p/'three_non.cpp').write_text(s)
