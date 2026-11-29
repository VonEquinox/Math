from pathlib import Path
p=Path(__file__).resolve().parent;s=(p.parent/'two_budget.cpp').read_text().replace('"../','"../../')
for a,b in [('marks[2]{}','marks[3]{}'),('General(int x,int y,int bb,','General(int x,int y,int z,int bb,'),('marks[0]=x;marks[1]=y;','marks[0]=x;marks[1]=y;marks[2]=z;'),('C=3+cost(x)+cost(y)-2*B','C=3+cost(x)+cost(y)+cost(z)-2*B'),('for(int v:{x,y})','for(int v:{x,y,z})'),('if((pm[g][x]==x&&pm[g][y]==y)||(pm[g][x]==y&&pm[g][y]==x))GG.push_back(g);','{array<int,3> m{x,y,z},w{pm[g][x],pm[g][y],pm[g][z]};sort(m.begin(),m.end());sort(w.begin(),w.end());if(m==w)GG.push_back(g);}'),('&&k!=marks[1])','&&k!=marks[1]&&k!=marks[2])'),('V[k]==marks[1])','V[k]==marks[1]||V[k]==marks[2])'),('if(ac<5)','if(ac<6)'),('int a=atoi(av[1]),b=atoi(av[2]),B=atoi(av[3]);','int a=atoi(av[1]),b=atoi(av[2]),c=atoi(av[3]),B=atoi(av[4]);'),('string p=av[4]','string p=av[5]'),('General X(a,b,B,','General X(a,b,c,B,')]:
 assert a in s,a;s=s.replace(a,b)
(p/'all_three.cpp').write_text(s)
