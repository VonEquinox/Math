from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import csv,sys
def main(k):
  inp=Path(__file__).with_name('orbits_n6.csv');need=Q(49*k,20);m=ceil(need);seen=set()
  for row in csv.DictReader(inp.open()):
   w=Q(int(row['weight_num']),int(row['weight_den']));r=60*(m-need-1+w)
   if w==1 or r<0 or r>9:continue
   b=int(row['positive_denominator']);a=list(map(int,row['sorted_numerators'].split()))
   seen.add((int(r),b,*sorted(a+[2*b-sum(a)])))
  for rec in sorted(seen):print(*rec)
if __name__=='__main__':main(int(sys.argv[1]))
