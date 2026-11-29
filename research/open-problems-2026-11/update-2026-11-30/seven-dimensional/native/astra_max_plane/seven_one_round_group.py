from seven_round_search_many import go
import sys
j,k,t=map(int,sys.argv[1:4])
for group in sys.argv[4:]:go(group,j,j,k,t)
