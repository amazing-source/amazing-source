import sys; sys.path.insert(0,'.')
from triple import *
from collections import Counter
c=Counter()
for line in open('fails.txt'):
    b=legal(parse(line.partition('#')[0]))
    c[b[0][0] if b else 'none']+=1
    c['x_'+str(b[0][:3]) if b and b[0][0]!='L1' else 'L1']+=0
print(c)
for line in list(open('fails.txt'))[:8]:
    print(legal(parse(line.partition('#')[0]))[:4])
