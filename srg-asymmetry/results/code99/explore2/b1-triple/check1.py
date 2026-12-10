import sys; sys.path.insert(0,'.')
from triple import *
bad=0;n=0
for line in open(sys.argv[1]):
    body,_,tail=line.partition('#'); cfg=parse(body); pr,tr=[int(t) for t in tail.split()[:2]]
    b=legal(cfg); r=corank_stats(cfg)
    n+=1
    if b or r!=(tr,pr): bad+=1; print('MISMATCH',b[:3],r,(tr,pr))
print(n,'checked',bad,'bad')
