import random, numpy as np, sys
sys.path.insert(0,'.')
from triple import rank7
random.seed(3)
def Eblock(mu,nu,phi):
    M=np.zeros((26,24),dtype=np.int64); phinv=[0]*12
    for i in range(12): phinv[phi[i]]=i
    for P in range(12):
        M[2*P,mu[P]]+=1; M[2*P,P^1]+=1; M[2*P,12+phi[P]]+=1; M[2*P,12+P]+=3; M[2*P,12+(P^1)]+=1
        M[2*P+1,12+nu[P]]+=1; M[2*P+1,12+(P^1)]+=1; M[2*P+1,phinv[P]]+=1; M[2*P+1,P]+=3; M[2*P+1,P^1]+=1
    M[24,:12]=1; M[25,12:]=1
    return M
def prank(mu,nu,phi): return rank7(Eblock(mu,nu,phi))-0
def sign_ok(mu,nu,phi):
    pi=[0]*12
    for i in range(12): pi[phi[i]]=i
    for y in range(12):
        for S in range(12):
            if S==y: a=b=1-(phi[S]==S)
            else: a=2-(S==(y^1))-(mu[S]==y)-(phi[S]==y); b=2-(S==(y^1))-(nu[S]==y)-(pi[S]==y)
            if a<0 or b<0: return False
    for S in range(12):
        for T in range(12):
            k=(1-(S==T)) if phi[S]==T else 2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T])
            if k<0: return False
    return True
def rmatch():
    idx=list(range(12)); random.shuffle(idx); m=[0]*12
    for e in range(6): m[idx[2*e]]=idx[2*e+1]; m[idx[2*e+1]]=idx[2*e]
    return m
# hill climb on rank (rank of E block incl star-sum rows => rank = 24 - ... ; pair rank G = 24 - dimker; we use 'rank7(M)' where rows stack gives rank of E plus sums)
def cost(c): return prank(*c)
out=[]
for trial in range(60):
    c=[rmatch(),rmatch(),random.sample(range(12),12)]
    while not sign_ok(*c): c=[rmatch(),rmatch(),random.sample(range(12),12)]
    r=cost(c)
    for it in range(1500):
        d=[list(c[0]),list(c[1]),list(c[2])]
        t=random.randrange(3)
        if t==2:
            i,j=random.sample(range(12),2); d[2][i],d[2][j]=d[2][j],d[2][i]
        else:
            m=d[t]; i,j=random.sample(range(12),2)
            if m[i]==j or i==j: continue
            a,b=m[i],m[j]; m[i]=j;m[j]=i;m[a]=b;m[b]=a
        if not sign_ok(*d): continue
        r2=cost(d)
        if r2<=r: c,r=d,r2
    out.append((r,c))
out.sort(key=lambda t:t[0])
print([o[0] for o in out])
with open('lowpairs.txt','w') as f:
    for r,c in out:
        f.write(' '.join(map(str,c[0]+c[1]+c[2]))+'\n')
open('lowpairs_ranks.txt','w').write(' '.join(str(o[0]) for o in out))
