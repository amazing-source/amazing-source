import sys; sys.path.insert(0,'.')
import numpy as np, flint, itertools, time, pickle
from collections import Counter
A=np.load('bvls_A.npy'); n=243; p=3
I=np.eye(n,dtype=np.int64); J=np.ones((n,n),dtype=np.int64)
S=((J-I-2*A)%p).astype(np.int8)
def nm(M): return flint.nmod_mat(M.shape[0],M.shape[1],[int(x)%p for x in M.flatten()],p)
gen=(S[1:]-S[0:1])%p
Mg=nm(gen); g0=Mg.rank(); print('dim C0 =',g0)
# parity check: nullspace of gen
X,nul=Mg.nullspace()  # columns of X span nullspace (n x n), first nul columns
Hm=np.array([[int(X[i,j]) for i in range(n)] for j in range(nul)],dtype=np.int64)  # nul x n, rows h with gen.h=0
print('dim C0^perp',nul)
print('C0 self-orth:', not ((gen.astype(np.int64)@gen.astype(np.int64).T)%p).any())
print('ones in C0perp:', not ((gen.astype(np.int64)@np.ones(n,dtype=np.int64))%p).any())
print('S rows in C0perp:', not ((gen.astype(np.int64)@S.T.astype(np.int64))%p).any())
# is ones in C0?  is S_u in C0?
def inC0(W): return ~(((W.astype(np.int64)@Hm.T)%p).any(axis=1))
print('ones in C0:', inC0(np.ones((1,n),dtype=np.int8))[0], ' S0 in C0:', inC0(S[0:1])[0])
rng=np.random.default_rng(1); R=rng.integers(1,2**62,size=n,dtype=np.int64)
def hsh(W): return (W.astype(np.int64)*R).sum(axis=1)  # wraparound ok
seen={}
cntA=Counter(); cntF=Counter(); tot=0
t0=time.time()
ones=np.ones(n,dtype=np.int8)
words_seen=set()
def process(W):
    global tot
    W=(W%p).astype(np.int8)
    h=hsh(W); wt=(W!=0).sum(axis=1); mem=inC0(W)
    for hh,w,m in zip(h.tolist(),wt.tolist(),mem.tolist()):
        if w==0 or hh in words_seen: continue
        words_seen.add(hh)
        (cntA if m else cntF)[w]+=1
# singles + t*ones
for a in (1,2):
  for t in (0,1,2):
    process(a*S+t*ones)
# pairs
us,vs=np.triu_indices(n,1)
for a in (1,2):
  for b in (1,2):
    for t in (0,1,2):
      for s in range(0,len(us),4000):
        W=a*S[us[s:s+4000]].astype(np.int64)+b*S[vs[s:s+4000]]+t
        process(W)
print('time',time.time()-t0,'distinct words',len(words_seen))
print('A forced',dict(cntA)); print('F forced',dict(cntF))
pickle.dump(dict(g0=g0,LA=dict(cntA),F=dict(cntF)),open('bv_forced.pkl','wb'))
