import sys, itertools
def stab(mu,nu,phi):
    els=[]
    for perm in itertools.permutations(range(6)):
        for fm in range(64):
            pi=[0]*12
            for l in range(6):
                for b in range(2): pi[2*l+b]=2*perm[l]+(b^((fm>>l)&1))
            ok0=all(mu[pi[P]]==pi[mu[P]] and nu[pi[P]]==pi[nu[P]] and phi[pi[P]]==pi[phi[P]] for P in range(12))
            ok1=all(mu[pi[P]]==pi[nu[P]] and nu[pi[P]]==pi[mu[P]] and phi[pi[phi[P]]]==pi[P] for P in range(12))
            if ok0: els.append((pi,0))
            if ok1: els.append((pi,1))
    return els
def reps(els):
    seen=set();R=[]
    for P in range(12):
        if P in seen: continue
        R.append(P)
        for pi,s in els: seen.add(pi[P])
    return R
if __name__=="__main__":
    for line in open(sys.argv[1]):
        t=line.split(); v=list(map(int,t[3:39])); mu,nu,phi=v[:12],v[12:24],v[24:]
        e=stab(mu,nu,phi); print(len(e), reps(e))
