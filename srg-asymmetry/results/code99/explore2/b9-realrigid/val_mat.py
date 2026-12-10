import sys, json, subprocess, numpy as np
S='/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2'
sys.path.insert(0,S+'/b1-triple'); import triple
def full49(cfg):
    mu,nu,phi,y,rho,cross=cfg
    labels,A,Ql,T=triple.build(cfg)  # A on 34 verts: (x;P)0..11,(x';P)12..23,Y 24..33
    N=49; H=np.zeros((N,N),int)
    def e(a,b): H[a,b]=H[b,a]=1
    for p in range(14): e(0,1+p)
    e(1,2)
    for P in range(0,12,2): e(3+P,4+P)
    # vertex k (0..23)-> 15+k ; Y i -> 39+i
    m=lambda k: 15+k if k<24 else 39+(k-24)
    for k,(a,b) in enumerate(labels):
        for t in (a,b):
            pi=1 if t==-1 else 2 if t==-2 else 3+t
            e(m(k),pi)
    for i in range(34):
        for j in range(i+1,34):
            if A[i,j]: e(m(i),m(j))
    return H
def kmat(H,which):
    J=np.ones((49,49)); I=np.eye(49)
    return 27*I-9*H+J if which==0 else 44*I+11*H-2*J
def npcheck(H):
    out=[]
    for w in (0,1):
        ev=np.linalg.eigvalsh(kmat(H,w)); out.append((ev[0]>-1e-7, int((ev>1e-7).sum()), ev[0]))
    return out
def cpp(Hs):
    inp="\n".join("".join(map(str,r)) for H in Hs for r in H)+"\n"
    o=subprocess.run(['/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/b9-realrigid/engine','mat'],input=inp,capture_output=True,text=True).stdout.split('\n')
    return [l for l in o if l]
if __name__=="__main__":
    Hs=[]
    # b8 jsonl
    for l in open(S+'/b8-interlace/three_star.jsonl'):
        d=json.loads(l); Hs.append(np.array([[int(ch) for ch in r] for r in d['A']]))
    nb8=len(Hs)
    # b1 triples
    for l in list(open(S+'/b1-triple/t200.txt'))[:60]:
        cfg=triple.parse(l.split('#')[0]); Hs.append(full49(cfg))
    res=cpp(Hs); bad=0
    for H,r in zip(Hs,res):
        n=npcheck(H); s="PSD_s=%d rank_s=%d PSD_r=%d rank_r=%d"%(n[0][0],n[0][1] if n[0][0] else -1,n[1][0],n[1][1] if n[1][0] else -1)
        if s!=r: bad+=1; print("MISMATCH",s,"|",r, n[0][2],n[1][2])
    print("total",len(Hs),"mismatch",bad)
    for i in range(nb8): print(i,res[i], npcheck(Hs[i])[0][2])
    print(res[nb8:nb8+10])
