import sys, itertools, time
from ortools.sat.python import cp_model
def solve(n,lam,B,tl=200,normcap=None,deg=14):
    m=cp_model.CpModel()
    e={}
    for i,j in itertools.combinations(range(n),2): e[i,j]=e[j,i]=m.NewBoolVar(f'e{i}_{j}')
    x=[m.NewIntVar(-B,B,f'x{i}') for i in range(n)]
    # sort nonincreasing
    for i in range(n-1): m.Add(x[i]>=x[i+1])
    for i in range(n):
        ys=[]
        for j in range(n):
            if j==i: continue
            y=m.NewIntVar(-B,B,f'y{i}_{j}'); m.AddMultiplicationEquality(y,[e[i,j],x[j]]); ys.append(y)
        m.Add(sum(ys)==lam*x[i])
        m.Add(sum(e[i,j] for j in range(n) if j!=i)<=deg)
    for i,j in itertools.combinations(range(n),2):
        cs=[]
        for k in range(n):
            if k in (i,j): continue
            c=m.NewBoolVar(''); m.AddBoolAnd([e[i,k],e[j,k]]).OnlyEnforceIf(c); m.AddBoolOr([e[i,k].Not(),e[j,k].Not()]).OnlyEnforceIf(c.Not()); cs.append(c)
        m.Add(sum(cs)<=2-e[i,j])
    sq=[]
    for i in range(n):
        s=m.NewIntVar(0,B*B,''); m.AddMultiplicationEquality(s,[x[i],x[i]]); sq.append(s)
    tot=sum(sq); m.Add(tot>=1)
    m.Add(sum(x)==0)
    if normcap: m.Add(tot<=normcap)
    m.Minimize(tot)
    sol=cp_model.CpSolver(); sol.parameters.max_time_in_seconds=tl; sol.parameters.num_workers=1
    st=sol.Solve(m)
    nm=sol.StatusName(st)
    if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        xs=[sol.Value(v) for v in x]
        edges=[(i,j) for i,j in itertools.combinations(range(n),2) if sol.Value(e[i,j])]
        return nm,sol.ObjectiveValue(),xs,edges
    return nm,None,None,None
if __name__=='__main__':
    n,lam,B=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); tl=float(sys.argv[4]) if len(sys.argv)>4 else 200
    t=time.time(); r=solve(n,lam,B,tl); print(n,lam,B,r,'time',round(time.time()-t,1))
