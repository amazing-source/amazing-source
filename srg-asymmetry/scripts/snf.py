"""Invariant factors (Smith normal form) of an integer matrix, exact, pure Python."""
def smith(M):
    A = [list(map(int, r)) for r in M]; m, n = len(A), len(A[0]); diag = []; t = 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])): piv = (i, j)
        if piv is None: break
        i, j = piv; A[t], A[i] = A[i], A[t]
        for r in A: r[t], r[j] = r[j], r[t]
        while True:
            done = True
            for i in range(t + 1, m):
                q = A[i][t] // A[t][t]
                if q:
                    A[i] = [a - q * b for a, b in zip(A[i], A[t])]
                if A[i][t]:
                    done = False
                    if abs(A[i][t]) < abs(A[t][t]): A[t], A[i] = A[i], A[t]
            for j in range(t + 1, n):
                q = A[t][j] // A[t][t]
                if q:
                    for r in A: r[j] -= q * r[t]
                if A[t][j]:
                    done = False
                    if abs(A[t][j]) < abs(A[t][t]):
                        for r in A: r[t], r[j] = r[j], r[t]
            if done:
                bad = next(((i, j) for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % A[t][t]), None)
                if bad is None: break
                A[t] = [a + b for a, b in zip(A[t], A[bad[0]])]
        diag.append(abs(A[t][t])); t += 1
    return diag
