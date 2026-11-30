"""Small Todd-Coxeter coset enumeration (HLT with coincidence handling), used by code99_uniform_rules.py.
Letters 0..ngen-1 with inverse letter x ^ 1 (so generator g has letters 2g, 2g+1).
Self-test: python3 todd_coxeter.py"""
import sys
def inv_letter(x): return x ^ 1
class TC:
    def __init__(self, rels, ngen=14, limit=2_000_000):
        self.rels = rels; self.ngen = ngen; self.limit = limit
        self.table = [[-1] * ngen]; self.parent = [0]; self.live = 1
    def find(self, c):
        while self.parent[c] != c:
            self.parent[c] = self.parent[self.parent[c]]; c = self.parent[c]
        return c
    def new(self):
        if len(self.table) >= self.limit: raise MemoryError
        self.table.append([-1] * self.ngen); self.parent.append(len(self.parent)); self.live += 1
        return len(self.table) - 1
    def define(self, c, x):
        d = self.new(); self.table[c][x] = d; self.table[d][inv_letter(x)] = c; return d
    def coincidence(self, a, b):
        q = [(a, b)]
        while q:
            a, b = q.pop(); a, b = self.find(a), self.find(b)
            if a == b: continue
            if a > b: a, b = b, a
            self.parent[b] = a; self.live -= 1
            for x in range(self.ngen):
                d = self.table[b][x]
                if d < 0: continue
                d = self.find(d)
                e = self.table[a][x]
                if e >= 0 and self.find(e) != d: q.append((e, d))
                elif e < 0: self.table[a][x] = d
                if self.table[d][inv_letter(x)] < 0 or self.find(self.table[d][inv_letter(x)]) == b:
                    self.table[d][inv_letter(x)] = a
    def scan_and_fill(self, c, w):
        # HLT: trace w from c, defining new cosets as needed, then close
        f = c; i = 0; b = c; j = len(w) - 1
        while True:
            while i <= j and self.table[self.find(f)][w[i]] >= 0:
                f = self.find(self.table[self.find(f)][w[i]]); i += 1
            if i > j:
                if self.find(f) != self.find(c): self.coincidence(f, c)
                return
            while j >= i and self.table[self.find(b)][inv_letter(w[j])] >= 0:
                b = self.find(self.table[self.find(b)][inv_letter(w[j])]); j -= 1
            if j < i:
                self.coincidence(f, b); return
            elif i == j:
                f, b = self.find(f), self.find(b)
                self.table[f][w[i]] = b; self.table[b][inv_letter(w[i])] = f; return
            else:
                self.define(self.find(f), w[i])
    def run(self, subgens=()):
        for w in subgens: self.scan_and_fill(0, w)
        c = 0
        while c < len(self.table):
            if self.find(c) == c:
                for w in self.rels:
                    if self.find(c) != c: break
                    self.scan_and_fill(c, w)
                if self.find(c) == c:
                    for x in range(self.ngen):
                        if self.table[c][x] < 0: self.define(c, x)
            c += 1
        return self.live
def letters(R):
    return [2 * c + (0 if a == 1 else 1) for c, a in R]


if __name__ == '__main__':
    a, A, b, B = 0, 1, 2, 3
    tests = [('A4 <a,b|a3,b3,(ab)2>', [[a] * 3, [b] * 3, [a, b] * 2], 12),
             ('C3xC3', [[a] * 3, [b] * 3, [a, b, A, B]], 9),
             ('A5 <a,b|a2,b3,(ab)5>', [[a] * 2, [b] * 3, [a, b] * 5], 60),
             ('PSL(2,7) <a,b|a2,b3,(ab)7,[a,b]4>', [[a] * 2, [b] * 3, [a, b] * 7, [a, b, a, B] * 4], 168),
             ('Heisenberg 27 <a,b|a3,b3,(ab)3,(aB)3>', [[a] * 3, [b] * 3, [a, b] * 3, [a, B] * 3], 27),
             ('S4 <a,b|a2,b3,(ab)4>', [[a] * 2, [b] * 3, [a, b] * 4], 24)]
    for name, rels, expect in tests:
        n = TC(rels, ngen=4, limit=100000).run()
        print(name, n, 'OK' if n == expect else f'MISMATCH (expected {expect})')
