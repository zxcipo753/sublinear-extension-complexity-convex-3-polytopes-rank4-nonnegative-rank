#!/usr/bin/env python3
"""Finite exact checks for the accompanying manuscript (main.tex). Python 3.9+, stdlib."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial
from collections import defaultdict
from random import Random


def check_constants():
    # All exponent comparisons are integer comparisons. M0 is represented by log2 M0.
    t, D = 40000, 256
    H = 2**280
    assert 128*(128*t**4)**4 < H
    assert 20*3*2**200 < 2**206 and 2*206 + 1 < 416
    tau = Q(1, 2**200)
    K = 1+tau
    h = 4  # sum of positive multiples of h^(i-4) decreases after dividing by h^4
    assert 4*(1+4*h+12*h*h+24*h**3+24*h**4)<128*h**4
    assert 9+10+9==28
    assert t - 1 > 25 * 55 * 28
    assert D > (factorial(5)-1) * K**10
    assert factorial(9)*9*tau*(4*D**2)**9 < 1
    assert 256 * 16 <= D**2
    assert 90 * 4 + 45 <= 512 and 2*4*10*512*18 <= 2**20
    assert (2*17*18) == 612
    assert 613 * 14 * 416 * H + 34*612 + 8 < 2**302
    assert 416*H <= 2**302
    # The identity eta0^beta = 1/2 is checked at the level of its exponent.
    beta = Q(1, 2**302)
    assert beta * 2**302 == 1 and beta / 128 == Q(1, 2**309)
    assert 12800*beta/128 < 1 and 624*2 < 2500//2
    assert 2*4*4**3 == 512 and 2*3*4*(14+9) == 552
    assert 128 - 5*24 - 2 == 6 and 6*100 >= 552+3
    for d in range(1, 18):
        r = d*(d+1)
        assert 2**20 + 1 + 2*d <= 2**21
        assert (d+1) * 2**(21*r) <= 2**(28*r)
        assert 2*r*15 < 2**19 <= 2**20-r
    # The shifted minor bound includes all permutations, not just transpositions.
    for p in permutations(range(5)):
        if p != tuple(range(5)):
            assert any(j < i for i, j in enumerate(p))
    for n in (6, 7, 10, 25):
        a = [[0 if i == j else (1+tau*((i*j)%2) if i < j else Q(1,D))
              for j in range(n)] for i in range(n)]
        for mat in (a, transpose(a)):
            ix = [list(range(5)), list(range(1, 6))]
            if mat != a:
                ix.reverse()
            assert det([[mat[i][j] for j in ix[1]] for i in ix[0]]) != 0
    # Symmetrized rank argument. The first nine differences form an
    # upper triangular matrix with the original c_i on the diagonal.
    for pivot in (1,7,13):
        c = [Q(pivot*2**((7*i)%17),D) for i in range(10)]
        assert min(c)>=Q(pivot,D) and max(c)<=2*D*pivot
        expected = Q(1)
        for x in c[:9]:
            expected *= x
        for err in (0,tau):
            u = [[0 if i==j else c[min(i,j)]*(1+(-1)**(i+j)*err)
                  for j in range(10)] for i in range(10)]
            diff = [[u[i+1][j]-u[i][j] for j in range(9)] for i in range(9)]
            assert abs(det(diff)-expected) <= factorial(9)*9*err*(4*D*pivot)**9
            assert det(diff)>0
    print("Constants OK   beta = 2^-302, epsilon = 2^-309, C = 2500")


def transpose(a):
    return list(map(list, zip(*a)))


def rref(rows):
    a = [[Q(x) for x in row] for row in rows]
    pivots = []
    for col in range(len(a[0])):
        h = len(pivots)
        i = next((r for r in range(h, len(a)) if a[r][col]), None)
        if i is None:
            continue
        a[i], a[h] = a[h], a[i]
        v = a[h][col]
        a[h] = [z/v for z in a[h]]
        for r in range(len(a)):
            if r != h and a[r][col]:
                v = a[r][col]
                a[r] = [x-v*y for x, y in zip(a[r], a[h])]
        pivots.append(col)
    return a, pivots


def rank(a):
    return len(rref(a)[1])


def det(rows):
    a = [[Q(x) for x in row] for row in rows]
    out = Q(1)
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return Q(0)
        if j != i:
            a[j], a[i] = a[i], a[j]
            out *= -1
        out *= a[i][i]
        for j in range(i+1, len(a)):
            r = a[j][i]/a[i][i]
            for k in range(i+1, len(a)):
                a[j][k] -= r*a[i][k]
    return out


def five_dependence(vectors):
    assert len(vectors) == 5 and all(len(v) == 4 for v in vectors)
    a, piv = rref(transpose(vectors))
    free = next(i for i in range(5) if i not in piv)
    c = [Q(0)]*5
    c[free] = Q(1)
    for r, j in enumerate(piv):
        c[j] = -a[r][free]
    assert all(sum(c[i]*vectors[i][j] for i in range(5)) == 0 for j in range(4))
    return c


def moment(t):
    return (t, t*t, t**3)


def affine(f, x):
    return f[0]+f[1]*x[0]+f[2]*x[1]+f[3]*x[2]


def plane(p, q, r):
    a, b, c = q[0]-p[0], q[1]-p[1], q[2]-p[2]
    d, e, f = r[0]-p[0], r[1]-p[1], r[2]-p[2]
    x, y, z = b*f-c*e, c*d-a*f, a*e-b*d
    return (-x*p[0]-y*p[1]-z*p[2], x, y, z)


def facets(points):
    ans = []
    for tri in combinations(range(len(points)), 3):
        f = plane(*(points[i] for i in tri))
        vals = [affine(f, p) for p in points]
        assert vals.count(0) == 3
        if min(vals) == 0:
            ans.append((tri, f))
        elif max(vals) == 0:
            ans.append((tri, tuple(-x for x in f)))
    return ans


def around(t, scale=1):
    # The center is a zero of the affine function encoding (s-t)^2(s+t).
    z = tuple(scale*u for u in moment(t))
    f = (scale*t**3, -t*t, -t, 1)
    directions = [(-1,-1,-1),(1,0,0),(0,1,0),(0,0,1)]
    tetra = [tuple(x+y for x,y in zip(z,v)) for v in directions]
    assert affine(f, z) == 0
    assert min(affine(f,x) for x in tetra) < 0 < max(affine(f,x) for x in tetra)
    return z, f, tetra


class Stream:
    """One forest from Section 3. Only items already drawn can enter."""
    def __init__(self, first, data, fine=True):
        self.fine = fine
        self.first, self.data = first, data
        self.active = []
        self.last = {}
        self.children = defaultdict(list)
        self.out = defaultdict(list)
        self.birth = {}
        self.tests = 0

    def push(self, item, time, pool):
        self.birth[item] = time
        self.active.append(item)
        if len(self.active) < 5:
            return pool, None
        a = self.active
        assert len(a) == 5
        vec = [(1,) + self.data[i][0] if self.first else self.data[i][1] for i in a]
        c = five_dependence(vec)
        groups = defaultdict(list)
        for j in pool:
            z, f, _ = self.data[j]
            v = [affine(f, self.data[i][0]) if self.first else
                 affine(self.data[i][1], z) for i in a]
            assert min(v) > 0
            mag = [abs(ci)*vi for ci, vi in zip(c, v)]
            p, q = sorted(range(5), key=lambda i: -mag[i])[:2]
            assert 0 < mag[q] <= mag[p] <= 4*mag[q]
            ratio = mag[p]/mag[q]
            bucket = min(3*2**200-1, int((ratio-1)*2**200)) if self.fine else 0
            groups[p, q, bucket].append(j)
        if not groups:
            return pool, None
        self.tests += 1
        key = max(groups, key=lambda k: len(groups[k]))
        keep = groups[key]
        assert (2**206 if self.fine else 20) * len(keep) >= len(pool)
        u, v = sorted(key[:2])
        parent, child = a[u], a[v]
        del a[v]
        self.children[parent].append(child)
        if self.birth[child] <= self.last.get(parent, -1):
            return keep, None
        self.last[parent] = time
        self.out[parent].append(child)
        return keep, (parent,child)

    def audit(self):
        def visit(i,level):
            assert level<=4
            assert len(self.children[i]) <= (4-level)*len(self.out[i])
            for j in self.children[i]:
                visit(j,level+1)
        for i in self.active:
            visit(i,0)


def check_streams(fine):
    # Deliberately modest streams. They test the online filtering, not the huge
    # extremal guarantee. Keep one unused future test at termination.
    data = {i:around(2**i) for i in range(310)}
    limit = 1+Q(1,2**200) if fine else 4
    counts = [0,0,0,0]
    for mode in range(3):
        first = Stream(True,data,fine)
        seconds = defaultdict(lambda: Stream(False,data,fine))
        pool = list(data)
        if mode == 1:
            pool.reverse()
        if mode == 2:
            Random(144).shuffle(pool)
        now = 0
        while len(pool) > 1:
            now += 1
            item = pool.pop(0)
            pool, out = first.push(item,now,pool)
            if out:
                e, child = out
                pool, _ = seconds[e].push(child,now,pool)
        first.audit()
        counts[0] += first.tests
        for e, second in seconds.items():
            second.audit()
            counts[1] += second.tests
            for d, seq in second.out.items():
                assert len(set([e,d]+seq)) == len(seq)+2
                counts[2] = max(counts[2],len(seq))
                for u,i in enumerate(seq):
                    later = seq[u+1:] + pool
                    if not later:
                        continue
                    x = [Q(affine(data[j][1], data[i][0]),
                           affine(data[j][1], data[e][0])) for j in later]
                    y = [Q(affine(data[i][1], data[j][0]),
                           affine(data[d][1], data[j][0])) for j in later]
                    assert max(x) <= limit*min(x) and max(y) <= limit*min(y)
                    counts[3] += len(later)*(len(later)-1)//2
    if not fine:
        assert all(counts) and counts[2] >= 12
    print("Fine" if fine else "Coarse","streams  first/second comparisons, longest output, ratio pairs:", *counts)


def costs(objects):
    # Object = (four corners, affine function), with arbitrary integer labels.
    c = {}
    for i,(ti,fi) in objects.items():
        for j,(_,fj) in objects.items():
            if i == j:
                c[i,j] = Q(1)
                continue
            assert min(affine(fj,x) for x in ti) > 0
            c[i,j] = min(Q(affine(fj,x),affine(fi,x)) for x in ti if affine(fi,x)>0)
    return c


def prices(objects):
    c = costs(objects)
    w = {i:Q(1) for i in objects}
    for _ in range(len(objects)-1):
        w = {j:min(w[i]*c[i,j] for i in objects) for j in objects}
    if any(w[j] > w[i]*v for (i,j),v in c.items()):
        return None
    for i,(ti,fi) in objects.items():
        for j,(_,fj) in objects.items():
            assert all(w[j]*affine(fi,x) <= w[i]*affine(fj,x) for x in ti)
    return w


def check_ordered_positions():
    D = 256
    e,d,R,W = 2**168,2**156,1,2**72
    left = [[2**(12*i)+j for j in range(2)] for i in range(11,6,-1)]
    right = [[2**(12*i)+j for j in range(2)] for i in range(5,0,-1)]
    seq = [p[0] for p in left]+[W]+[p[0] for p in right]
    all_pos = left+right
    ids = sum(all_pos,[]) + [W]
    scale = 1000*e**6
    assert 72*(e**3+1)**2 < scale
    data = {i:around(i,scale) for i in ids+[e,d,R]}
    z = {i:data[i][0] for i in data}
    tet = {i:data[i][2] for i in data}
    def val(i,x):
        return affine(data[i][1],x)
    for i in data:
        for j in data:
            assert val(j,z[i]) == scale*(i-j)**2*(i+j)
            if i != j:
                assert min(val(j,x) for x in tet[i]) > 0
    def S(x,i):
        return Q(val(i,x),val(d,x)*val(i,z[e]))
    def a(x):
        return S(x,R)
    b = {i:S(z[R],i) for i in ids}
    theta = a(z[W])
    lo = {i:min([b[i]]+[a(x) for x in tet[i]]) for i in ids}
    hi = {i:max([b[i]]+[a(x) for x in tet[i]]) for i in ids}
    for i,j in combinations(seq,2):
        assert lo[i] > D*hi[j]
        for x,y in zip(tet[i],tet[j]):
            assert a(x)/4 <= S(x,j) <= 4*a(x)
            assert b[i]/4 <= S(y,i) <= 4*b[i]
    tests = 0
    for l,r in permutations(range(10),2):
        for i,u in product(all_pos[l],all_pos[r]):
            for x in tet[i]:
                y = S(x,u)
                if l < 5 and r < 5:
                    good = y <= 4*a(x)*b[u]/(D*theta)
                    raw = D*theta*val(u,x)*val(R,z[e])*val(d,z[R]) <= 4*val(R,x)*val(u,z[R])
                elif l >= 5 and r >= 5:
                    good = y <= 4*theta/D
                    raw = D*val(u,x) <= 4*theta*val(d,x)*val(u,z[e])
                elif l < 5:
                    good = y >= a(x)/4
                    raw = 4*val(u,x)*val(R,z[e]) >= val(R,x)*val(u,z[e])
                else:
                    good = y >= b[u]/4
                    raw = 4*val(u,x)*val(d,z[R]) >= val(d,x)*val(u,z[R])
                assert good and raw
                tests += 1
    for A,B in product(left,right):
        for i,u,j,v in product(A,A,B,B):
            for x,y in product(tet[i],tet[j]):
                assert S(x,u) <= 16*a(x)*b[u]/(D*theta)
                assert S(y,v) <= 16*theta/D
                if val(u,x)>0 and val(v,y)>0:
                    assert val(u,x)*val(v,y) <= val(v,x)*val(u,y)
        objs = {i:(tet[i],data[i][1]) for i in A+B}
        assert prices(objs) is not None
    print("Ordering OK    11 separated positions,",tests,"table comparisons, 25 joins")


def local_map(t,p):
    u,v,w = p
    return t+u, t*t+2*t*u+v, t**3+3*t*t*u+3*t*v+w


def bary(k):
    v = [Q(x+1,100) for x in moment(k)]
    return [1-sum(v)]+v


def planar_graph(sample,tetra):
    g = len(tetra)
    assert len(sample) == g
    count = 0
    for a,b,c,d in combinations(range(g),4):
        # Multiaffine interpolation gives the same strict sign throughout.
        for x,y,z in product(tetra[a],tetra[b],tetra[c]):
            f = plane(x,y,z)
            for w in tetra[d]:
                assert affine(f,w)>0
                count += 1
    edges = {p for tri,_ in facets(sample) for p in combinations(tri,2)}
    assert len(edges) == 3*g-6
    for r in range(4,g+1):
        for sub in combinations(range(g),r):
            assert sum(i in sub and j in sub for i,j in edges) <= 3*r-6
    return edges,count


def check_patches():
    g = 11
    starts = [100000*(i+1) for i in range(g)]
    shape = [(-1,-1,-1),(99,-1,-1),(-1,99,-1),(-1,-1,99)]
    tetra = [[local_map(t,p) for p in shape] for t in starts]
    pts = [moment(t+k) for t in starts for k in range(5)]
    for i,t in enumerate(starts):
        for k in range(5):
            b = bary(k)
            assert min(b)>0 and sum(b)==1
            assert tuple(sum(bj*x for bj,x in zip(b,col)) for col in transpose(tetra[i])) == pts[5*i+k]
    edges,checks = planar_graph(pts[::5],tetra)
    faces = facets(pts)
    assert len(faces)==2*len(pts)-4
    funcs = [f for _,f in faces]
    vals = [[affine(f,x) for f in funcs] for x in pts]
    assert rank(vals)==4
    loc = [[] for _ in range(g)]
    hits = set()
    for j,f in enumerate(funcs):
        hit = []
        for i,ti in enumerate(tetra):
            v = [affine(f,x) for x in ti]
            assert max(v)>0
            if min(v)<=0:
                hit.append(i)
                loc[i].append(j)
        assert 1<=len(hit)<=3
        hits.update(combinations(hit,2))
    assert hits and hits<=edges
    keep = [i for i in range(1,g-1,2)]
    assert all(pair not in hits for pair in combinations(keep,2))
    owner = {j:i for i in keep for j in loc[i]}
    assert len(owner)==sum(len(loc[i]) for i in keep)
    assert max(len(loc[i]) for i in keep)<=12*g
    assert any(affine(funcs[j],x)<0 for j,i in owner.items() for x in tetra[i])
    # Split the levels by slot. Scale the functions first, so nonconstant
    # prices are actually necessary even on tightly separated patches.
    scales = [(10**24)**(owner.get(j,0)//2) for j in range(len(funcs))]
    funcs = [tuple(w*c for c in f) for f,w in zip(funcs,scales)]
    ids = [5*i+k for i in keep for k in range(5)]
    target = [[vals[ix][j]*w for j,w in enumerate(scales)] for ix in ids]
    factors = []
    residual = {i:[[Q(affine(f,x)) for f in funcs] for x in tetra[i]] for i in keep}
    negative = unequal = 0
    for h in range(max(len(loc[i]) for i in keep)):
        js = {i:loc[i][h] for i in keep if len(loc[i])>h}
        objects = {i:(tetra[i],funcs[j]) for i,j in js.items()}
        lam = prices(objects)
        assert lam is not None
        unequal += len(set(lam.values()))>1
        row = [Q(affine(funcs[js[ix//5]],pts[ix]),lam[ix//5]) if ix//5 in js
               else Q(0) for ix in ids]
        col = [Q(0)]*len(funcs)
        for i,j in js.items():
            col[j]=lam[i]
        factors.append((row,col))
        for i,j in js.items():
            for a,x in enumerate(tetra[i]):
                v = Q(affine(funcs[j],x),lam[i])
                negative += v < 0
                for u,k in js.items():
                    residual[i][a][k] -= v*lam[u]
    assert negative and unequal
    nr_shared = len(factors)
    for i in keep:
        for a in range(4):
            row = [bary(ix%5)[a] if ix//5==i else Q(0) for ix in ids]
            col = residual[i][a]
            assert min(col)>=0 and all(col[j]==0 for j in loc[i])
            factors.append((row,col))
    assert all(min(r)>=0 and min(c)>=0 for r,c in factors)
    out = [[Q(0)]*len(funcs) for _ in ids]
    for row,col in factors:
        for rr,x in enumerate(row):
            if x:
                for j,y in enumerate(col):
                    if y:
                        out[rr][j] += x*y
    assert out==target
    # Restore additional affine columns by right multiplication, including a zero.
    for r,ix in enumerate(ids):
        for k in range(5):
            weights = [Q(((j+1)*k)%9,scales[j]) for j in range(len(funcs))]
            pred = sum(w*y for w,y in zip(weights,out[r]))
            f = tuple(sum(w*y for w,y in zip(weights,c)) for c in transpose(funcs))
            assert pred == affine(f,pts[ix])
    print("Patches OK    ",checks,"corner determinants,",len(hits),"contact edges,",
          len(ids)*len(funcs),"entries,",nr_shared,"shared and",4*len(keep),"residual factors")


def check_negative_cycle():
    values = [[0,1,36,36],[36,0,1,36],[1,36,0,36],[36,36,36,0]]
    assert rank(values)==4
    corners = []
    for i in range(4):
        corners.append([tuple(Q(9*(i==k)+(j==k),10) for k in range(4)) for j in range(4)])
    for rows in product(*corners):
        assert det(rows)>0
    obj = {}
    for i in range(4):
        f = (values[3][i],)+tuple(values[j][i]-values[3][i] for j in range(3))
        obj[i] = ([x[:3] for x in corners[i]],f)
    c = costs(obj)
    for i,j in combinations(obj,2):
        assert c[i,j]*c[j,i]>=1 and prices({i:obj[i],j:obj[j]}) is not None
    assert c[0,1]==c[1,2]==c[2,0]==Q(1,4)
    assert c[0,1]*c[1,2]*c[2,0]==Q(1,64)
    assert prices(obj) is None
    print("Cycle OK       all six pairs feasible, three-cycle product 1/64")


def F(i,j):
    return (j-i)*(j-i-1)


def fold(n,i,j):
    if n==1:
        return 0
    x,y = 2*i-n,2*j-n-1
    a,b = (n-abs(x))//2,(n+1-abs(y))//2
    assert 0<=a<=n//2 and 1<=b<=n//2
    return fold(n//2,a,b)+max(x,0)*max(-y,0)+max(-x,0)*max(y,0)


def check_folding_and_support():
    for k in range(8):
        n = 2**k
        for i in range(n+1):
            for j in range(1,n+1):
                assert F(i,j)==fold(n,i,j)>=0
    for q in (3,5,8,11):
        for i,j in product(range(1,q+1), repeat=2):
            h = i*i+j*j
            assert (q+1)*(i+j)-2*q >= h
            for a,b in product(range(1,q), repeat=2):
                s = h-(2*a+1)*i-(2*b+1)*j+a*(a+1)+b*(b+1)
                assert s == F(a,i)+F(b,j)>=0
                assert (s==0)==(i in (a,a+1) and j in (b,b+1))
    for n in (4,5,9,15):
        pts = [moment(j) for j in range(1,n+1)]
        faces = facets(pts)
        assert len(faces)==2*n-4
        mat = []
        for tri,f in faces:
            a,b,c = [i+1 for i in tri]
            if a == 1 and b+1==c:
                row = [(j-1)*F(b,j) for j in range(1,n+1)]
            else:
                assert a+1==b and c==n
                row = [(n-j)*F(a,j) for j in range(1,n+1)]
            assert [affine(f,p) for p in pts]==[f[3]*v if f[3]>0 else -f[3]*v for v in row]
            mat.append(row)
        assert rank(mat)==4
        g = [set() for _ in range(n+len(faces))]
        for j,(tri,_) in enumerate(faces):
            for i in tri:
                g[i].add(n+j)
                g[n+j].add(i)
        active = set(range(len(g)))
        out = [set() for _ in g]
        while active:
            u = min(active,key=lambda v:(len(g[v]&active),v))
            active.remove(u)
            out[u]=g[u]&active
            assert len(out[u])<=3
        for i in range(n):
            for j in range(len(faces)):
                ones = {i,j+n}
                zeros = out[i] | out[n+j]
                assert bool(ones&zeros)==(mat[j][i]==0)
                assert len(ones|zeros)<=8
                if mat[j][i]:
                    keep = {u for u in ones if not out[u]&ones}
                    assert keep==ones
        sums = [sum(row) for row in mat]
        cols = [sum(col) for col in transpose(mat)]
        sq = sum(Q(x*x,sums[i]*cols[j]) for i,row in enumerate(mat) for j,x in enumerate(row))
        assert 1<=sq<=4
        # The Hadamard product with the transpose has rank at most 16.
        A = [[r[j] for j in range(n)] for r in mat[:n]]
        assert rank([[A[i][j]*A[j][i] for j in range(n)] for i in range(n)])<=16
    print("Support OK     folding through 128, grid and moment facets, orientations, norm bound")


def check_perturbation():
    # Do not form B. h is used as an integer, not as the size of an array.
    for n in range(4,41):
        s,E = 3*n,n*n+1
        D = (E*s+1)**(s-1)
        h = D**s
        assert (E*s*D+1)**(s-1) <= h < (D+1)**s
        assert 72*(n**3+1)**2 < 1000*n**6
        L = (n**3+1)*factorial(n+1)**n
        for k in range(1,n):
            if (k+4)**2 >= 12*n:
                continue
            for d in range(3,k):
                p = (k-d+3)*(d+1)
                assert 4*p <= (k+4)**2 < 4*s
                assert n*d+1<=E
                assert (d+1+n**3)*factorial(d)**n<=L
    # Small illustrative perturbations with a modest exponent radix, to
    # check preservation of all determinants. These are not the huge P_n.
    for n in (4,7,10):
        b = 1000*n**6+1
        pts = [tuple(v+Q(1,b**(3*i+j+1)) for j,v in enumerate(moment(i+1))) for i in range(n)]
        for ids in combinations(range(n),4):
            assert det([(1,)+pts[i] for i in ids])>0
    # An explicit dependence for increments (a/b, a^2/b^2): X^2-Y.
    for B in (17,53,101):
        x,y = Q(1,B),Q(1,B**3)
        assert x*x!=y and (B**3*(x*x-y))%B==B-1
    for base in range(2,8):
        exps = {sum(a*base**i for i,a in enumerate(alpha)) for alpha in product(range(base),repeat=4)}
        assert len(exps)==base**4
    print("Perturbation OK size inequalities through n=40, small signs and radix checks")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_constants()
    check_streams(True)
    check_streams(False)
    check_ordered_positions()
    check_patches()
    check_negative_cycle()
    check_folding_and_support()
    check_perturbation()
    print("PASS: finite checks only. The universal arguments are in the accompanying manuscript.")


if __name__=="__main__":
    main()
