# SPDX-License-Identifier: Apache-2.0
# Further changes for rickev-code: blocked sector sums and contiguous gathers.
"""Direct compensation in a periodic transfer. Reoptimized tables and weights.
Based on the covering-tree code of green87945, modified by Darby Bailey
and Codex, then by treybeathard-jpg with Codex. See README for attribution.
Two exact dyadic tables, binary64 and binary32, with rational error bounds.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import json
import itertools as it
from itertools import combinations, product
from collections import Counter, defaultdict
from fractions import Fraction
from math import prod
import numpy as np


def role(v):
    return (v[0], *sorted(v[1:]))


def inside(sites):
    return tuple(sorted(role(z) for z in sites))


def zig(k, n):
    return ("z", min(k, 2 * n - 3 - k))


def face(u, k, n):
    return ("up" if u else "down", min(k, n - (2 if u else 3) - k))


def make(kind, n):
    """List scan operations, neighbours, retained positions and local factors."""
    m = n if kind == "U" else n - 1
    c = n + 1 if kind == "U" else n
    names = [(s, i) for s in "LR" for i in range(c)]
    grid = [(kind, i, h - i, m - 1 - h) for h in range(m) for i in range(h + 1)]
    bonds = {}
    tris = {}

    def edge(a, b, name):
        bonds[frozenset((a, b))] = name

    def tri(a, b, d, name):
        tris[frozenset((a, b, d))] = name

    for x, y in it.combinations(grid, 2):
        if sum(abs(u - v) for u, v in zip(x[1:], y[1:])) == 2:
            edge(x, y, inside([x, y]))
    for i,x in enumerate(grid):
        near = [y for y in grid[i+1:] if frozenset((x,y)) in bonds]
        for y,z in it.combinations(near,2):
            if frozenset((y,z)) in bonds:
                tri(x,y,z,inside((x,y,z)))
    for s in "LR":
        net = [v for v in grid if v[1 if s == "L" else 2] == 0]
        fixed = [(s, j) for j in range(c)]
        up, down = (net, fixed[1:-1]) if kind == "U" else (fixed, net)
        for j in range(n - 1):
            edge(down[j], up[j], zig(2 * j, n))
            edge(down[j], up[j + 1], zig(2 * j + 1, n))
            tri(down[j], up[j], up[j + 1], face(True, j, n))
            if j > 0:
                tri(down[j - 1], down[j], up[j], face(False, j - 1, n))
        if kind == "U":
            for h, b in [(0, 0), (-1, -1)]:
                edge(up[h], fixed[b], ("q",))
                tri(up[h], fixed[b], down[h], ("c",))
    out = [v for v in grid if v[3] == 0]
    if kind == "D":
        edge(("L", 0), ("R", 0), ("q",))
        tri(("L", 0), ("R", 0), grid[0], ("c",))
        out = [("L", n - 1)] + out + [("R", n - 1)]
    ops = []
    ports = names.copy()
    for idx, x in enumerate(grid):
        near = [p for p in ports if frozenset((p, x)) in bonds]
        if idx == 0 and kind == "D":
            assert set(near) == {("L", 0), ("R", 0), ("L", 1), ("R", 1)}
        later = set(grid[idx + 1 :])
        keep = [
            j
            for j, p in enumerate(ports + [x])
            if p in out or any(frozenset([p, y]) in bonds for y in later)
        ]
        bonus = []
        for u in range(2):
            for mask in range(1 << len(near)):
                w = []
                if idx == 0 and kind == "D" and all(mask >> near.index((s, 0)) & 1 for s in "LR"):
                    w.append(("q",))
                if u:
                    w.append(inside((x,)))
                    occ = [p for j, p in enumerate(near) if mask >> j & 1]
                    w.extend(bonds[frozenset((p, x))] for p in occ)
                    for p, q in it.combinations(occ, 2):
                        t = frozenset((p, q, x))
                        if t in tris:
                            w.append(tris[t])
                bonus.append(w)
        ops.append(
            (len(ports), [ports.index(y) for y in near], keep, bonus, idx == 0 and kind == "D")
        )
        ports = [(ports + [x])[j] for j in keep]
    return ops, [ports.index(v) for v in out]


def inventory(n):
    """All sites occupied. Each step charges only its newly completed roles."""
    counts = [Counter() for _ in range(3)]
    for t in "UD":
        ops, _ = make(t, n)
        for _, _, _, costs, _ in ops:
            for key in costs[-1]:
                if isinstance(key[0], tuple):
                    counts[len(key) - 1][key] += 1
                elif key[0] == "z":
                    counts[1][key] += Fraction(3, 4)
                elif key[0] == "q":
                    counts[1][key] += Fraction(3, 5)
                elif key[0] == "c":
                    counts[2][key] += Fraction(3, 5)
                else:
                    counts[2][key] += Fraction(3, 4)
    assert [sum(c.values()) for c in counts] == [n * n, 3 * n * n, 2 * n * n - 1]
    return counts


def census(n, tile_period=3):
    assert n >= 3 and tile_period >= 3
    p = tile_period
    size = n * p
    t = list(product(range(size), repeat=2))

    def plus(x, s):
        return ((x[0] + s[0]) % size, (x[1] + s[1]) % size)

    def local(x):
        a, i = divmod(x[0], n)
        b, j = divmod(x[1], n)
        if i + j < n:
            return ("U", a, b), (i, j, n - 1 - i - j)
        return ("D", a, b), (n - 1 - i, n - 1 - j, i + j - n)

    def role(x):
        tile, coords = local(x)
        return (tile[0], tuple(sorted(coords)))

    def dist(x):
        a, b, _ = role(x)[1]
        assert a == 0
        return b

    def anchor_key(sites):
        return tuple(sorted(role(v) for v in sites))

    def kind(x):
        return local(x)[0][0]

    def tile(x):
        return local(x)[0]

    xs = Counter(map(role, t))
    es, fs = Counter(), Counter()
    edges = set()
    fronts = defaultdict(list)
    hubs = {}
    count = Counter()
    tip_triangle = Counter()
    side_ranks = defaultdict(list)
    for x in t:
        for s in [(1, 0), (0, 1), (1, -1)]:
            y = plus(x, s)
            e = frozenset((x, y))
            assert e not in edges
            edges.add(e)
            if tile(x) == tile(y):
                es["inner", anchor_key(e)] += 1
            elif kind(x) == kind(y):
                assert kind(x) == "U" and dist(x) == dist(y) == 0
                es["q",] += 1
                count[e] = 0
            else:
                u, d = (x, y) if kind(x) == "U" else (y, x)
                z = dist(u) + dist(d)
                es["zig", z] += 1
                fronts[tile(u), tile(d)].append((u, d))
                side_ranks[tile(u), tile(d)].append(z)
    assert len(edges) == 3 * size * size
    assert len(fronts) == 3 * p * p
    for (ut, dt), pairs in fronts.items():
        assert len(pairs) == 2 * (n - 1)
        assert sorted(side_ranks[ut, dt]) == sorted([*range(n - 1)] * 2)
        u_degree = Counter(x for x, y in pairs)
        d_degree = Counter(y for x, y in pairs)
        assert len(u_degree) == n and len(d_degree) == n - 1
        assert sorted(u_degree.values()) == [1, 1] + [2] * (n - 2)
        assert all(z == 2 for z in d_degree.values())
        # Walk the actual interface, confirming the zigzag role and ordering.
        nbr = defaultdict(set)
        for a, b in pairs:
            nbr[a].add(b)
            nbr[b].add(a)
        walk = [next(x for x, k in u_degree.items() if k == 1)]
        seen = set(walk)
        while nbr[walk[-1]] - seen:
            (nxt,) = nbr[walk[-1]] - seen
            i = len(walk) - 1
            assert min(i, 2 * n - 3 - i) == dist(walk[-1]) + dist(nxt)
            if i > 0:
                assert frozenset((walk[-2], nxt)) in edges
            seen.add(nxt)
            walk.append(nxt)
        assert len(walk) == 2 * n - 1
    for e in count:
        x, y = e
        (middle,) = {d for u, d in fronts if u == tile(x)} & {d for u, d in fronts if u == tile(y)}
        hubs[e] = middle
    # Every elementary face in the torus, counting both orientations.
    faces = set()
    for x in t:
        a, b, c = [plus(x, d) for d in [(1, 0), (0, 1), (1, 1)]]
        for vertices in [(x, a, b), (a, b, c)]:
            f = frozenset(vertices)
            assert f not in faces
            faces.add(f)
            fe = [frozenset(z) for z in combinations(f, 2)]
            assert all(e in edges for e in fe)
            us = [v for v in f if kind(v) == "U"]
            ds = [v for v in f if kind(v) == "D"]
            ntiles = len(set(map(tile, f)))
            if ntiles == 1:
                fs["inner", anchor_key(f)] += 1
            elif ntiles == 2:
                if len(us) == 2 and len(ds) == 1:
                    assert tile(us[0]) == tile(us[1])
                    fs["UUD", dist(ds[0])] += 1
                elif len(us) == 1 and len(ds) == 2:
                    assert tile(ds[0]) == tile(ds[1]) and dist(us[0]) > 0
                    fs["DDU", dist(us[0]) - 1] += 1
                else:
                    raise AssertionError(f)
            elif len(ds) == 1 and len(us) == 2:
                e = frozenset(us)
                assert e in count and hubs[e] == tile(ds[0]) and dist(ds[0]) == 0
                tip_triangle[e] += 1
                fs["c",] += 1
            else:
                assert len(us) == 3 and ntiles == 3
                assert len(set(hubs[e] for e in fe)) == 3
                (o,) = [v for v in f if (v[0] % n, v[1] % n) == (0, 0)]
                assert f == {o, plus(o, (-1, 0)), plus(o, (0, -1))}
                for e in fe:
                    count[e] += 1
                fs["H",] += 1
    assert len(faces) == 2 * size * size
    assert len(count) == 3 * p * p and all(x == 1 for x in count.values())
    assert count == tip_triangle
    for counter in [xs, es, fs]:
        for k in counter:
            assert counter[k] % (p * p) == 0
            counter[k] //= p * p
    return xs, es, fs


def physical_counts(n):
    S, E, T = census(n)
    s = Counter()
    e = Counter()
    t = Counter()

    def site(a):
        return (a[0], *a[1])

    for k, v in S.items():
        s[site(k),] = v
    for c, d in ((E, e), (T, t)):
        for k, v in c.items():
            if k[0] == "H":
                continue
            if k[0] == "inner":
                key = tuple(site(i) for i in k[1])
            else:
                key = ({"zig": "z", "UUD": "up", "DDU": "down"}.get(k[0], k[0]), *k[1:])
            d[key] = v
    return s, e, t


S = 10000000000000000000000000000000000
D = 100000000000000
DEAD = np.uint64(2**64 - 1)
CHUNK = 32768


def require(condition, message):
    if not condition:
        raise ValueError(message)


def spatial(ops,order):
    n = ops[0][0]//2
    pts = [(-1,j) for j in range(n)]+[(j,-1) for j in range(n)]
    scan = [(i,h-i) for h in range(n-1) for i in range(h+1)]
    perm = list(range(2*n))
    plan = []
    for op,x in zip(ops,scan,strict=True):
        length,near,keep,costs,junction = op
        ids = perm+[length]
        pts = [(pts+[x])[j] for j in keep]
        near = [perm.index(i) for i in near]
        perm = sorted(range(len(keep)),key=lambda i:pts[i][0]-pts[i][1])
        for a,b in zip(perm,perm[1:]):
            i,j = pts[a][0]-pts[b][0],pts[a][1]-pts[b][1]
            require(i*i+j*j+i*j==1,"boundary path")
        plan.append((length,near,[ids.index(keep[j]) for j in perm],costs,junction))
    return plan,[perm.index(i) for i in order]


def border(n):
    # Input p0,...,pn with the two exterior tips. Output u0,...,u(n-1).
    ops = []
    for j in range(n):
        length = n+1
        # The live sequence is p_j,...,p_n,u_0,...,u_(j-1).
        near = [0,1] + ([n] if j else [])
        keep = list(range(1 if j<n-1 else 2,n+2))
        costs = []
        for mask in range(2<<len(near)):
            w = []
            if mask>>len(near):
                if mask&1:
                    w.append(zig(2*j-1,n) if j else ("q",))
                if mask&2:
                    w.append(zig(2*j,n) if j<n-1 else ("q",))
                if mask&3==3:
                    w.append(face(False,j-1,n) if 0<j<n-1 else ("c",))
                if j and mask&5==5:
                    w.append(face(True,j-1,n))
            costs.append(w)
        ops.append((length,near,keep,costs,False))
    return ops


def point(n,i,j):
    return ("U",i,j,n-1-i-j)


def row_cost(w,n):
    # A U side, excluding its apex site, but including the first edge.
    p = [point(n,0,j) for j in range(n)]
    ans = []
    for j in range(1,n):
        if w[j]:
            ans.append(inside([p[j]]))
            if w[j-1]:
                ans.append(inside([p[j-1],p[j]]))
    return ans


def interior(n,apex):
    # Both U sides are already known. The remaining triangle starts at (1,1).
    p = lambda i,j: point(n,i,j)
    l = [p(0,j) for j in range(1,n)]
    r = [p(i,0) for i in range(1,n)]
    scan = [p(i,h-i) for h in range(2,n) for i in range(1,h)]
    out = [p(i,n-1-i) for i in range(n)]
    ports = l+r
    ops = []
    def adj(a,b):
        return sum(abs(x-y) for x,y in zip(a[1:],b[1:]))==2
    for step,v in enumerate(scan):
        near = [i for i,x in enumerate(ports) if adj(x,v)]
        keep = [i for i,x in enumerate(ports+[v])
                if x in out or any(adj(x,z) for z in scan[step+1:])]
        costs = []
        for mask in range(2<<len(near)):
            occ = [ports[i] for j,i in enumerate(near) if mask>>j&1]
            w = []
            if step==0:
                if apex:
                    w.append(inside([p(0,0)]))
                if l[0] in occ and r[0] in occ:
                    w.append(inside([l[0],r[0]]))
                    if apex:
                        w.append(inside([p(0,0),l[0],r[0]]))
            if mask>>len(near):
                w.append(inside([v]))
                w.extend(inside([x,v]) for x in occ)
                w.extend(inside([x,y,v]) for x,y in it.combinations(occ,2) if adj(x,y))
            costs.append(w)
        ops.append((len(ports),near,keep,costs,step==0))
        ports = [(ports+[v])[i] for i in keep]
    return ops,[ports.index(x) for x in out]


def crosscheck(n):
    # In a fully occupied period the two scans plus both rows count exactly
    # one physical period. No fractional correction factors are needed here.
    tally = Counter()
    for ops in (make("D",n)[0],border(n),interior(n,True)[0]):
        for op in ops:
            tally.update(op[3][-1])
    tally.update(row_cost((1,)*n,n)*2)
    require(tally==sum(physical_counts(n),Counter()),"whole period, new scans")


def rename_seq(w):
    names={0:0}
    return tuple(names.setdefault(x,len(names)) for x in w)


def top_plan(ops,m,r,s):
    # Replace each tail except its first point by passive representatives
    # of the other blocks shared across that cut.
    width = ops[0][0]//2
    old = list(range(m+1))+[None]*r+list(range(width,width+m+1))+[None]*s
    ans = []
    for length,near,keep,costs,corner in ops[:m*(m+1)//2]:
        seen = [old.index(t) for t in near]
        old.append(length)
        kept = [i for i,t in enumerate(old) if t is None or t in keep]
        old = [None if old[i] is None else keep.index(old[i]) for i in kept]
        ans.append((seen,kept,costs,corner))
    return ans


def local_keys(arrays,keep):
    # Small interfaces including abstract ports. Separate radix check.
    if len(arrays[0])>16384:
        cols = np.empty(len(arrays[0]),np.uint64)
        for i in range(0,len(cols),16384):
            z = slice(i,i+16384)
            cols[z] = local_keys([v[z] for v in arrays],keep)
        return cols
    bits = np.zeros(len(arrays[0]),np.uint64)
    key = np.zeros_like(bits)
    count = np.zeros_like(bits)
    bases = [min(i+2,15) if len(keep)>18 else 1<<min(i+1,14).bit_length() for i in range(len(keep))]
    require(prod(bases)<2**64,"top key")
    for j,k in enumerate(keep):
        x = arrays[k]
        off = x<<2
        before = (bits>>off)&15
        new = (x!=0)&(before==0)
        count += new
        tag = count*new
        bits |= tag<<off
        key *= np.uint64(bases[j])
        key += before+tag
    require(count.max(initial=0)<15,"top labels")
    for i,x in enumerate(arrays):
        if i not in keep:
            key[(x!=0)&(((bits>>(x.astype(np.uint64)<<2))&15)==0)] = DEAD
    return key


def local_unpack(keys,n):
    cols = [None]*n
    for i in reversed(range(n)):
        if n>18:
            keys,r = np.divmod(keys,np.uint64(min(i+2,15)))
        else:
            width = min(i+1,14).bit_length()
            r = keys&((1<<width)-1)
            keys = keys>>width
        cols[i]=r.astype(np.uint8)
    require(not keys.any(),"top decode")
    return cols


def reversed_top(alpha,s,t,m):
    # Exchange left/right and reverse the last diagonal. Marker group
    # order within each side does not change.
    return np.column_stack((alpha[:,s[0]+1:-m],alpha[:,:s[0]+1],alpha[:,-m:][:,::-1]))


from functools import lru_cache


def walk(row):
    seen = set()
    a = 0
    ans = []
    for i,b in enumerate(tuple(row)+(0,)):
        if a==b:
            ans.append(0)
        elif a:
            require(not b,"neighbour agreement")
            ans.append(1 if a in row[i+1:] else -1)
        else:
            ans.append(-1 if b in seen else 1)
            seen.add(b)
        a = b
    return tuple(ans)


def read_walk(steps):
    stack = []
    v = count = 0
    ans = []
    for d in steps:
        if d==1:
            stack.append(v)
            if v:
                v = 0
            else:
                count += 1
                v = count
        elif d==-1:
            v = stack.pop()
        else:
            require(d==0,"walk step")
        ans.append(v)
    require(not stack and ans[-1]==0,"endpoints")
    return tuple(ans[:-1])


def turn(steps):
    return tuple(-s for s in reversed(steps))


def moves_at(length,fix):
    if length<=len(fix):
        return (-1,1) if fix[length-1]&1 else (0,)
    return (-1,0,1)


@lru_cache(None)
def ways(length,h,fix):
    if fix and fix[0]>=2:
        if length==5 and h>4:
            return 0
        if length==6 and h>3+int(fix[0]>=4):
            return 0
    if not 0<=h<=length:
        return 0
    if length==0:
        return 1
    return sum(ways(length-1,h-d,fix) for d in moves_at(length,fix))


@lru_cache(None)
def extent(l,h,tail,fix):
    # All half walks of length l and height h followed by tail.
    pos = 0
    size = ways(l,h,fix)
    for s in tail:
        l += 1
        h += s
        allowed = moves_at(l,fix)
        require(s in allowed and h>=0,"appended half walk")
        pos += sum(ways(l-1,h-d,fix) for d in allowed if d<s)
    require(pos+size<=ways(l,h,fix),"walk range")
    return slice(pos,pos+size)


@lru_cache(None)
def fold(l,signs,fix):
    # Change the directions of the unmatched steps, preserving the
    # matched subwalks. Return a vector of ranks in the new half.
    h = len(signs)
    if h==sum(signs):
        return None
    require(ways(l,h,fix)>0,"fold input")
    out = np.empty(ways(l,h,fix),np.int32)
    pos = 0
    for s in moves_at(l,fix):
        k = ways(l-1,h-s,fix)
        if not k:
            continue
        if s==1:
            new,step = signs[:-1],signs[-1]
        elif s==-1:
            new,step = signs+(1,),-1
        else:
            new,step = signs,0
        ix = fold(l-1,new,fix)
        block = extent(l-1,sum(new),(step,),fix)
        if ix is None:
            out[pos:pos+k] = np.arange(block.start,block.start+k,dtype=np.int32)
        else:
            require(len(ix)==k,"fold size")
            np.add(ix,block.start,out=out[pos:pos+k])
        pos += k
    require(ways(l,sum(signs),fix)<2**30,"half rank")
    require(pos==len(out),"fold complete")
    return out


@lru_cache(None)
def alter(a,middle,b,occupied):
    # Minimal exterior: a open steps at the left, b closing at the right.
    inp = (1,)*a+middle+(-1,)*b
    u = read_walk(inp)
    j = a+len(middle)-1
    near = u[max(0,a-1):j+1]
    if occupied:
        labels = set(near)-{0}
        v = tuple(99 if x in labels else x for x in u)
        out = v[:a]+(99,)+v[j:]
    else:
        out = u[:a]+(0,)+u[j:]
        if not set(u).issubset(set(out)|{0}):
            return None
    r = walk(out)
    require(len(r)==a+b+2 and read_walk(r)==rename_seq(out),"exterior planarity")
    return r[:a],r[a:a+2],turn(r[a+2:])


def kernel(op,L,R,initial=None):
    length,near,keep,costs,corner = op
    i = keep.index(length)
    z = length+2-len(keep)
    j = i+z-1
    r = length+1-i-z
    require(z in (2,3) and i>=0 and r>=0 and not corner,"sweep")
    require(keep==list(range(i))+[length]+list(range(j,length)),"replace consecutive")
    require(sorted(near)==list(range(max(0,i-1),min(length,j+1))),"touch local")
    P,S = initial if initial is not None else (L,R)
    require(L==P[:i] and R==S[:r] and len(P)<=i+1 and len(S)<=r+z-1,"input sector")
    for a in range(i+1):
        if not ways(i,a,L):
            continue
        for middle in it.product((-1,0,1),repeat=z):
            levels = [a]
            for d in middle:
                levels.append(levels[-1]+d)
            b = levels[-1]
            if min(levels)<0 or not ways(r,b,R):
                continue
            mask = sum((levels[p-i+1]&1)<<j for j,p in enumerate(near))
            tail = turn(middle[1:])
            if S and S[0]>=2:
                if S[0]<4:
                    require(r>=5 and i>=5,"first diagonal lengths")
                    if i==5 and levels[1]>3:
                        continue
                    if r==5:
                        require(z==3,"last tail")
                        if b+tail[0]>3:
                            continue
                else:
                    require(r>=4 and i>=4,"second diagonal lengths")
                    if i==4 and levels[1]>4:
                        continue
                    if r==4:
                        require(z==3,"last two steps")
                        if b+tail[0]>4 or b+sum(tail)>4:
                            continue
            if len(P)>i and abs(middle[0])!=P[i]:
                continue
            if len(S)>r and tuple(map(abs,tail[:len(S)-r]))!=S[r:]:
                continue
            left = extent(i,a,middle[:1],P)
            right = extent(r,b,tail,S)
            for k in range(2):
                new = alter(a,middle,b,k)
                if new is None:
                    continue
                u,center,v = new
                if L and L[0]>=4 and i==5:
                    require(sum(u)+center[0]<=4,"new sixth height")
                w = extent(i,sum(u),center,L)
                require(sum(u)+sum(center)==sum(v),"outgoing height")
                yield levels[1],left,right,sum(v),w,fold(i,u,L),fold(r,v,R),mask+k*(len(costs)//2)


def links_from(n,h,fix):
    if not n:
        if h==0:
            yield ()
        return
    for d in moves_at(n,fix):
        if ways(n-1,h-d,fix):
            for t in links_from(n-1,h-d,fix):
                yield t+(d,)


def height(s):
    return 2*s[0]+s[1]


def stub(v,s):
    # Minimal half walk for a suffix, with no matched pairs or flat steps.
    marks = list(v)
    r,d = s
    require(bool(marks[0])==bool(d) and all(marks[1:]),"markers")
    return tuple(marks[(i+1)//2] if (i+d)%2 else 0 for i in range(height(s)))


def diagram(alpha,s,t,m):
    left = stub(alpha[:s[0]+1],s)
    right = stub(alpha[s[0]+1:-m],t)
    row = left[::-1]+tuple(alpha[-m:])+right
    d = walk(row)
    require(read_walk(d)==rename_seq(row),"cut arches")
    i = len(left)
    j = i+m+1
    return d[:i],d[i:j],turn(d[j:])


@lru_cache(None)
def clear_rim(a,fix):
    # Inject half paths of a restricted sector into unrestricted ranks.
    l,h = a
    if not l:
        return np.array([0],np.int32)
    parts = []
    for d in moves_at(l,fix):
        if ways(l-1,h-d,fix):
            part = clear_rim((l-1,h-d),fix)
            pos = extent(l-1,h-d,(d,),()).start
            parts.append(part+pos)
    return np.concatenate(parts)

# SPDX-License-Identifier: Apache-2.0
# Binary64 positive sums and products, with a posteriori inflation by an
# exact rational factor. No floating-point numbers in claimed endpoints.
def upper_double(p,q):
    f = p/q
    a,b = f.as_integer_ratio()
    if a*q<p*b:
        f = float(np.nextafter(f,np.inf))
        a,b = f.as_integer_ratio()
    require(a*q>=p*b and 2.**-1000<f<2.**100,"binary64 conversion")
    require(a*q*2**50<=p*b*(2**50+1),"initial excess")
    return f


def array_block(l,r,L,R):
    table = {}
    for h in range(min(l,r)+1):
        a,b = ways(l,h,L),ways(r,h,R)
        if a and b:
            table[h] = np.zeros((a,b))
    return table


def sum_into(dest,v,r,c):
    if r is None and c is None:
        dest += v
    elif c is None:
        np.add.at(dest,r,v)
    elif r is None:
        np.add.at(dest.T,c,v.T)
    else:
        np.add.at(dest,(r[:,None],c),v)


FIBRES = {}


def multiplicity(ix):
    if ix is None:
        return 1
    entry = FIBRES.get(id(ix))
    if entry is None:
        entry = FIBRES[id(ix)] = ix,int(np.bincount(ix).max())
    require(entry[0] is ix,"index fibres")
    return entry[1]


# SPDX-License-Identifier: Apache-2.0
def collect(orient,alpha,s,t,m):
    if (s,t) in orient:
        return orient[s,t]
    blocks = defaultdict(list)
    for j,row in enumerate(alpha):
        u,d,v = diagram(tuple(int(x) for x in row),s,t,m)
        require(0 not in u and 0 not in v and sum(u)==sum(v)-sum(d),"rim parity")
        blocks[u,v].append((j,turn(d)))
    orient[s,t] = blocks
    return blocks


def compressed(X,u,k,L):
    ix = fold(k,u,L)
    if ix is None:
        return X,None,0
    size = ways(k,sum(u),L)
    if size<=len(ix):
        short = np.zeros((size,X.shape[0]))
        np.add.at(short,ix,X.T)
        return short.T,None,len(ix)
    ids,inv = np.unique(ix,return_inverse=True)
    short = np.zeros((len(ids),X.shape[0]))
    np.add.at(short,inv,X.T)
    return short.T,ids,len(ix)


# SPDX-License-Identifier: Apache-2.0
# Two binary64 matrix products in the pinned NumPy environment.
def product3(X,A,Y):
    a,b = X.shape
    c,d = Y.shape
    require(max(a,c)<=16,"inner dimensions")
    if b*c*(a+d)<=a*d*(b+c):
        A = A.transpose(0,2,1)
        X,Y = Y,X
        flipped = True
    else:
        flipped = False
    H,F,G = A.shape
    def times(U,V):
        if U.size>8000 and min(U.shape+V.shape)>1:
            return np.ascontiguousarray(U) @ np.ascontiguousarray(V)
        if V.shape[1]<=64 and V.shape[0]>28:
            return np.einsum("ij,kj->ik",U,np.ascontiguousarray(V.T),optimize=False)
        return np.einsum("ij,jk->ik",U,np.ascontiguousarray(V),optimize=False)
    B = times(A.reshape(H*F,G),Y).reshape(H,F,-1)
    C = times(B.transpose(0,2,1).reshape(-1,F),X).reshape(H,Y.shape[1],X.shape[1])
    return C if flipped else C.transpose(0,2,1)

# SPDX-License-Identifier: Apache-2.0
def locations(orient,rows,s,t,u,v,k,R):
    key = s,t,u,v,R
    if key not in orient:
        z = [(extent(k,sum(v),w,R).start,i) for i,w in rows]
        pos,ii = np.array(sorted(z),np.int32).T.copy()
        require(np.all(np.diff(pos)>=ways(k,sum(v),R)),"disjoint slices")
        orient[key] = ii,pos
    return orient[key]


def flip_row(Q):
    return {h:v.T for h,v in Q.items()}


def push(Q,op,L,R,factor):
    n,near,keep,costs,_ = op
    i = keep.index(n)
    out = array_block(i+2,len(keep)-i-1,L,R)
    degree = 0
    for a,left,right,b,dst,fl,fr,j in kernel(op,L,R):
        degree += multiplicity(fl)*multiplicity(fr)
        u = Q[a][left,right]
        sum_into(out[b][dst],u if factor[j]==1.0 else u*factor[j],fl,fr)
    Q.clear()
    if n>len(keep):
        return flip_row(out),R,L,degree+1
    return out,L,R,degree+1


# Change the cut of a half-walk matrix, keeping all entries unchanged.
def recut(Q,l,r,target):
    if target<l:
        return flip_row(recut(flip_row(Q),r,l,l+r-target))
    while l<target:
        new = array_block(l+1,r-1,(),())
        for h,x in Q.items():
            for d in (-1,0,1):
                if not ways(r-1,h-d,()):
                    continue
                a = extent(l,h,(-d,),())
                b = extent(r-1,h-d,(d,),())
                new[h-d][a] = x[:,b]
        l,r = l+1,r-1
        Q = new
    return Q


def seam_plan(n):
    # Live order u[0:j],p[j:n+1]. The endpoints touch a formal vacancy.
    ops = []
    for j,op in enumerate(border(n)):
        z = 2 if j==n-1 else 1
        near = [j,j+1]+([j-1] if j else [])
        keep = list(range(j))+[n+1]+list(range(j+z,n+1))
        ops.append((n+1,near,keep,op[3],False))
    return ops


def seam_steps(Q,l,r,n,factors,first=False):
    x = recut(Q,l,r,1)
    Q.clear()
    Q = x
    del x
    count = 0
    for i,(op,f) in enumerate(zip(seam_plan(n),factors,strict=True)):
        if first and i==0:
            require(op[1]==[0,1] and len(f)==8,"initial neighbours")
            f = f.copy()
            for j in range(len(f)):
                if (j&5)!=4:
                    f[j] = 0.
        if i==n-1:
            # Keep only vacant p_n and occupied u_(n-1). The old p_n
            # remains on the boundary until this step. push clears its
            # input dictionary, but never changes the old arrays.
            require(op[1]==[n-1,n,n-2] and len(f)==16,"terminal neighbours")
            selected = f.copy()
            for j in range(len(f)):
                if (j&10)!=8:
                    selected[j] = 0.
            partial,_,_,charge0 = push(Q.copy(),op,(),(),selected)
        Q,_,_,charge = push(Q,op,(),(),f)
        count += charge
    clear_sweeps()
    # The last replacement was also an end of diagonal, so the
    # transposition in push places the reversed word here.
    require(charge0==charge,"same depth for stopped case")
    return recut(flip_row(Q),n+1,0,9),recut(flip_row(partial),n+1,0,9),count


def paths(k,h):
    return list(links_from(k,h,()))


def front(k,h):
    # Top words include the shared position followed by the other
    # through block, if present. No marker is added for the cut block.
    require(0<=h<=3,"front height")
    result = []
    for w in paths(k,h):
        v = read_walk(w+(-1,)*h+(0,))
        result.append(v[:k]+(v[k+h-2],) if h>=2 else v[:k])
    return result

# Process all prefix pairs, from the apex up to the first cut.
def blocks_top(P,Q,plan,apex):
    l = np.repeat(np.array(P,np.uint8),len(Q),axis=0)
    r = np.tile(np.array(Q,np.uint8),(len(P),1))
    require(int(l.max())+int(r.max())<15,"top child labels")
    gone = (~np.any(l==1,axis=1)&~np.any(r==1,axis=1)) if apex else None
    r = np.where(r>int(apex),r+l.max(),r)
    cols = list(l.T)+list(r.T)
    for step,(near,keep,costs,corner) in enumerate(plan):
        mask = sum((cols[i]!=0).astype(np.int32)<<k for k,i in enumerate(near))
        if corner:
            require(step==0 and near==[0,1,len(P[0]),len(P[0])+1],"top corner")
            a,b = cols[0],cols[len(P[0])]
            cols = [np.where((a!=0)&(b!=0)&(v==b),a,v) for v in cols]
        touched = np.zeros_like(mask)
        for i in near:
            touched |= 1<<cols[i].astype(np.int32)
        touched &= -2
        flip = [np.where((touched>>v)&1,np.uint8(15),v) for v in cols]
        off = local_keys(cols+[np.zeros_like(cols[0])],keep)
        on = local_keys(flip+[np.full_like(cols[0],15)],keep)
        dest = np.array([off,on])
        if gone is not None and step==0:
            dest[:,gone]=DEAD
        items = dest.ravel()
        order = np.argsort(items,kind="stable")
        ranked = items[order]
        start = np.flatnonzero(np.r_[True,ranked[1:]!=ranked[:-1]])
        keys = ranked[start]
        size = np.diff(np.append(start,len(items)))
        if keys[-1]==DEAD:
            order = order[:start[-1]]
            keys,size = keys[:-1],size[:-1]
        cols = local_unpack(keys,len(keep))
        require(len(keys)<2**30,"state count")
        del ranked,items,dest
        yield (order,size),mask,len(keys)
        del order,size
    yield np.array(cols,np.uint8).T


def types(h):
    return h//2,h%2


def prefix_set(k,h,mode):
    p = front(k,h)
    if mode=='D':
        return p,slice(None)
    ix = [i for i,w in enumerate(p) if bool(w[0])==(mode=='Z')]
    return [p[i][1:] for i in ix],np.array(ix,np.int32)


# SPDX-License-Identifier: Apache-2.0
def grouped(links,mask,n,choices):
    order,size = links
    require(len(size)==n and size.min()>0 and choices<256 and int(mask.max())<choices//2,"prefix masks")
    stop = np.cumsum(size)
    require(stop[-1]==len(order),"all retained terms")
    src = (order%len(mask)).astype(np.int32)
    key = (mask[src]+(order>=len(mask))*(choices//2)).astype(np.uint8)
    start = stop-size
    pieces = []
    for d in np.unique(size):
        rows = np.where(size==d)[0].astype(np.int32)
        seq = start[rows,None]+np.arange(d)
        pieces.append((rows,src[seq],key[seq]))
    return (n,pieces),int(size.max())


def top_geometry(k,mode,ops,h,g):
    m = k-1-int(mode!='D')
    plan = top_plan(ops,m,h//2,g//2)
    P,I = prefix_set(k,h,mode)
    Q,J = prefix_set(k,g,mode)
    seq = blocks_top(P,Q,plan,mode=='Z')
    steps = []
    cost = 1
    for op in plan:
        links,mask,size = next(seq)
        step,d = grouped(links,mask,size,len(op[2]))
        steps.append(step)
        cost += 1+d
        del links,mask
    alpha = next(seq)
    order = None
    size = len(P)*len(Q)
    for t,(n,rows) in enumerate(steps):
        require(0<size<2**30,"gather range")
        last = t+1==len(steps)
        inv = None if last else np.empty(n,np.int32)
        blocks = []
        p = 0
        for idx,u,key in rows:
            require(0<=u.min() and u.max()<size,"input index")
            if order is not None:
                u = order[u]
            if not last:
                inv[idx] = np.arange(p,p+len(idx),dtype=np.int32)
            blocks.append((idx if last else p,u,key))
            p += len(idx)
        require(p==n,"all prefix states")
        steps[t] = n,blocks
        order,size = inv,n
    return I,J,steps,alpha,cost


def top_eval(A,B,steps,factors):
    a,b = A.shape[1],B.shape[1]
    require(max(a,b)<=16,"separation size")
    block = max(1,49000000//(max(len(A)*len(B),max(n for n,rows in steps))*b))
    pool = np.empty(max(340000,max(len(r[1][0]) for n,rows in steps for r in rows)*a*b))
    banks = [None,None]
    result = np.empty((steps[-1][0],a,b))
    for j in range(0,a,block):
        part = A[:,j:j+block]
        x = np.einsum("ij,kl->ikjl",part,B,optimize=False).reshape(-1,len(part.T)*b)
        for t,((n,rows),f) in enumerate(zip(steps,factors)):
            if t and t%8==0:
                check_range(x,235)
            required = n*x.shape[1]
            if banks[t%2] is None or banks[t%2].size<required:
                banks[t%2] = np.empty(required)
            out = banks[t%2][:required].reshape(n,x.shape[1])
            for idx,src,w in rows:
                chunk = min(8192,max(1,340000//(src.shape[1]*x.shape[1])))
                for i in range(0,len(src),chunk):
                    s = slice(i,i+chunk)
                    ids = src[s]
                    if t+1<len(steps) and ids.shape[1]==1:
                        dst = out[idx+i:idx+i+len(ids)]
                        np.take(x,ids[:,0],axis=0,out=dst,mode="clip")
                        np.multiply(dst,f[w[s]],out=dst)
                        continue
                    z = pool[:ids.size*x.shape[1]].reshape(*ids.shape,x.shape[1])
                    np.take(x,ids,axis=0,out=z,mode="clip")
                    if t+1==len(steps):
                        out[idx[s]] = np.einsum("ab,abc->ac",f[w[s]],z,optimize=False)
                    else:
                        dst = out[idx+i:idx+i+len(ids)]
                        np.einsum("ab,abc->ac",f[w[s]],z,out=dst,optimize=False)
            x = out
        result[:,j:j+block] = x.reshape(-1,len(part.T),b)
    return result


def add_middle(parts):
    if len(parts)==1:
        return parts[0]
    (P,A),(Q,B) = parts
    alpha,idx = np.unique(np.concatenate((P,Q)),axis=0,return_inverse=True)
    mid = np.zeros((len(alpha),)+A.shape[1:])
    np.add.at(mid,idx.ravel(),np.concatenate((A,B)))
    return alpha,mid


def suffix_ids(k,cases):
    results = {}
    for h in range(4):
        count=0
        for L in cases:
            if ways(k,h,L):
                results[L,h] = clear_rim((k,h),L)
                count += len(results[L,h])
        require(count==ways(k,h,()),"suffix partition")
    return results


def setup_sweep(k,mode):
    n = k+12
    w = n-int(mode!='D')
    m = w-k-4
    ops,order = make("D",n) if mode=='D' else interior(n,mode=='Z')
    seq,order = spatial(ops,order)
    require(order==list(range(w+1)),"physical output")
    return ops,seq[m*(m+1)//2:]


# SPDX-License-Identifier: Apache-2.0
# SPDX-License-Identifier: Apache-2.0
def read_tables(n,raw):
    k = n-12
    pos = 0
    tables = []
    def next_bytes(number):
        nonlocal pos
        pos += number
        data = np.frombuffer(raw[pos-number:pos],np.uint8)
        require(len(data)==number,"expansion length")
        return data.astype(np.int64)
    def get(rows,rank):
        e = next_bytes(rows)-160
        lo,mid,hi = next_bytes(3*rows*rank).reshape(3,rows,rank)
        d = lo+(mid<<8)+(((hi^128)-128)<<16)
        require(abs(d).max()<=2**23,"signed digits")
        return d,e
    def inner(r,s):
        B = {}
        for h in range(4):
            B[h] = {}
            for g,d in routes(h):
                a,e = get(1,r[h]*s[g])
                B[h][g,d] = a.reshape(r[h],s[g]),int(e[0])
        return B
    for _ in range(2):
        rank = next_bytes(12)
        require(min(rank)>=1 and max(rank)<=16,"ranks")
        r,s,t = rank[:4].tolist(),rank[4:8].tolist(),rank[8:].tolist()
        L = {h:get(ways(9,h,()),r[h]) for h in range(4)}
        R = {j:get(ways(k,j,()),t[j]) for j in range(4)}
        tables.append((L,inner(r,s),inner(s,t),R))
    require(pos==len(raw),"end of expansions")
    return tables


def high_pair(a,b):
    # floor(a b^t / 2^52) with signed 64-bit arithmetic.
    bits = (1<<25)-1
    u,v = a>>25,a&bits
    x,y = b.T>>25,b.T&bits
    return (u@x+((u@y+v@x+((v@y)>>25))>>25))>>2


def exact_table(data,store=False):
    L,M,P,R = data
    lower = {}
    bound = 1
    for h,(a,u) in L.items():
        for (g,d),(b,v) in M[h].items():
            first = a@b
            first_abs = abs(a)@abs(b)
            for (j,e),(c,w) in P[g].items():
                q,z = R[j]
                p = high_pair(first,q@c.T)
                s = high_pair(first_abs,abs(q)@abs(c.T))
                require(p.min()>0,"positive table")
                bound = max(bound,1+int((s//p).max()))
                require(bound<=8192,"condition")
                x = np.ldexp(p.astype(np.float64),u[:,None]+v+w+z+52)
                require(x.min()>=2.**-160 and x.max()<=2.**40,"table range")
                if store:
                    lower[h,g,d,j,e] = x
    return lower,bound


def check_range(v,e):
    require(np.all(np.isfinite(v)) and np.all((v==0.)|(np.abs(v)>=2.**(-e))),"product lattice")


def inputs(k,data,mode,weights):
    n = k+12
    L,M,P,R = data
    A,B,C,E = {},{},{},{}
    def row(v):
        x = row_cost(v,n)
        return prod(weights[t] for t in x),D**len(x)
    def without(v,i):
        p,q = row(v)
        if v[i]:
            p *= D
            q *= weights[inside([point(n,0,i)])]
        return upper_double(p,q)
    def scale(u,v):
        checked = np.asarray(v,np.float64)
        require(min(v)>=2.**-80 and max(v)<=2.**30,"half-row range")
        return u*checked[:,None]
    for h in range(4):
        a,u = L[h]
        c,w = R[h]
        A[h] = np.ldexp(a.astype(np.float64),u[:,None])
        E[h] = np.ldexp(c.astype(np.float64),w[:,None])
        if mode!='D':
            A[h] = scale(A[h],[upper_double(*row(v[:9]+(0,)*(n-9))) for v in front(9,h)])
            E[h] = scale(E[h],[without((0,)*12+v[:k][::-1],12) for v in front(k,h)])
        for src,dst,i in ((M,B,8),(P,C,10)):
            dst[h] = {}
            for (g,d),(b,e) in src[h].items():
                z = np.ldexp(b.astype(np.float64),e)
                if mode!='D':
                    v = (0,)*i+(h%2,(g+d[0])%2,g%2)+(0,)*(n-i-3)
                    z = scale(z,[without(v,i)])
                dst[h][g,d] = z
        for v in (A[h],E[h],*B[h].values(),*C[h].values()):
            check_range(v,150)
            require(np.max(np.abs(v))<2.**60,"factor range")
    return A,B,C,E

def scalar_factors(ops,weights,apex=False):
    lower = upper = Fraction(1)
    table = []
    for op in ops:
        raw = [Fraction(prod(weights[t] for t in w),D**len(w)) for w in op[3]]
        if apex and not table:
            require(op[1]==[0,1,N-1,N] and len(raw)==32,"apex masks")
            for j in range(len(raw)):
                raw[j] *= 1-(1-RHO)*(1-ALPHA[j&3])*(1-ALPHA[(j>>2)&3])
        lo,hi = min(raw),max(raw)
        require(lo*2**20>=1,"local grid")
        lower *= min(Fraction(1),lo)
        upper *= 2*max(Fraction(1),hi)
        table.append(np.array([upper_double(f.numerator,f.denominator) for f in raw]))
    require(lower*2**(90 if len(ops)<=18 else 440)>=1 and upper<2**340,"factor ranges")
    return table


def padding(k):
    return extent(0,0,(0,)*k,()).start


# SPDX-License-Identifier: Apache-2.0
# A second cut two lattice steps farther along each input.
def outer_shape(g):
    return (0,)*(3-g)+(1,)*g


def routes(h):
    for g in range(4):
        for d in it.product((-1,0,1),repeat=2):
            if g+d[0]>=0 and sum(d)+g==h:
                yield g,d


def small_words(h,j,V,cols):
    # A dummy left end with j unresolved steps and no closed parts,
    # padded on the outside with zeros. Then the two inward steps.
    f = outer_shape(j)
    a = next(iter(V.values())).shape[0]
    z = np.zeros((ways(5,h,f),cols,a))
    for (g,d),x in V.items():
        if j==g:
            p = extent(0,0,f+d,f)
            require(p.stop-p.start==1,"artificial exterior")
            z[p.start] = x.T
    return z


def stacked(X,signs,fix):
    idx = fold(5,signs,fix)
    if idx is not None:
        out = np.zeros((ways(5,sum(signs),fix),)+X.shape[1:])
        np.add.at(out,idx,X)
        X = out
    return X.reshape(-1,X.shape[-1]).T


def bridge_put(Q,T,X,Y,swap,alpha,s,t,m,L,R,orient):
    groups = collect(orient,alpha,s,t,m)
    if swap:
        T = T.transpose(0,2,1)
    count = 0
    A,B = {},{}
    p,q = X.shape[1],Y.shape[1]
    for (u,v),rows in groups.items():
        if u not in A:
            A[u] = stacked(X,u,L)
        if v not in B:
            B[v] = stacked(Y,v,R)
        x,y = A[u],B[v]
        count += len(X)+len(Y)+1
        dst = Q[sum(u)]
        b,d = x.shape[1]//p,y.shape[1]//q
        batch = max(1,min(2048,600000//(b*d*p*q)))
        ii,jj = locations(orient,rows,s,t,u,v,5,R)
        for j in range(0,len(ii),batch):
            sel = slice(j,j+batch)
            out = product3(x,T[ii[sel]],y).reshape(-1,b,p,d,q)
            ids = (jj[sel,None]+np.arange(d)).ravel()
            dst[:,ids] += out.transpose(1,0,3,2,4).reshape(b,-1,p,q)
    return count


def bridge_path(ops,k):
    cut = k-5
    for length,near,keep,cost,corner in ops:
        a = length-2*cut
        yield a,[t-cut for t in near],[t-cut if t!=length else a for t in keep[cut:len(keep)-cut]],cost,corner


def wide_block(l,r,L,R,p,q):
    return {h:np.zeros((ways(l,h,L),ways(r,h,R),p,q)) for h in range(min(l,r)+1)
            if ways(l,h,L) and ways(r,h,R)}


def bridge_axis(d,x,r):
    if x.size<6000 or x.size<len(r)*100:
        np.add.at(d,r,x)
    else:
        a = 0
        for b in (*(np.flatnonzero(r[1:]!=r[:-1]+1)+1),len(r)):
            j = r[a]
            d[j:j+(b-a)] += x[a:b]
            a = b


def bridge_push(Q,op,L,R,factor,p,q):
    n,near,keep,costs,_ = op
    i = keep.index(n)
    out = wide_block(i+2,len(keep)-i-1,L,R,p,q)
    degree = 0
    used = defaultdict(set)
    for a,left,right,b,dst,fl,fr,j in kernel(op,L,R):
        degree += multiplicity(fl)*multiplicity(fr)
        u = Q[a][left,right]
        d = out[b][dst]
        key = dst.start,dst.stop
        if key not in used[b]:
            require(all(t<=dst.start or s>=dst.stop for s,t in used[b]),"separate strips")
            used[b].add(key)
            if fl is None and fr is None:
                if factor[j]==1.:
                    d[:] = u
                else:
                    np.multiply(u,factor[j],out=d)
                continue
        x = u if factor[j]==1.0 else u*factor[j]
        if fl is None and fr is not None:
            bridge_axis(d.swapaxes(0,1),x.swapaxes(0,1),fr)
        elif fr is None and fl is not None:
            bridge_axis(d,x,fl)
        else:
            sum_into(d,x,fl,fr)
    Q.clear()
    if n>len(keep):
        return {h:v.swapaxes(0,1) for h,v in out.items()},R,L,degree+1
    return out,L,R,degree+1


def bridge_sum(m,k,b,c,heads,V,after,p,q,orient):
    L,R = outer_shape(b),outer_shape(c)
    Q = wide_block(5,m+6,L,R,p,q)
    err = 80
    for h,g in it.product(range(4),repeat=2):
        X,Y = V[b,h],V[c,g]
        if not len(X) or not len(Y):
            continue
        alpha,T = heads[min(h,g),max(h,g)]
        if h>g:
            alpha = reversed_top(alpha,types(g),types(h),m)
        err += bridge_put(Q,T,X,Y,h>g,alpha,types(h),types(g),m,L,R,orient)
    for j,(op,(_,f)) in enumerate(zip(bridge_path([z for z,w in after],k),after,strict=True)):
        if j%8==0:
            for v in Q.values():
                check_range(v,300)
            del v
        length,_,keep,_,_ = op
        i = keep.index(length)
        require(i>=len(L) and len(keep)-i-1>=len(R),"artificial stub")
        Q,L,R,cost = bridge_push(Q,op,L,R,f,p,q)
        err += cost
    require(L==outer_shape(b) and R==outer_shape(c),"direction after two diagonals")
    return Q,err


# SPDX-License-Identifier: Apache-2.0
# Expand the two short exterior representations after the second cut.
@lru_cache(None)
def ends(g):
    fix = outer_shape(g)
    return [(route[3-g:],i) for h in range(4)
            for i,route in enumerate(links_from(3,h,fix))]


@lru_cache(None)
def offsets(k,fix,a,b,m):
    # Rank of each extension of m steps from a to b, actual prefix at rank zero.
    if not m:
        return np.zeros(int(a==b),np.int32)
    parts = []
    for d in (-1,0,1):
        if not ways(k+m-1,b-d,fix):
            continue
        v = offsets(k,fix,a,b-d,m-1)
        if len(v):
            parts.append(v+extent(k+m-1,b-d,(d,),fix).start)
    return np.concatenate(parts) if parts else np.empty(0,np.int32)


@lru_cache(None)
def extension_codes(a,b,m):
    if b<0 or abs(a-b)>m:
        return np.zeros(0,np.int32),np.zeros(0,np.int32)
    if not m:
        return np.zeros(1,np.int32),np.zeros(1,np.int32)
    forward,back = [],[]
    for d in (-1,0,1):
        x,y = extension_codes(a,b-d,m-1)
        forward.append(x+(1+d)*3**(m-1))
        back.append(3*y+1-d)
    return np.concatenate(forward),np.concatenate(back)


@lru_cache(None)
def reverse_indices(a,b,m):
    f,r = extension_codes(a,b,m)
    u,v = extension_codes(b,a,m)
    require(len(f)==len(u) and np.all(f[1:]>f[:-1]) and 3**m<2**30,"extension indexing")
    p = np.searchsorted(u,r)
    require(np.array_equal(u[p],r) and np.array_equal(v[p],f),"reflected extensions")
    return p


def bridge_index(b,c,u,i,v,j,m):
    if b<=c:
        use = offsets(3,outer_shape(c),sum(v),sum(u),m)+j
        return sum(u),i,use
    use = offsets(3,outer_shape(b),sum(u),sum(v),m)+i
    return sum(v),j,use[reverse_indices(sum(v),sum(u),m)]


def unroll(Q,A,X,Y,b,c,m,k,L,R,extra):
    if extra:
        X = X*2
    count = 0
    lhs = {u:compressed(X,u,k,L) for u,i in ends(b)}
    rhs = {v:compressed(Y,v,k,R) for v,j in ends(c)}
    for u,i in ends(b):
        x,idx,cost1 = lhs[u]
        for v,j in ends(c):
            y,jdx,cost2 = rhs[v]
            count += cost1+cost2+1
            s,t,src = bridge_index(b,c,u,i,v,j,m+1)
            starts = offsets(k,R,sum(v),sum(u),m+1)
            require(len(starts)==len(src),"exterior counts")
            if not len(src):
                continue
            dst = Q[sum(u)]
            p,q = x.shape
            r,d = y.shape
            batch = max(1,min(2048,32000//max(q*d,q*r,p*d)))
            cols = np.arange(d,dtype=np.int32) if jdx is None else jdx
            require(p*r<=36 and dst.size<2**31 and dst.T.flags.c_contiguous,"flatten")
            require(src.min()>=0 and src.max()<A[s].shape[1],"source")
            require(starts.min()>=0 and int(starts.max())+int(cols.max())<dst.shape[1],"destination")
            kernel3 = (x[:,None,None,:]*y[None,:,:,None]).reshape(p*r,d*q)
            if b>c:kernel3 = kernel3.reshape(p,r,-1).swapaxes(0,1).reshape(p*r,d*q)
            for z in range(0,len(src),batch):
                sl = slice(z,z+batch)
                T = A[s][t].take(src[sl],axis=0,mode="clip")
                vals = (T.reshape(len(T),-1)@kernel3).reshape(len(T),d,q)
                ids = starts[sl,None]+cols
                if idx is not None:
                    # In this branch the folded left support is strictly sparse.
                    flat = idx+dst.shape[0]*ids[...,None]
                    dst.T.reshape(-1)[flat] += vals
                elif sum(u)==b and sum(v)==c:
                    # Only these source heights can have reached this block
                    # so far, and the unchanged prescription is unique.
                    require(idx is None and jdx is None,"unchanged ranks")
                    dst.T[ids.reshape(-1)] = vals.reshape(-1,q)
                elif idx is None:
                    ids = ids.reshape(-1)
                    dst.T[ids] = dst.T.take(ids,axis=0,mode='clip')+vals.reshape(-1,q)
    return count


# SPDX-License-Identifier: Apache-2.0
def joined(Q,l,r):
    out = {h:v for h,v in Q.items() if h<4}
    count = 0
    for h,v in Q.items():
        if h<4:
            continue
        signs = (1,1)+(-1,1)*(h//2-1)+(1,)*(h%2)
        f = fold(l,signs,())
        g = fold(r,signs,())
        sum_into(out[sum(signs)],v,f,g)
        count += multiplicity(f)*multiplicity(g)
    return out,count


# SPDX-License-Identifier: Apache-2.0
def three_cuts(Q,k):
    total = 0
    l,r = 9,k+4
    for goal in (9,11,13):
        if goal!=l:
            Q = recut(Q,l,r,goal)
            l,r = goal,l+r-goal
        Q,count = joined(Q,l,r)
        total += count
    V = recut(Q,l,r,9)
    out = {}
    for h,v in V.items():
        if h>=4:
            require(not np.any(v),"first cut")
            continue
        count = 0
        for g,d in routes(h):
            for j,e in routes(g):
                z = v[:,extent(k,j,e+d,())]
                out[h,g,d,j,e] = z
                count += np.count_nonzero(z)
        require(count==np.count_nonzero(v),"other cuts")
    return out,total


def high_scalar(b,q):
    # floor(b q / 2^52), where 0 <= b < 2^54 and 0 <= q <= 2^52.
    mask = (1<<26)-1
    x,y = b>>26,b&mask
    u,v = q>>26,q&mask
    return x*u+((x*v+y*u+((y*v)>>26))>>26)


def comparison(tables,Q,k,cost,condition,small,reserve,factor=Fraction(1),first=False):
    top = 2**52
    require(0<reserve<1, "positive margin")
    delta = cost*condition**2+(small<<28)+1
    delta += -(-(top*reserve.numerator)//reserve.denominator)
    require(cost<2**32 and 4*delta<top,"error depth")
    cap = (top-delta)*factor.numerator//factor.denominator
    require(0<cap<=top-delta,"comparison scale")
    left = {}
    if first:
        for i in range(4):
            prices = []
            for w in front(9,i):
                r = factor * (ALPHA[bool(w[1])+2*bool(w[2])] if w[0] else 1)
                prices.append((top-delta)*r.numerator//r.denominator)
            left[i] = np.array(prices,np.int64)[:,None]
            require(np.all((left[i]>0)&(left[i]<=cap)),"first price")
    em1,em2 = padding(9),padding(k)
    require(Q.keys()==tables.keys(),"target keys")
    slack = 2**54
    for h,Z in Q.items():
        require(np.all(np.isfinite(Z)) and np.all(Z>=0.),"finite image")
        Y = tables[h]
        require(Y.shape==Z.shape,"target shape")
        if h==(0,0,(0,0),0,(0,0)):
            require(Y[em1,em2]>=1.,"empty response")
            Z[em1,em2] = 0.
        require(np.all(Z<=Y),"unrounded comparison")
        v,e = np.frexp(Y)
        b = np.ldexp(v,54).astype(np.int64)
        p = np.ceil(np.ldexp(Z,54-e)).astype(np.int64)
        bound = high_scalar(b,left[h[0]] if first else cap)
        slack = min(slack,int((bound-p).min()))
    print("depth",cost,"short depth",small,"condition",condition,"error units",delta,"slack units",slack,flush=True)
    require(slack>=0,"super-solution")


def second_stage(m,k,heads,data,after):
    ops = after[:2*m+3]
    _,M,C = data
    orient = {}
    V = {(b,h):small_words(h,b,M[h],C[b].shape[1]) for b,h in it.product(range(4),repeat=2)}
    result = {}
    err = 0
    for b,c in it.combinations_with_replacement(range(4),2):
        Q,d = bridge_sum(m,k+2,b,c,heads,V,ops,C[b].shape[1],C[c].shape[1],orient)
        for v in Q.values():
            check_range(v,300)
        result[b,c] = Q
        err = max(err,d)
    return result,err


def label_cases(k,mode):
    if k==6:
        labels = ("000 001 010 0110 0111 100 1010 1011 1100 1101 1110 11110 111110 111111"
                  if mode=="D" else "00 010 011 100 101 110 1110 1111")
        return [tuple(map(int,s)) for s in labels.split()]
    return [(0,),(1,)]


# SPDX-License-Identifier: Apache-2.0
# Sweep nonnegative sectors in binary32 after the signed work is complete.
# Keep all positive inputs of a move far above the subnormal range.
LIFT = 2.**80
BASE = np.float32(2.**-42)


def lift_block(Q):
    for h,v in Q.items():
        z = np.empty(v.shape,np.float32)
        with np.errstate(under="ignore"):
            np.multiply(v,LIFT,out=z,dtype=np.float64)
        np.maximum(z,BASE,out=z)
        Q[h] = z


def conversion(f):
    v = f.astype(np.float32)
    v = np.where(v.astype(np.float64)<f,np.nextafter(v,np.float32(np.inf)),v)
    require(np.all(v>=2.**-6) and np.all(v.astype(np.float64)>=f),"binary32 factors")
    return v


# SPDX-License-Identifier: Apache-2.0
def sum_axis(dst,x,idx,w):
    if x.shape[1]>=320 and x.shape[0]<=384:
        for i,j in enumerate(idx):
            if w==1:
                dst[j] += x[i]
            else:
                dst[j] += x[i]*w
        return
    if x.size>=35000 and (x.shape[1]<=12 or (x.strides[0]==4 and dst.strides[0]==4 and x.shape[1]<=256)):
        idx = idx.astype(np.intp,copy=False)
        if w!=1:
            x = x*w
        for t in range(x.shape[1]):
            np.add.at(dst[:,t],idx,x[:,t])
        return
    if x.size<40000:
        np.add.at(dst,idx,x if w==1 else x*w)
        return
    order = np.argsort(idx,kind="stable")
    freq = np.bincount(idx)
    start = np.cumsum(freq)-freq
    for d in np.unique(freq):
        if not d:
            continue
        rows = np.flatnonzero(freq==d)
        if d==1:
            v = x[order[start[rows]]]
        else:
            src = order[start[rows,None]+np.arange(d)]
            v = np.einsum("abc->ac",x[src],optimize=False)
        if w!=1:
            v *= w
        dst[rows] += v


def short_push(Q,op,L,R,factor,work,initial):
    n,near,keep,costs,_ = op
    i = keep.index(n)
    shapes = {h:(ways(i+2,h,L),ways(len(keep)-i-1,h,R))
              for h in range(min(i+2,len(keep)-i-1)+1) if ways(i+2,h,L) and ways(len(keep)-i-1,h,R)}
    total = sum(v*w for v,w in shapes.values())
    if len(work[0])<total or 10*len(work[0])>11*total:
        work[0] = np.empty(total,np.float32)
    store = work[0]
    work.reverse()
    require(all(not np.may_share_memory(store,q) for q in Q.values()),"separate work arrays")
    out = {}
    base = 0
    for h,(v,w) in shapes.items():
        out[h] = store[base:base+v*w].reshape(v,w,order='F' if 2*i+3>=len(keep) else 'C')
        base += v*w
    degrees = defaultdict(int)
    plan = list(kernel(op,L,R,initial))
    plan.sort(key=lambda t:(t[3],t[4].start,t[5] is not None or t[6] is not None))
    ends = {}
    skip = False
    for z0,(a,left,right,b,dst,fl,fr,j) in enumerate(plan):
        if skip:
            skip = False
            continue
        key = b,dst.start,dst.stop
        start = not degrees[key]
        degrees[key] += multiplicity(fl)*multiplicity(fr)
        u = Q[a][left,right]
        d = out[b][dst]
        w = factor[j]
        if start:
            p = ends.get(b,0)
            require(p<=dst.start<dst.stop,"separate row ranges")
            out[b][p:dst.start] = 0.
            ends[b] = dst.stop
            if fl is None and fr is None:
                if z0+1<len(plan):
                    o,s,t,y,pos,x1,x2,j1 = plan[z0+1]
                    if (y,pos.start,pos.stop)==key and x1 is None and x2 is None:
                        v = Q[o][s,t]
                        w1 = factor[j1]
                        if w==1. and w1==1.:
                            np.add(u,v,out=d)
                            skip = True
                        elif d.size>=512:
                            dd,uu,vv = (d.T,u.T,v.T) if d.strides[0]<d.strides[1] else (d,u,v)
                            stride = max(1,32768//dd.shape[1])
                            for j2 in range(0,len(dd),stride):
                                s0 = slice(j2,j2+stride)
                                np.multiply(uu[s0],w,out=dd[s0])
                                dd[s0] += w1*vv[s0]
                            skip = True
                        if skip:
                            degrees[key] += 1
                            continue
                if w==1.:
                    d[:] = u
                else:
                    np.multiply(u,w,out=d)
                continue
            d.fill(0.)
        if fl is not None and fr is None:
            sum_axis(d,u,fl,w)
        elif fr is not None and fl is None:
            sum_axis(d.T,u.T,fr,w)
        elif fl is None and fr is None and w!=1. and u.size>131072:
            if d.strides[0]<d.strides[1]:
                d,u = d.T,u.T
            for z in range(0,len(u),max(1,65536//u.shape[1])):
                sl = slice(z,z+max(1,65536//u.shape[1]))
                d[sl] += u[sl]*w
        else:
            sum_into(d,u if w==1.0 else u*w,fl,fr)
    Q.clear()
    for b,v in out.items():
        v[ends.get(b,0):] = 0.
    degree = max(degrees.values())+2
    if n>len(keep):
        return flip_row(out),R,L,degree
    return out,L,R,degree


# SPDX-License-Identifier: Apache-2.0
# A second pair of diagonals. At each end the next two steps are
# attached to the new three-step artificial walk before the relabelling.
def advance_middle(Q,T,x,y,src,dst,p,q):
    b,d = x.shape[1]//p,y.shape[1]//q
    require(len(src)==len(dst) and b>0 and d>0,"middle indices")
    batch = max(1,min(4096,700000//(b*d*p*q)))
    for i in range(0,len(src),batch):
        sl = slice(i,i+batch)
        out = product3(x,T[src[sl]],y).reshape(-1,b,p,d,q)
        ids = (dst[sl,None]+np.arange(d)).ravel()
        Q[:,ids] += out.transpose(1,0,3,2,4).reshape(b,-1,p,q)


def pair_middle(m,k,b,c,heads,V,after,p,q):
    L,R = outer_shape(b),outer_shape(c)
    size = p*sum(ways(5,h,L)*ways(m+6,h,R) for h in range(6))
    width = max(1,47500000//max(1,size))
    if width>=q:
        return slice_middle(m,k,b,c,heads,V,after,p,q,slice(None))
    result = wide_block(3,m+6,L,R,p,q)
    error = 0
    for j in range(0,q,width):
        d = min(q-j,width)
        sl = slice(j,j+d)
        out,e = slice_middle(m,k,b,c,heads,V,after,p,d,sl)
        error = max(error,e)
        require(set(result)==set(out),"rank segmentation")
        for h in out:
            result[h][:,:,:,sl] = out[h]
        del out
    return result,error


def slice_middle(m,k,b,c,heads,V,after,p,q,sl):
    L,R = outer_shape(b),outer_shape(c)
    Q = wide_block(5,m+6,L,R,p,q)
    err = 80
    for g,j in it.product(range(4),repeat=2):
        X,Y = V[b,g],V[c,j]
        if not len(X) or not len(Y):
            continue
        Y = Y[:,sl,:]
        A = heads[min(g,j),max(g,j)]
        lhs = {u:stacked(X,u,L) for u,i in ends(g)}
        rhs = {v:stacked(Y,v,R) for v,t in ends(j)}
        for u,i in ends(g):
            x = lhs[u]
            for v,t in ends(j):
                y = rhs[v]
                err += len(X)+len(Y)+1
                s,r,src = bridge_index(g,j,u,i,v,t,m+1)
                dst = offsets(5,R,sum(v),sum(u),m+1)
                require(len(src)==len(dst),"second middle")
                if not len(src):
                    continue
                T = A[s][r]
                if g>j:
                    T = T.transpose(0,2,1)
                advance_middle(Q[sum(u)],T,x,y,src,dst,p,q)
    for i,(op,(_,f)) in enumerate(zip(bridge_path([z for z,w in after],k),after,strict=True)):
        if i%8==0:
            for v in Q.values():
                check_range(v,300)
            del v
        length,_,keep,_,_ = op
        j = keep.index(length)
        require(j>=len(L) and len(keep)-j-1>=len(R),"second stub")
        Q,L,R,cost = bridge_push(Q,op,L,R,f,p,q)
        err += cost
    require(L==outer_shape(b) and R==outer_shape(c),"direction after four diagonals")
    return Q,err


def third_stage(m,k,heads,data,after):
    ops = after[:2*m+3]
    _,_,M,C = data
    V = {(b,h):small_words(h,b,M[h],C[b].shape[1]) for b,h in it.product(range(4),repeat=2)}
    result = {}
    err = 0
    order = list(it.combinations_with_replacement(range(4),2))
    order.sort(key=lambda t:sum(ways(5,h,outer_shape(t[0]))*ways(m+6,h,outer_shape(t[1])) for h in range(6))
               *C[t[0]].shape[1]*C[t[1]].shape[1], reverse=True)
    for b,c in order:
        Q,d = pair_middle(m,k+2,b,c,heads,V,ops,C[b].shape[1],C[c].shape[1])
        for v in Q.values():
            check_range(v,300)
        result[b,c] = Q
        err = max(err,d)
    return result,err


# SPDX-License-Identifier: Apache-2.0
# Keep the first two steps at both ends while sectors with those steps
# in common are combined. Only the absolute values of the steps are fixed.
@lru_cache(None)
def embed_subset(l,h,full,short):
    require(full[:len(short)]==short,"nested sector")
    if len(full)==len(short) or not l:
        return np.arange(ways(l,h,full),dtype=np.int32)
    out = np.empty(ways(l,h,full),np.int32)
    pos = 0
    for d in moves_at(l,full):
        if ways(l-1,h-d,full):
            part = embed_subset(l-1,h-d,full,short)
            offset = extent(l-1,h-d,(d,),short).start
            np.add(part,offset,out=out[pos:pos+len(part)])
            pos += len(part)
    require(pos==len(out),"embedding complete")
    return out


def clear_sweeps():
    FIBRES.clear()
    clear_rim.cache_clear()
    fold.cache_clear()
    embed_subset.cache_clear()


def collect_short(A,Q,l,r,L,R,T,U):
    for h,z in Q.items():
        a = embed_subset(l,h,L,T)
        b = embed_subset(r,h,R,U)
        require(z.shape==(len(a),len(b)),"range to collect")
        if R==U:
            for row,src in zip(a,z,strict=True):
                A[h][row] += src
        else:
            require(b.min()>=0 and b.max()<A[h].shape[1],"embedded columns")
            for t in range(0,len(b),32768):
                sl = slice(t,t+32768)
                ix = b[sl].astype(np.intp)
                for row,src in zip(a,z,strict=True):
                    dst = A[h][row]
                    dst[ix] = dst.take(ix,mode="clip")+src[sl]


def sweep_to(Q,l,r,L,R,after,low,limit,short):
    work = [(),()]
    for j,(op,f) in enumerate(after):
        if l==limit:
            break
        length,_,keep,_,_ = op
        i = keep.index(length)
        initial = L,R
        L,R = L[:i],R[:len(keep)-i-1]
        require((l,r)==(i+1,length-i) and i>=len(L) and
                length+1-i-(length+2-len(keep))>=len(R),"sector cut")
        if limit>=4:
            require(limit<=5 and j<18-limit and low[j].min()>=.125,"early range")
        else:
            require(low[j].min()>=.0625,"later range")
        if limit<4 and j%20==0:
            for block in Q.values():
                np.maximum(block,BASE,out=block)
            del block
        Q,L,R,degree = short_push(Q,op,L,R,low[j],work,initial)
        short += degree
        l,r = i+2,len(keep)-i-1
        if len(keep)<length:
            l,r = r,l
    else:
        j = len(after)
    return Q,l,r,L,R,j,short


def sweep_groups(k,mode,w,m,data,mid,after,cost):
    cases = label_cases(k,mode)
    index = suffix_ids(k,cases)
    low = [conversion(f) for op,f in after]
    bound = sectors = scost = 0
    common = {h:np.zeros((ways(1,h,()),ways(w+1,h,())),np.float32) for h in range(2)}
    groups = defaultdict(list)
    require(k==6 and min(map(len,cases))>=2,"six outside steps")
    for x,y in it.combinations_with_replacement(cases,2):
        d = 3 if mode=="D" and x[:2]==y[:2]==(1,1) else 2
        groups[y[:d],x[:d]].append((x,y))
    for (T,U),pairs in sorted(groups.items(),reverse=True):
        clear_sweeps()
        offsets.cache_clear()
        pooled = {h:np.zeros((ways(3,h,T),ways(w+1,h,U)),np.float32) for h in range(4) if ways(3,h,T) and ways(w+1,h,U)}
        gdepth = 0
        previous = ()
        def combine(total,Q):
            if total is None:
                return Q
            require(total.keys()==Q.keys(),"early support")
            for h,z in Q.items():
                require(z.shape==total[h].shape,"early shape")
                total[h] += z
            Q.clear()
            return total
        def p4(p):
            x,y = p
            return y[:4],x[:4]
        def p5(p):
            x,y = p
            return y[:5],x[:5]
        pairs.sort(key=lambda p:(p4(p),p5(p),p[1],p[0]),reverse=True)
        for (v4,u4),quad in it.groupby(pairs,key=p4):
            q4 = None
            d4 = n4 = 0
            for (v5,u5),quint in it.groupby(quad,key=p5):
                q5 = None
                d5 = n5 = 0
                for L,R in quint:
                    if R!=previous:
                        offsets.cache_clear()
                        clear_sweeps()
                        previous = R
                    nose = (L[0]+4,)+L[1:]
                    active = (R[0]+2,)+R[1:]
                    Q = {h:z.T for h,z in array_block(w+1,k,active,nose).items() if h<=3}
                    err = cost+80
                    for b,c in it.product(range(4),repeat=2):
                        if (L,b) not in index or (R,c) not in index or (L==R and b>c):
                            continue
                        X,Y = data[3][b][index[L,b]].T,data[3][c][index[R,c]].T
                        err += unroll(Q,mid[min(b,c),max(b,c)],X,Y,b,c,m,k,nose,active,L!=R or b!=c)
                    lift_block(Q)
                    Q,l,r,L,R,j5,short = sweep_to(Q,k,w+1,nose,active,after,low,5,1)
                    require(L[0]>=2 and l==5,"remove height flag")
                    L = (L[0]-2,)+L[1:]
                    require((l,r,L,(R[0]-4,)+R[1:],j5)==(5,w+1,v5,u5,m+1),"first diagonal")
                    q5 = combine(q5,Q)
                    del Q
                    d5 = max(d5,short)
                    n5 += 1
                    bound = max(bound,err)
                    sectors += 1
                    clear_sweeps()
                    if sectors%20==0:print(mode,'sector',sectors,flush=True)
                Q,l,r,L,R,j4,short = sweep_to(q5,l,r,L,R,after[j5:],low[j5:],4,d5+n5-1)
                del q5
                require(L[0]>=4 and l==4,"second flag")
                L = (L[0]-4,)+L[1:]
                require((l,r,L,R,j4)==(4,w+1,u4,v4,m+2),"second diagonal")
                q4 = combine(q4,Q)
                del Q
                d4 = max(d4,short)
                n4 += 1
            j = j5+j4
            Q,l,r,L,R,j3,short = sweep_to(q4,l,r,L,R,after[j:],low[j:],3,d4+n4-1)
            del q4
            j += j3
            require((l,r)==(3,w+1) and j==3*m+6,"first pool")
            collect_short(pooled,Q,l,r,L,R,T,U)
            del Q
            gdepth = max(gdepth,short)
        clear_sweeps()
        Q,l,r,L,R,i,short = sweep_to(pooled,l,r,T,U,after[j:],low[j:],1,gdepth+len(pairs))
        del pooled
        require((l,r)==(1,w+1) and i==2*m+9,"second pool")
        collect_short(common,Q,l,r,L,R,(),())
        del Q
        scost = max(scost,short)
    clear_sweeps()
    offsets.cache_clear()
    reverse_indices.cache_clear()
    extension_codes.cache_clear()
    print(mode,'sectors done',sectors,flush=True)
    return common,1,w+1,i+j,bound,scost+len(groups)


def directed_sum(k,mode,data,weights):
    n = k+12
    w = n-int(mode!='D')
    m = w-k-4
    heads = defaultdict(list)
    cost = 0
    for p in ('D' if mode=='D' else 'VZ'):
        ops,seq = setup_sweep(k,p)
        fs = scalar_factors(ops,weights,p=="Z")
        tail = fs[m*(m+1)//2:]
        after = list(zip(seq,tail,strict=True))
        if p=='V':
            prev = after
        if p=='Z':
            require(all(o==q and np.array_equal(f,g) for (o,f),(q,g) in zip(after,prev,strict=True)),"same remainder")
        for h,g in it.combinations_with_replacement(range(4),2):
            I,J,steps,alpha,bound = top_geometry(9,p,ops,h,g)
            T = top_eval(data[0][h][I],data[0][g][J],steps,fs)
            del steps
            heads[h,g].append((alpha,T))
            cost = max(cost,bound)
    heads = {key:add_middle(parts) for key,parts in heads.items()}
    for a,M in heads.values():
        check_range(M,255)
    print(mode,'prefix',flush=True)
    left,err2 = second_stage(m,k+2,heads,(data[0],data[1],{g:np.empty((0,next(iter(row.values())).shape[0])) for g,row in data[2].items()}),after)
    cost += err2
    del heads,a,M,T,alpha,I,J
    offsets.cache_clear()
    clear_sweeps()
    print(mode,'middle',flush=True)
    after = after[2*m+3:]
    m += 2
    mid,err3 = third_stage(m,k,left,data,after)
    cost += err3
    del left
    offsets.cache_clear()
    reverse_indices.cache_clear()
    extension_codes.cache_clear()
    clear_sweeps()
    print(mode,'third',flush=True)
    after = after[2*m+3:]
    m += 2
    common,l,r,j,bound,scost = sweep_groups(k,mode,w,m,data,mid,after,cost)
    del mid
    for h in common:
        common[h] = common[h].astype(np.float64)/LIFT
    for op,f in after[j:]:
        length,_,keep,_,_ = op
        i = keep.index(length)
        require((l,r)==(i+1,length-i),"last sweep size")
        common,_,_,degree = push(common,op,(),(),f)
        bound += degree
        l,r = i+2,len(keep)-i-1
        if len(keep)<length:
            l,r = r,l
    U = recut(common,l,r,9)
    del common
    V = recut(flip_row(U),l+r-9,9,9)
    for h,v in U.items():
        v += V[h]
        v *= .5
    return U,bound+2,scost


def verify_expansions(n,raw,weights):
    k = n-12
    require(k==6,"four factors")
    require(np.finfo(np.float64).nmant==52 and np.finfo(np.float64).minexp==-1022,"binary64")
    np.seterr(over="raise",invalid="raise",under="raise",divide="raise")
    require(np.finfo(np.float32).nmant==23 and np.finfo(np.float32).minexp==-126,"binary32")
    crosscheck(n)
    X,Y = read_tables(n,raw)
    ca = exact_table(X)[1]
    cb = exact_table(Y)[1]
    print("conditions",ca,cb,flush=True)
    near = weights.copy()
    near[("q",)] *= 1-(1-RHO)**2
    U,cost,small = directed_sum(k,'D',inputs(k,X,'D',weights),near)
    U[0][padding(9),padding(11)] = 1.
    fs = scalar_factors(seam_plan(n),weights)
    B = exact_table(Y,True)[0]
    print("first end",list(map(str,ALPHA)),flush=True)
    F,G,de = seam_steps(U.copy(),9,11,n,fs,True)
    G,dt = three_cuts(G,k)
    comparison(B,G,k,cost+de+dt,ca,small,D_MARGIN,RHO,True)
    del G
    F,dt = three_cuts(F,k)
    comparison(B,F,k,cost+de+dt,ca,small,D_MARGIN,Fraction(1),True)
    del F
    U,V,de = seam_steps(U,9,11,n,fs)
    V,dt = three_cuts(V,k)
    print("stopped case",str(RHO),flush=True)
    comparison(B,V,k,cost+de+dt,ca,small,D_MARGIN,RHO)
    del V
    U,ds = three_cuts(U,k)
    print("centre words",sum(v.size for v in B.values()),flush=True)
    comparison(B,U,k,cost+de+ds,ca,small,D_MARGIN)
    del U,B
    clear_sweeps()
    V,cost,small = directed_sum(k,'U',inputs(k,Y,'U',weights),weights)
    V,ds = three_cuts(V,k)
    A = exact_table(X,True)[0]
    comparison(A,V,k,cost+ds,cb,small,U_MARGIN)


def check_weights(n, weights, bound):
    # Reconstruct each role independently on a 3-by-3 array of periods.
    expected = physical_counts(n)
    observed = inventory(n)
    require(tuple(observed) == tuple(expected), "incidence role census")
    sites, edges, faces = expected
    require(set(weights) == set(sites) | set(edges) | set(faces), "weight roles")
    require(all(type(v) is int and v > 0 for v in weights.values()), "positive weights")
    r = {k: Fraction(v, D) for k, v in weights.items()}

    def all_factors(counts):
        return prod(r[k] ** m for k, m in counts.items())

    require(bound > 0, "positive endpoint")
    require(all_factors(edges) >= GAMMA, "bond mean")
    # One exceptional triangular face per period has baseline weight 1/q, before the spanning-forest factor.
    q = r[("q",)]
    require(len(ALPHA)==4 and all(0<a<=1 for a in ALPHA),"apex constants")
    require(0<RHO<1 and 8*q<=RHO and 32*q*q<=RHO,"payment for the missing links")
    require((6*GAMMA)**4 <= Fraction(8,3)**9 and
            (12*GAMMA)**64 <= Fraction(8,3)**243,"loss on active cycles")
    require(BONUS * all_factors(faces) * GAMMA**4 >= q*RHO,"triangle product with two-link reward")
    # At a marked corner with one lost terminal edge, a second lift
    # compensates a factor of two. Other cases are treated in Section 2.
    z,c = r[("z",0)],r[("c",)]
    require(GAMMA*z*c<=2 and GAMMA*z*z*c<=1,"corner charges")
    require(1<SHORT<=LONG<=BETA and 2*q*BETA<=1,"hole links")
    for gain,indices in ((BETA,(0,1,1,0)),(LONG,(0,1,3,0)),
                         (SHORT,(2,2,1,0)),(BETA,(1,1,1,0,0,1)),
                         (WIDE_HOLE,(0,0,3,3)),(SLANT_HOLE,(0,1,2,3)),
                         (SHORT,(0,0,1,1,2,2)),(BETA,(1,1,1,1,1,1))):
        factors = sorted((r["z",i] for i in indices),reverse=True)
        require(0<factors[-1]<=factors[0]<=1 and gain*factors[0]<=2,"one lost crossing")
        require(gain*factors[0]*factors[1]<=1,"two lost crossings")
    require(GAMMA**ONE_HOLE<=BETA**9 and GAMMA**TWO_HOLE<=(BETA*(SHORT*LONG)**2)**3,
            "small hole savings")
    triple_gain = WIDE_HOLE**3*SLANT_HOLE**6*SHORT**3*BETA
    require(1<WIDE_HOLE<=SLANT_HOLE<=BETA and GAMMA**(2*TRI_HOLE)<=triple_gain**3,"triangle holes")
    K = 8
    require(1<K<n, "separation of the two ends")
    paired = [("up" if j%2 else "down",(j-1)//2) for j in range(1,K)]
    for j,k in enumerate(paired,1):
        require(r[("z",j)] * r[k] <= 1, "paired charge")
    for k in edges:
        if k[0] in ("q", "z"):
            require(r[k] <= 1, "crossing bond")
    for k in faces:
        if k[0] in ("up", "down") and k not in paired:
            require(r[k] <= 1, "other crossing triangle")
    return all_factors(sites), all_factors(edges)


N = 18
BONUS = Fraction("3")
ALPHA = tuple(map(Fraction,('4/5', '79/100', '87/100', '3/4')))
RHO = Fraction("37/50")
ONE_HOLE = 249
TWO_HOLE = 312
TRI_HOLE = 326
WIDE_HOLE = Fraction("2.01")
SLANT_HOLE = Fraction("2.32")
BETA = Fraction("4.38")
SHORT = Fraction("2.69")
LONG = Fraction("2.836")
GAMMA = Fraction("1.0546837")
D_MARGIN = Fraction(".00022")
U_MARGIN = Fraction(".00025")
BASE_BOUND = Fraction("5.26528517")
POWER = 22632
TARGET = "5.25909563"
WEIGHTS = {
    (('U',0,0,17),): 65936482521320,
    (('U',0,1,16),): 31260795145378,
    (('U',0,2,15),): 23914449779554,
    (('U',1,1,15),): 24798323908890,
    (('U',0,3,14),): 20155897442449,
    (('U',1,2,14),): 21301569552418,
    (('U',0,4,13),): 19530824155300,
    (('U',1,3,13),): 19238820284798,
    (('U',2,2,13),): 19534096524093,
    (('U',0,5,12),): 18938918800120,
    (('U',1,4,12),): 18342422327516,
    (('U',2,3,12),): 18425720455290,
    (('U',0,6,11),): 18638413316486,
    (('U',1,5,11),): 17896070512085,
    (('U',2,4,11),): 17863347498800,
    (('U',3,3,11),): 17884624086604,
    (('U',0,7,10),): 18511880525283,
    (('U',1,6,10),): 17769987253526,
    (('U',2,5,10),): 17590747809493,
    (('U',3,4,10),): 17550209748423,
    (('U',0,8,9),): 18463991276098,
    (('U',1,7,9),): 17682688621908,
    (('U',2,6,9),): 17558153924656,
    (('U',3,5,9),): 17411108145440,
    (('U',4,4,9),): 17302312935496,
    (('U',1,8,8),): 17658364179226,
    (('U',2,7,8),): 17530402515457,
    (('U',3,6,8),): 17434649229856,
    (('U',4,5,8),): 17183936876698,
    (('U',3,7,7),): 17434214991861,
    (('U',4,6,7),): 17231747753618,
    (('U',5,5,7),): 17093384044174,
    (('U',5,6,6),): 17135350623946,
    (('D',0,0,16),): 36502906199894,
    (('D',0,1,15),): 26456354084259,
    (('D',0,2,14),): 21638713322473,
    (('D',1,1,14),): 22489461361103,
    (('D',0,3,13),): 20048706549930,
    (('D',1,2,13),): 20230614481577,
    (('D',0,4,12),): 19329378093429,
    (('D',1,3,12),): 18747557202098,
    (('D',2,2,12),): 19035705578163,
    (('D',0,5,11),): 18965970343771,
    (('D',1,4,11),): 18102757762470,
    (('D',2,3,11),): 18161768336035,
    (('D',0,6,10),): 18320758910023,
    (('D',1,5,10),): 17769795485627,
    (('D',2,4,10),): 17710753090014,
    (('D',3,3,10),): 17662654421567,
    (('D',0,7,9),): 18240503880507,
    (('D',1,6,9),): 17393746116342,
    (('D',2,5,9),): 17480946967970,
    (('D',3,4,9),): 17373363490625,
    (('D',0,8,8),): 18218905064985,
    (('D',1,7,8),): 17336831615804,
    (('D',2,6,8),): 17230301233948,
    (('D',3,5,8),): 17233935629380,
    (('D',4,4,8),): 17119860555517,
    (('D',2,7,7),): 17211687195078,
    (('D',3,6,7),): 17031858281047,
    (('D',4,5,7),): 17002976376017,
    (('D',4,6,6),): 16833884427426,
    (('D',5,5,6),): 16908906235392,
    ('q',): 6863608477071,
    ('z',0): 32576818031571,
    ('z',1): 45644559637828,
    ('z',2): 60881247988985,
    (('U',0,0,17),('U',0,1,16)): 55567094250365,
    (('U',0,1,16),('U',0,1,16)): 46147223550680,
    ('z',3): 70489516226900,
    ('z',4): 82173740489993,
    (('U',0,1,16),('U',0,2,15)): 73789655574785,
    (('U',0,1,16),('U',1,1,15)): 66951724401887,
    (('U',0,2,15),('U',1,1,15)): 67979930627376,
    ('z',5): 93630964292819,
    ('z',6): 95236297355242,
    (('U',0,2,15),('U',0,3,14)): 89761963881927,
    (('U',0,2,15),('U',1,2,14)): 80713435829424,
    (('U',1,1,15),('U',1,2,14)): 82992892630982,
    (('U',0,3,14),('U',1,2,14)): 83808477193266,
    (('U',1,2,14),('U',1,2,14)): 81611788124829,
    ('z',7): 97647215701091,
    ('z',8): 100000000000000,
    (('U',0,3,14),('U',0,4,13)): 96146901957966,
    (('U',0,3,14),('U',1,3,13)): 91362159542547,
    (('U',1,2,14),('U',1,3,13)): 94083069989721,
    (('U',0,4,13),('U',1,3,13)): 93733023653049,
    (('U',1,2,14),('U',2,2,13)): 92122240727223,
    (('U',1,3,13),('U',2,2,13)): 92131868277058,
    ('z',9): 100000000000000,
    ('z',10): 100000000000000,
    (('U',0,4,13),('U',0,5,12)): 99292396995531,
    (('U',0,4,13),('U',1,4,12)): 98572086443759,
    (('U',1,3,13),('U',1,4,12)): 100955600443546,
    (('U',0,5,12),('U',1,4,12)): 99819684608391,
    (('U',1,3,13),('U',2,3,12)): 99376623095043,
    (('U',2,2,13),('U',2,3,12)): 99850329534842,
    (('U',1,4,12),('U',2,3,12)): 99465141655258,
    (('U',2,3,12),('U',2,3,12)): 98935701187795,
    ('z',11): 100000000000000,
    ('z',12): 100000000000000,
    (('U',0,5,12),('U',0,6,11)): 102192963284763,
    (('U',0,5,12),('U',1,5,11)): 103464981060773,
    (('U',1,4,12),('U',1,5,11)): 104813470310452,
    (('U',0,6,11),('U',1,5,11)): 104004692593915,
    (('U',1,4,12),('U',2,4,11)): 104288957362221,
    (('U',2,3,12),('U',2,4,11)): 105058947935366,
    (('U',1,5,11),('U',2,4,11)): 104163415863467,
    (('U',2,3,12),('U',3,3,11)): 104536790630877,
    (('U',2,4,11),('U',3,3,11)): 104372292915857,
    ('z',13): 100000000000000,
    ('z',14): 100000000000000,
    (('U',0,6,11),('U',0,7,10)): 104076747302569,
    (('U',0,6,11),('U',1,6,10)): 106539555035145,
    (('U',1,5,11),('U',1,6,10)): 107541378761470,
    (('U',0,7,10),('U',1,6,10)): 106730891512614,
    (('U',1,5,11),('U',2,5,10)): 107606883384711,
    (('U',2,4,11),('U',2,5,10)): 108309866486148,
    (('U',1,6,10),('U',2,5,10)): 107173391078284,
    (('U',2,4,11),('U',3,4,10)): 108078747268381,
    (('U',3,3,11),('U',3,4,10)): 108760521178593,
    (('U',2,5,10),('U',3,4,10)): 107924641141080,
    (('U',3,4,10),('U',3,4,10)): 108748647092322,
    ('z',15): 100000000000000,
    ('z',16): 100000000000000,
    (('U',0,7,10),('U',0,8,9)): 105080827641697,
    (('U',0,7,10),('U',1,7,9)): 108165891541896,
    (('U',1,6,10),('U',1,7,9)): 109067405446021,
    (('U',0,8,9),('U',1,7,9)): 108230410704526,
    (('U',1,6,10),('U',2,6,9)): 109299655286684,
    (('U',2,5,10),('U',2,6,9)): 110429457277065,
    (('U',1,7,9),('U',2,6,9)): 109041455281319,
    (('U',2,5,10),('U',3,5,9)): 110315747719245,
    (('U',3,4,10),('U',3,5,9)): 111372324448579,
    (('U',2,6,9),('U',3,5,9)): 110061577292875,
    (('U',3,4,10),('U',4,4,9)): 111578740181009,
    (('U',3,5,9),('U',4,4,9)): 111591364398607,
    (('U',0,8,9),('U',0,8,9)): 105395665386830,
    (('U',0,8,9),('U',1,8,8)): 108695672742437,
    (('U',1,7,9),('U',1,8,8)): 109765141858546,
    (('U',1,7,9),('U',2,7,8)): 110070926452147,
    (('U',2,6,9),('U',2,7,8)): 111441972434018,
    (('U',1,8,8),('U',2,7,8)): 109975566730621,
    (('U',2,6,9),('U',3,6,8)): 111335573550747,
    (('U',3,5,9),('U',3,6,8)): 113129413222683,
    (('U',2,7,8),('U',3,6,8)): 111230967196443,
    (('U',3,5,9),('U',4,5,8)): 113469678907787,
    (('U',4,4,9),('U',4,5,8)): 113987821703229,
    (('U',3,6,8),('U',4,5,8)): 113395117755103,
    (('U',4,5,8),('U',4,5,8)): 114118761950226,
    (('U',2,7,8),('U',2,7,8)): 111759358442169,
    (('U',2,7,8),('U',3,7,7)): 111645326934388,
    (('U',3,6,8),('U',3,7,7)): 113763346404692,
    (('U',3,6,8),('U',4,6,7)): 114092083493969,
    (('U',4,5,8),('U',4,6,7)): 115368109039649,
    (('U',3,7,7),('U',4,6,7)): 114108221536719,
    (('U',4,5,8),('U',5,5,7)): 115523213984007,
    (('U',4,6,7),('U',5,5,7)): 115520264653036,
    (('U',4,6,7),('U',4,6,7)): 115696661882719,
    (('U',4,6,7),('U',5,6,6)): 115818075581495,
    (('U',5,5,7),('U',5,6,6)): 116585358281310,
    (('U',5,6,6),('U',5,6,6)): 116565818267291,
    (('D',0,0,16),('D',0,1,15)): 66788096902604,
    (('D',0,1,15),('D',0,1,15)): 60601324837044,
    (('D',0,1,15),('D',0,2,14)): 83846475746595,
    (('D',0,1,15),('D',1,1,14)): 77679053368494,
    (('D',0,2,14),('D',1,1,14)): 78000854327244,
    (('D',0,2,14),('D',0,3,13)): 95342868722847,
    (('D',0,2,14),('D',1,2,13)): 89176552226420,
    (('D',1,1,14),('D',1,2,13)): 90551862734424,
    (('D',0,3,13),('D',1,2,13)): 90293621855348,
    (('D',1,2,13),('D',1,2,13)): 88893333528518,
    (('D',0,3,13),('D',0,4,12)): 99276694636504,
    (('D',0,3,13),('D',1,3,12)): 97309317232124,
    (('D',1,2,13),('D',1,3,12)): 99747154632288,
    (('D',0,4,12),('D',1,3,12)): 97667327585217,
    (('D',1,2,13),('D',2,2,12)): 98006917351021,
    (('D',1,3,12),('D',2,2,12)): 97356089204908,
    (('D',0,4,12),('D',0,5,11)): 102352555627810,
    (('D',0,4,12),('D',1,4,11)): 102430038928932,
    (('D',1,3,12),('D',1,4,11)): 104541485863989,
    (('D',0,5,11),('D',1,4,11)): 102364131010437,
    (('D',1,3,12),('D',2,3,11)): 103388510237441,
    (('D',2,2,12),('D',2,3,11)): 104391031358139,
    (('D',1,4,11),('D',2,3,11)): 102719637461609,
    (('D',2,3,11),('D',2,3,11)): 103149653841299,
    (('D',0,5,11),('D',0,6,10)): 104971782354740,
    (('D',0,5,11),('D',1,5,10)): 105751562404897,
    (('D',1,4,11),('D',1,5,10)): 107605089230083,
    (('D',0,6,10),('D',1,5,10)): 105349339402668,
    (('D',1,4,11),('D',2,4,10)): 106629857618773,
    (('D',2,3,11),('D',2,4,10)): 107972155506968,
    (('D',1,5,10),('D',2,4,10)): 106352745357575,
    (('D',2,3,11),('D',3,3,10)): 107825828958673,
    (('D',2,4,10),('D',3,3,10)): 107155892256516,
    (('D',0,6,10),('D',0,7,9)): 106267153585011,
    (('D',0,6,10),('D',1,6,9)): 107853040126067,
    (('D',1,5,10),('D',1,6,9)): 109515250706523,
    (('D',0,7,9),('D',1,6,9)): 107313634630734,
    (('D',1,5,10),('D',2,5,9)): 108772250601122,
    (('D',2,4,10),('D',2,5,9)): 110561008161200,
    (('D',1,6,9),('D',2,5,9)): 108297933410063,
    (('D',2,4,10),('D',3,4,9)): 110089979639137,
    (('D',3,3,10),('D',3,4,9)): 110724204015130,
    (('D',2,5,9),('D',3,4,9)): 109988547471919,
    (('D',3,4,9),('D',3,4,9)): 110378269482529,
    (('D',0,7,9),('D',0,8,8)): 106857360005615,
    (('D',0,7,9),('D',1,7,8)): 108534769319100,
    (('D',1,6,9),('D',1,7,8)): 110517320781359,
    (('D',0,8,8),('D',1,7,8)): 108341405640139,
    (('D',1,6,9),('D',2,6,8)): 110021183515444,
    (('D',2,5,9),('D',2,6,8)): 111702183833887,
    (('D',1,7,8),('D',2,6,8)): 109597778378885,
    (('D',2,5,9),('D',3,5,8)): 111413686301099,
    (('D',3,4,9),('D',3,5,8)): 112791670369121,
    (('D',2,6,8),('D',3,5,8)): 111203621450157,
    (('D',3,4,9),('D',4,4,8)): 112454435614573,
    (('D',3,5,8),('D',4,4,8)): 112779247133307,
    (('D',1,7,8),('D',1,7,8)): 110830351229844,
    (('D',1,7,8),('D',2,7,7)): 110162701924107,
    (('D',2,6,8),('D',2,7,7)): 112285055566825,
    (('D',2,6,8),('D',3,6,7)): 112195745115853,
    (('D',3,5,8),('D',3,6,7)): 113532751407376,
    (('D',2,7,7),('D',3,6,7)): 112009886061392,
    (('D',3,5,8),('D',4,5,7)): 113534970539071,
    (('D',4,4,8),('D',4,5,7)): 114342358612962,
    (('D',3,6,7),('D',4,5,7)): 113599269908958,
    (('D',4,5,7),('D',4,5,7)): 114833647036071,
    (('D',3,6,7),('D',3,6,7)): 113808024177023,
    (('D',3,6,7),('D',4,6,6)): 114026982535898,
    (('D',4,5,7),('D',4,6,6)): 114696158993296,
    (('D',4,5,7),('D',5,5,6)): 115086002889813,
    (('D',4,6,6),('D',5,5,6)): 115324164111111,
    (('D',5,5,6),('D',5,5,6)): 115165172369960,
    ('c',): 582101995037513,
    ('down',0): 164254188774332,
    ('up',0): 219084159850498,
    (('U',0,0,17),('U',0,1,16),('U',0,1,16)): 212228484118900,
    ('down',1): 121693377231836,
    ('up',1): 141865067818177,
    (('U',0,1,16),('U',0,1,16),('U',1,1,15)): 161434413530238,
    (('U',0,1,16),('U',0,2,15),('U',1,1,15)): 148162759103495,
    ('down',2): 105001982203262,
    ('up',2): 106802275032926,
    (('U',0,2,15),('U',1,1,15),('U',1,2,14)): 126434673626182,
    (('U',0,2,15),('U',0,3,14),('U',1,2,14)): 120188539032549,
    (('U',1,1,15),('U',1,2,14),('U',1,2,14)): 123301796218371,
    ('down',3): 100000000000000,
    ('up',3): 102409474025464,
    (('U',0,3,14),('U',1,2,14),('U',1,3,13)): 109851162198120,
    (('U',0,3,14),('U',0,4,13),('U',1,3,13)): 107235937385195,
    (('U',1,2,14),('U',1,2,14),('U',2,2,13)): 110536916268577,
    (('U',1,2,14),('U',1,3,13),('U',2,2,13)): 109191062668547,
    ('down',4): 100000000000000,
    ('up',4): 100000000000000,
    (('U',0,4,13),('U',1,3,13),('U',1,4,12)): 100727426610289,
    (('U',0,4,13),('U',0,5,12),('U',1,4,12)): 100524475552651,
    (('U',1,3,13),('U',2,2,13),('U',2,3,12)): 101375846681608,
    (('U',1,3,13),('U',1,4,12),('U',2,3,12)): 100848011521771,
    (('U',2,2,13),('U',2,3,12),('U',2,3,12)): 101683871866486,
    ('down',5): 100000000000000,
    ('up',5): 100000000000000,
    (('U',0,5,12),('U',1,4,12),('U',1,5,11)): 95800368223090,
    (('U',0,5,12),('U',0,6,11),('U',1,5,11)): 96292530981655,
    (('U',1,4,12),('U',2,3,12),('U',2,4,11)): 95714885871377,
    (('U',1,4,12),('U',1,5,11),('U',2,4,11)): 96452649256011,
    (('U',2,3,12),('U',2,3,12),('U',3,3,11)): 96036697586586,
    (('U',2,3,12),('U',2,4,11),('U',3,3,11)): 96715247105017,
    ('down',6): 100000000000000,
    ('up',6): 100000000000000,
    (('U',0,6,11),('U',1,5,11),('U',1,6,10)): 92752017566182,
    (('U',0,6,11),('U',0,7,10),('U',1,6,10)): 93754107345834,
    (('U',1,5,11),('U',2,4,11),('U',2,5,10)): 92254967223658,
    (('U',1,5,11),('U',1,6,10),('U',2,5,10)): 93540746554328,
    (('U',2,4,11),('U',3,3,11),('U',3,4,10)): 91737730346675,
    (('U',2,4,11),('U',2,5,10),('U',3,4,10)): 93680099785021,
    (('U',3,3,11),('U',3,4,10),('U',3,4,10)): 92959293710704,
    ('down',7): 100000000000000,
    ('up',7): 100000000000000,
    (('U',0,7,10),('U',1,6,10),('U',1,7,9)): 91111131329856,
    (('U',0,7,10),('U',0,8,9),('U',1,7,9)): 92418018537911,
    (('U',1,6,10),('U',2,5,10),('U',2,6,9)): 90330307263732,
    (('U',1,6,10),('U',1,7,9),('U',2,6,9)): 91921566427996,
    (('U',2,5,10),('U',3,4,10),('U',3,5,9)): 89606190912550,
    (('U',2,5,10),('U',2,6,9),('U',3,5,9)): 91918951684355,
    (('U',3,4,10),('U',3,4,10),('U',4,4,9)): 88600639931110,
    (('U',3,4,10),('U',3,5,9),('U',4,4,9)): 91109463193132,
    ('up',8): 100000000000000,
    (('U',0,8,9),('U',1,7,9),('U',1,8,8)): 90367743206211,
    (('U',0,8,9),('U',0,8,9),('U',1,8,8)): 92000592513996,
    (('U',1,7,9),('U',2,6,9),('U',2,7,8)): 89375065998008,
    (('U',1,7,9),('U',1,8,8),('U',2,7,8)): 91185437480249,
    (('U',2,6,9),('U',3,5,9),('U',3,6,8)): 88201038546347,
    (('U',2,6,9),('U',2,7,8),('U',3,6,8)): 90970167882377,
    (('U',3,5,9),('U',4,4,9),('U',4,5,8)): 86775133531206,
    (('U',3,5,9),('U',3,6,8),('U',4,5,8)): 89645189774383,
    (('U',4,4,9),('U',4,5,8),('U',4,5,8)): 89756031893408,
    (('U',1,8,8),('U',2,7,8),('U',2,7,8)): 89076767422486,
    (('U',2,7,8),('U',3,6,8),('U',3,7,7)): 87668511801039,
    (('U',2,7,8),('U',2,7,8),('U',3,7,7)): 90672864975104,
    (('U',3,6,8),('U',4,5,8),('U',4,6,7)): 85761565437513,
    (('U',3,6,8),('U',3,7,7),('U',4,6,7)): 89082352007016,
    (('U',4,5,8),('U',4,5,8),('U',5,5,7)): 85506311317176,
    (('U',4,5,8),('U',4,6,7),('U',5,5,7)): 88636574898882,
    (('U',3,7,7),('U',4,6,7),('U',4,6,7)): 85503981212326,
    (('U',4,6,7),('U',5,5,7),('U',5,6,6)): 84753794526606,
    (('U',4,6,7),('U',4,6,7),('U',5,6,6)): 88374125778646,
    (('U',5,5,7),('U',5,6,6),('U',5,6,6)): 87836725103890,
    (('U',5,6,6),('U',5,6,6),('U',5,6,6)): 84245415121790,
    (('D',0,0,16),('D',0,1,15),('D',0,1,15)): 164329180615593,
    (('D',0,1,15),('D',0,1,15),('D',1,1,14)): 136003747617051,
    (('D',0,1,15),('D',0,2,14),('D',1,1,14)): 128309857437275,
    (('D',0,2,14),('D',1,1,14),('D',1,2,13)): 114688013268411,
    (('D',0,2,14),('D',0,3,13),('D',1,2,13)): 110441264643968,
    (('D',1,1,14),('D',1,2,13),('D',1,2,13)): 112060976832112,
    (('D',0,3,13),('D',1,2,13),('D',1,3,12)): 103479348848046,
    (('D',0,3,13),('D',0,4,12),('D',1,3,12)): 102011932856156,
    (('D',1,2,13),('D',1,2,13),('D',2,2,12)): 104001531128053,
    (('D',1,2,13),('D',1,3,12),('D',2,2,12)): 102163476920206,
    (('D',0,4,12),('D',1,3,12),('D',1,4,11)): 97826923567664,
    (('D',0,4,12),('D',0,5,11),('D',1,4,11)): 97383617828427,
    (('D',1,3,12),('D',2,2,12),('D',2,3,11)): 97444405002737,
    (('D',1,3,12),('D',1,4,11),('D',2,3,11)): 96893831572156,
    (('D',2,2,12),('D',2,3,11),('D',2,3,11)): 96284928328699,
    (('D',0,5,11),('D',1,4,11),('D',1,5,10)): 94217336125238,
    (('D',0,5,11),('D',0,6,10),('D',1,5,10)): 94336200893179,
    (('D',1,4,11),('D',2,3,11),('D',2,4,10)): 94176759891925,
    (('D',1,4,11),('D',1,5,10),('D',2,4,10)): 93776644262843,
    (('D',2,3,11),('D',2,3,11),('D',3,3,10)): 93294329991107,
    (('D',2,3,11),('D',2,4,10),('D',3,3,10)): 93174457190037,
    (('D',0,6,10),('D',1,5,10),('D',1,6,9)): 92448947866404,
    (('D',0,6,10),('D',0,7,9),('D',1,6,9)): 92750750575660,
    (('D',1,5,10),('D',2,4,10),('D',2,5,9)): 91535229667958,
    (('D',1,5,10),('D',1,6,9),('D',2,5,9)): 92010946507292,
    (('D',2,4,10),('D',3,3,10),('D',3,4,9)): 90948272382130,
    (('D',2,4,10),('D',2,5,9),('D',3,4,9)): 90749387554374,
    (('D',3,3,10),('D',3,4,9),('D',3,4,9)): 90856355806288,
    (('D',0,7,9),('D',1,6,9),('D',1,7,8)): 91510126125980,
    (('D',0,7,9),('D',0,8,8),('D',1,7,8)): 92040160974501,
    (('D',1,6,9),('D',2,5,9),('D',2,6,8)): 90558621103026,
    (('D',1,6,9),('D',1,7,8),('D',2,6,8)): 91084199747321,
    (('D',2,5,9),('D',3,4,9),('D',3,5,8)): 89136159650122,
    (('D',2,5,9),('D',2,6,8),('D',3,5,8)): 89934866530165,
    (('D',3,4,9),('D',3,4,9),('D',4,4,8)): 89413703726979,
    (('D',3,4,9),('D',3,5,8),('D',4,4,8)): 89187476802180,
    (('D',0,8,8),('D',1,7,8),('D',1,7,8)): 91219685874514,
    (('D',1,7,8),('D',2,6,8),('D',2,7,7)): 90076798856709,
    (('D',1,7,8),('D',1,7,8),('D',2,7,7)): 90797223684458,
    (('D',2,6,8),('D',3,5,8),('D',3,6,7)): 88523201069338,
    (('D',2,6,8),('D',2,7,7),('D',3,6,7)): 89446044456901,
    (('D',3,5,8),('D',4,4,8),('D',4,5,7)): 87703434402510,
    (('D',3,5,8),('D',3,6,7),('D',4,5,7)): 88633657366686,
    (('D',4,4,8),('D',4,5,7),('D',4,5,7)): 87686988076461,
    (('D',2,7,7),('D',3,6,7),('D',3,6,7)): 88318618526257,
    (('D',3,6,7),('D',4,5,7),('D',4,6,6)): 87419723575355,
    (('D',3,6,7),('D',3,6,7),('D',4,6,6)): 88410853460198,
    (('D',4,5,7),('D',4,5,7),('D',5,5,6)): 86431472542577,
    (('D',4,5,7),('D',4,6,6),('D',5,5,6)): 87448431046837,
    (('D',4,6,6),('D',5,5,6),('D',5,5,6)): 86306277250605,
    (('D',5,5,6),('D',5,5,6),('D',5,5,6)): 87444450790480,
}

import base64
import lzma
packed = """
{Wp48S^xk9=GL@E0stWa761SMbT8$j;T5g#{#^hC15LS~sm>srxzh%WkwoYCR^OcOUQqwg<cZ)J3nm0p6g!@2Hl}~P?d49>U>!0n7UfNO<}<0TwUo(ce@b@yp39_+l*|Hsu#(RHDpJr~bZPx_;b&W>BKq*b_Z&R-ZlvS=RkMhB&R&D0(Bl!YIQ<gbdr;}tq4nMVprjwn1O0th-kukQBFRjojoC5)2!G9Rd6D<6(e6{QSSo!0WLzE+fl7(ph|#uo1kn))hzZWOeHo@1s|j^x@y&p5#~t?rf1jTutZ4#UE-E*y372l_YX`(Ss?)f>7WpX&owy?0Re}6R$%h5_F+CTxGG2*MtBVUgt-NvekVvx1`ziZO7qG{CZ>QNt5mx20!U*^9&$)}HO^%ZwIlt9;gKAsC>M?b=7<*80uwvfy85Ngd)ZBx+GHV1LZxyY<XcuX;P}l&EEZn0+uIh2XUlCM=@LaCX#VLd2<*!L^vWYd3RpzsI1I(-^#R|tki}{4gqhpdK^d6)Oi_Y#3|7BinLkMOj&JdOHt`%`$@gKJiaI$({Hu?GUv=$Wh_pKHLuC_95(s{WosD>5-Ky9d{Ik9yu>xD9>e|n78O<7<{7a0(U1qLg%XcBES#;RG!TL@9nf&KCmy^92G3d`f!fi?0>Djza8Pv&qxdEHlaPlUriUAcbxyN&fF!XDco3)hd>va9c>z-x!QI4xABGKo$e6#rRAuuI||
2P;{O>}K&+rvuMCV@+-rVrL%Z53V5&8bt0j%@QU<(V~e{U=^xp=9q%1eQ8D~a^&3H*W$@)zlrun?-W(Q)+i`izmRxA8U`{os3PRz!!VZRyn1sNITj(Wz;BV28qGda4`X_vr4D>rc#8Z)Df2)G>;OK|i8EWf+Nk&8JIF^b(rtQd-2GISnD^kT>$&9{qh;@_zUY3e7ynQ$x*G%;_Bcw6xW%~XYC}R@nA0A>v1P(ps^jJ&rnyjM2c~I#ME~>xE+Lk54&lI9Y*o=(FCpC&?UxemSc^R9jFUPxaFmj`wpEEq!)2n6Je`JfDl|bbKuv7gIy2Gi=i@hp4E(vUAQ&;ElBavbRz($=m*`pcuLY{GAS)IT<?k%CBFvIWu!RfJfqeS;%Z;WPv^r0ii@~yg`)XJv$5XV8wA35YDB3G8LS6|BbM-iu)*|kYr9Pv8h`bfZ(JW`zI3syL;HL{${EPrKnOI2gG7`OKp@H%{3v|mlI{6)vIgfQ}l;MG1lAE@m_W>+tK7>@^OA)7-pZil}y7-#t?tTA}v=%cD`TuUz;Q+l1TYi{qv3{kkT~JU`8JajfY9a(a2j0|%<3c0t7L3&Wv(3Ps`dIOR?a8&-UUf-IDw#)9m}xtT;zes{u@*fHSpSC|Cc1w16<iaaRwBYN&!HLabdMc%nG0Ds3_>Rw#`437<%udnfAPS|i{>_!OnkHes+Wm}h%&apBbd6fzu{9!I;cK-5AA+v
YZeNlqL7Oc`z#$X?r8$Qh>=r&E{?`Zu9KF>WkCz6bx2Q}v_Awlg4`PbL18jfyhu%S9?k!Fj2m^83*vActgsRBsEtUJB4EyiqfxRl8-U8mdDH_TB8@W3LHeub9ea(ZxF+?N*29UFbz<wfuY#CITV~ep@(!~y4FtzA7C);SyVfI=XV1+qox;|-c`X*vM=ASNDSe+ReWRvyp6agjVi{81(QDk#4#`kwL+NC=eXcxvQv1xBhFI6DEn*ip*^-B<<6A?83&viz<ax*b>^m?HqdGq>@6<Rba)vTgKvEsn`W(;bDY1|8>txyc&UI%@?{=y5B7m(T4R_emg71f5_BzM<`_iKQk0HAsX7H;upyi&HYD~E&u=qx`%Q~=N&8bZ!pXo6Z<sUTg+cuXrQ`+;<U)h+?T8MI}0B@xt7m8wVa<S+Q)S<f_*;pfVZ3tU4idg_TYgoj!8OBkT<#1bREjiVRx`zzq(#*Oiqs<RNDDUEu%A~d!3ScG+s<(y3ontu2C~jWJ<PVwcZKGMzho7DER5lyZ1xUjtZV`9IZj{l|zVv49&VPvg7{BWAGyk!<pQm7jc<jBS4_J3hdb^4etLjI|74WV->Ld~XSxv5ooqPi<4}|784E2XI+4y+T!gO|85<|+jRjh=BkfyKVgQ}*u`>*3lyc{L^&czFVJBac-DIMZt46m=1r7;gHxO8#0uN{ES0J{_1>u2{H_1i#&*=qB#R495dMlXWF
X~e2^2OsMwq01?h(gWVq-NtoJRUv>O`xSC*{<Y6sraaq1Z2CDntQPj2!9JL4AG!#Jby&CawdmppK_`p0bp_YymivX1TFVN+BsRb~mjTaQOH9$qgc@YcoQ9bFY{?6LM#!I(!r71^)%|#>;!2{Udn!VEPe0JpVhtmR4%X^G(OTv2uZx>JBAEh9zsM_=Y`rqzou580fp8%k2$)HK4ZGONKtxDW4D|}O>Gv>kwvVe7YFBY3Awy5SGWm4KdJi)v+~m<v_@^BcJpVl;&vVw>!Q`T`e?YXbG8Q>wmGm7G(w`!^KjN*a|293|3}KJZ4GeScqh_FwB?}_nT&{s=wbk37Lp^2+&bCsWUjw{G6#5g}^GrP)vH#%@I-IxFQ?liipY({v!uMAp=^YInlj^EioiXgD{_q+}c4?)idE(`giG!2?vx0utRL{f*fUpx|+Q~;#MlHNhs!Q3?(NkeW?-9HZ7;5b(`0IcTmjV2q-+DJt1)SYag%Q!>hHq1Er73<?$^xL-2-X`AqMK<%tILK|DwS!ceiNCkHO5Acn3;YR_1Q^GC}z0VrTrGx5T)yJGVgB-G-b2LM34b5)OVO);jVV6c8!zOLkCtk&{+GP1aabrpyLWL)(qu{4m*}QIW1(HOtClsUp*28bOt}}zZE%nm`C<6D-4MW<bBS5NdgJTvr7w`39(|2B{7hL;3x6eGquTG1%-8EO8);hT0fi<S?R&?p)X(A%w{`M
`BB%x%0!^bT0_!c^&<*!?M<wofks^1;pxv}n*Tg&jV3E@Ek~1=+M9h&FYt*oiEmtm7A3Qi3<ubdh}UXi;||`yE^Alz8}ApKZ~eZI05lJ7>3>}{U?-|T*6W&9I7;8ufI>{n1JZ6|7&4|L>8I4y@B}jD&)<;wqxjH3fEDk!vI=~PWJatXAt2hhk8+ns&+re3hH78Z){K`}Mu+k9=|x^;Np2B?poi$mLBD#r_cnCJC<R94j<ohi1VUxn3(V<7NX8G%$`C`pEm_uMwoi^XpJYDj#vNcZ4DV2_oAIDI4nfIZ(h@N%FF!ZlQz4<IAZd*P!7(;KT%GTS#$HFkWE9~8bt*P~TuB-I<}!+<k>d~tM<!$mTVN2Gw<^O@U4x0O8zg3qnV{ttwFFm`Ia}NmrkcjId<Lavb;A4Yyc?0!CPn6*`a0Y94&5o_J^OC<&LPoRXyPWsuk6>>GzD2b(1BVC*SQdcGnkcDdXJzKNPVQUCun*t27>R|Q7eC7r@*;#^t4H~rV9oR*RE(n5Wd<z4+VYQ*D;4bO!yg*L}F?+Cj0NRIOFPMF{@J<hB}Abrh{dPuO^>XwG}lKCTe+FHo`aCN(8$S-mHJAEF|YzIf8;3xGL}|Cy6abdL-WmxZ~6pg+$CzfBV)a+IsCrZ3>ImG6h|=B8$b!c7gV*Hg{Pds^I(W3sd{>W9T#2(&+nH2Bs|A9&%KfdVd$IJW0ln-R}NCh?Q?^R4R+I
$g03*?@5Iq6CtDrKwo^~z;Lan;@eiRGD&t}U&z>Em9}`sG&m|{s3pMhZm>Q_SG9Xk4?##eyMy&1knx2Y2TmLg7$;h=A%pyxPYsw!=6}kgKlkreWVW<04O^4rvmWDNpPw2xvVrx#uoHe+@w~(sb6{MDEcN(;Ez%Sbrry9<4zz*7#+-N<nS@dtUTNhl*KR$0<1^uexNpw!6`WlK(9<t_P-xJMp*%hY6(Wq(sW+Q650C2Ua<%JmqBxfn#24Nh8lXYxY@2oO%wtDMd`$E&__^lOAp`I05ikT4tJlAwOhVgMn9+bCrwOx`;v))^Ysip>i8*T@*zZ%g4oyiS2!AV7-R^c1lv>z>IRy51FbNU<pu@sbwamym3jLkx0~Ia6C{`wG1S_V=RC(PIb_9#hX<Gn&d@6D-=jW1g+VCz$+gr@XM`mn8n-q?$>I-?7^=%Mkm@W~#7*2I;QCe%Hh$F{uuyBP{qm_$bfe{L4A0-M~xvB5#U0VsX%JNC;fH(Ne&b7JUAp3c3#8)WT(93gXKi8At$#aHQjL16B)g=@#d6fACQw7Nk)8a8&+~M3V%RNa_?S}{MHM5xeocX@rNXV)F7-NihqEH<CoFUI@;_s~Xp|=)1cn?`qZCyKzSBaljf(17jT7y&Vav)pG^8KkRNN+NbtMiNS-Pq@a=-L}%W<dO2ivTdJzEOZ9mqk<+cuDBNv`NbiC@SQ=QopiF=P96PY<{g-GiP-h
L?Pr76(id8iZNmpoei}7*1-Dmmi6v1#_)4{UwuvdgT`M=aM|D|GE+cYT{LuZ2}1Y`RjN(qo>)yQXI3#Z&WJzn867eiT3k^pXi+=uOLtJ)ZLf;)ZedzUgG_yP#fyS;9Dd_aVDK0)m?U%ZffrUrWSG%%8$Z_Z@WlV5R#M<Dc_e054I!To&Heo?MeZj)->mG+wjL~2-EjAhc{+gqy=*jer2weGQ5or{y#*fCmOuvG?5yIT!pyWF_jUeG^L(y#6&m-r3uCmD42q1X>diS^Z?kaEWxhv|1V9@16d2|3=eG5}X9CcOipF#-N)2ks&{6B*_ZBjBae>z6he!pqAy{r&mB*s%r)6r+6fl4eT>D>|mm+T%Uo@kLCnF+)BR)e<Zn*J#;~lJ?z$Kfp`HD>3-it_6=DK_iL@6h_VT@N|&6F$)wIr*@U+7_<-{XvT_-<vQKbj&f>&NEsus+w0Up$Ch<;<#{U+>R@ZF<CMM>AudTNftIZ$&=_e3s(XXkk?a7UJvaK|y7jmT#tXwSbh7SKMy43|4TyWMW!)i<cZ*FHRsF=6LK)jnG32jM7b<S7=HU3o*KdcS#1Y!2#4n5KJ{6-jW6x`9^Wv@Tw^AKBjfEbT8`lL0IfEtucOj=(j(YV563!z#G@uD!kH%Rl!XogI4FcngSV~*m<nJnJ4u<NJko`^1P7ur5%DYoeunz7mt%(a8?;yYM<D?U{<iIYM7sN;V2`gs#W;-
6{j!_DjSQM4WcK^pEzmq5Sj?wc)s`%w2k#(;+hEHo7h~+cu>*09-YqhbNqD_xv({I^Q=@`r$o#`o5CBMD#;GD((uc_U`5VOVRQ$1!?6JEboJ3Go@##2Vma*+%BZdfM`58&?5`vJY+4L$5cNfkb-ysL8>m<mXbR`0sTeUY2RT#O$8@MC8mfQw^|@NWuvKJ)w16PE+?W<Oo&@U!?GkgK(MMILkP}Q!#g6SgtXMRh4_d<O!xDPpw)aDWG)5FmAr4Pf0d?(Q<w1@JjB4%wx~siK+->43^DK|U(koH57wAvw0QW&up9-ZffT&p~9WSehH0QLDK?ttm1YiR=<(n)KDPM*?;Z-r7YkrZb>eg`CsHOghS{1J$I6m{tAmTLT{A@UxAOTwadPUT<c|1EZu3%p5Osk=bJ%E0S0?J!!p9-)^4UUd~kw-Gih~#pxBz}0fDWQ3WCh4*>0Yk0k>x=3ymrS3^Pj?}%@`d-yqBB^q@H)g*Lzt&Y?_FJrC2()@-v0Rk`*L=-kb2(7IU3VLB{u+-q$H-`Q9`<uX~2MRgI>Rta~uulI+LVufkG8v4H#>2iwLEMOxR*?I`jRM#f);^bkCa;gtIXmh!!CVY3rmVOC09l5Ec-YJ;jWU$h{nw0`dNsP>kLD)`c}q0xr^bFL*X0K<(7j-RO_(j#CgkovkGdpfgoI8st`>ck<6)P$5~6e%AX0qPC)Bd_dPZa;6l5C-Dwz@h9kD
0^gMzkDoujc>}UE0upZVp|~2(o*Y%bsDGE*gRXsIN@axiT5+8Z<(svVpDcd%ODu3>=7c*S)^^l;vqQ_=yip>PSh2^Ak{M+mk4ps$3&c~ENu#;AG+){X7-oZ#9SohaXr2^>n*rEZp<W?qJIA2>lv`MUf-%E{q{unYxL$mcHA+Rpn~wlt+=gl2M-emNj+Jy6KMD&4Mbha{eYrC?z%mH;QQZpMWHdpC<`kLmwq40}5kFAm43Fr^R|7c(FGJZF#DMAg{H^`k2XuSjvh6lPi8eBVRt7RfxE+kqrgkO_w!_{AEKpd}LnH+wsn0K(%?!!)83$wP=--d=Drh>fbz+c{DThlibDn7Gy&vpnQ8y!;WYA@jE(p$-C-Lq}-_M`ZKe~^9*;-;9<7?XAf$L_(dC>W|k1Nc@^waR2p$<h!{zj<V+BA;wYCPq)ff@i7lG~H*0I<~he%)j}tpp?uKRSxAnu1X%InBkZk_S_LS2bO);za*pUs2T<NJ#<R+{D}$KfV210OBO6V*?7o=22L><@Wgk<w^=u?UQy7kV_x}i6vpxZI&+fI0^VMv1CYT7*}XB*g*j^BmOcOaCgNBHF{#We4`AffD#-6*Zey)?MpWyKDM|>J_EkYiP=CutP#OlSMyZrSeOEk$8S63ykT3vch>ur@C!IySlFnhOE=pGZY*1)l1lvc6C_AwOgPhesSq0S@Pqb?O2df_iVPCywCgo8PKlPbSO3}d
#GqX53*=K(T>sWFm0`$$=3F1E2|%{j#qjsAQL#i!JT_H>1UXHZ;ETI5fS`=p%S!V$cQu7uw|olsqWuOFJM1R3(n(8w8Jll(7Yb9l?KWl!Sy;sxb!pqDlB=)}92avte(|)jb0<5-##22Dm7jOh0Oj{~eerc~@21s)qV!CIssgMWN)cJ{ksjPl*!XzTteR_JEb*Ps_I!%kQDgNK8RxKYiuQNFBQhx2SEFaxe#-3=me3TefCZqMxx7^zsqs7+5?|`R%1ZH@h+fhB5K+HxeW^3-2yQYEf?Kw;NHu$lRSnYVpgMry%NLfQZO-=Cwr7(BEt#z%7iL3n7CF&1N;7|v;HtI!qp`S?T3b797plw2$Y$NV<?)hqYuaS`m8>#=R7F4bzvylUPwuMs9whFDyP4hUm0-p@fkwvut0JB)peAS?fc<Zw{&+J_sUTE<8jVC{3X_7K^l<-k(DS+_x8@SP5i_pPFq=aFay+1q;&@+C04n-p(I7Of;$i`!<}N9d7mY8PR}gKX4$<tSWyF<ne6=6uQ4x*UNR}PD@Ote9dye}NXyuU21}!L*6S|b*FEmWlvcI-J56WY5;mZV+51T=PgOL;hTji>8V;P@DEX##l0T*8NDvlalpYt7(T(HtrfiW^iUo8RVfbvChbPoxw8PEC@Ke^*F4#Ur)#LtZKqQrCGz8~cWZsUeyYuVdXhXxW3rdLAR@&`&?T1nBtUbuR=D{a{D1L(s@
>p5UwoA<%uCRTV2){&x6-0b!7Y<e~i))@|(hvhrZVIAV*^cQbNNMz|jH~BFJ`?xYL@t-j=0Cs}Zjulk9EGWHe=+`Qn#`M^06q#<iOh!{U3+k_68W$jQ?)U#(M*_=5s6&G}=bMUP>C|CT1SkydGa}P1rXFE|jN~2b7H^e{N1_tWamC2{He2~q{s~Y574u6ZR}GX_C{%Y)=YqbG33|t-Qw0w@7*9XcJ@)1<v$W<*-nj~1vgA~~dZq`(Zsu^Z(Vj0rvi6jhl8A-#YX4Bij~mSD6xXxQj&0!Oz+M!*(8+;{;=qerHw8;n*B(1w_37>!*5l~i5vrCA=qQXmWLt5dp5;mlbrOwQ`xWkA65Q~?re1#w5?7EJS;E6CHjOh(Y9}VT!0W-AJ(OwI`Igifqq*TN*MEe$p+tOD^^c4Y3wJ<e%X_}u>KFpkC7VkYrQfJZ-6Z~|U#A1YvM0(a?IaF@e*X_e&;iebJTu;(C}zCj@S+Tv?T(?rw?d3v@Q}p{psN#?%k3Up;0jX!a4Z{c7VMEmXgITDYxLL^<E4+$c3$L^E-)}k2`6xjy1s306eVRE4ro2>-i7hBM}5O^So#P%-^lQr@;Q)#?Ou3hbq6pgjr0b!i%r%Kg;GOrIQ^QEV`Rk{yZfl`C4k9H7??gp4GhZjKzL%Yrg`Y2(UE?|H<FS9FX;$ZQ>$!14^@tiu1>7PoG8DO%t0vSCPZD_%-=0=jM8L$#gAvz
Q)2Z;x;^z=k+KyK8vRD(FT23yiukJYr~-U<qfS(01aKZ%O?^>sI-vT`QO1zp7o#~>#t4@8h*1AXK0u<sHG+~e$ym6mfJkO_HG9tUvCc_E=2mIjxCFmDO(g(VH3#|IPG(*SZf$-iD??F0xFBfKZ9w`xXYLW9T08r6(L*9ke`b$uS92QFJwyjDye+)fSwdy-@KIfq!onRT_A?<7(`~Z-x_j>&?mQmNGO+llpBLH{Y)2u2z+4zxRAoE{f;^<n7OpHe+gz6SoaS5Guq*#TKM_7L1auWUXR>>gEC}@gu&;{{{V4}P!%7*#gc-6OkEyvz7CQPi<+C?BWf=~x?J6fFAO?5j<SZ8dT`vwM8|hSvt~=V5%=eDVn6<kPU~$s^N1b^}_oY5<66N#$>Cnqg`uqrwYZOiK1pu2OWf!OpnPqiCuuN>wwdSgzyo{<Ow%P-+I$*(G%5D$TE;a2~dCSh|MWmNu$#AjezQ<0pSmmVY=*`41dK_MG2u3i1fHAYR=YlAir}G<3olw%Kv#sWN5!@8hbNcds>p+PdB5mMd+bPxKu@~H#K*v5Fs`F$6Jx%klL0+yte%nF-vyvx94B=1&eaw9~$gf)<{4yw5FCJF79ErzUX^@dYEonNNMipTQ%86Am*XSk7;p(vEe9*WAy!;}qXb!z#+d(IRr%$$l{{En$Ez1ZJfLBay6WO72V$XUZ#QnV=gMsab|Lxw-Oh%R<Lhgk?-nw>r
e4>_@a|8SCdYww)q8VM)G-@J5G^5YG+p{<=an(dMEmlzNPCL6f8M4!nz6F-TS9sH7r#8~Z>D@KtCdGg)Ty?$*<^G5bwUiCD5k+d@zI1qgK~KJ$GSJ7Y6P&N2%ymnK)Wypy2M>*&K#{g4Ed^3b5%c7K>upb7iGrW}bB4{lON^kLlGZnJ*Mupom-nD(=W3xU8+ECc6vc!A-=qPbmk^*`1$75+I<ON+p{OZg*r%)o2_?(J-o3(V0uGk$=VL(k_l3gVf6*N<b{x@s-EX9W!>2+a1J6$Y0_WP&ffU>$=gW5KSCIszBRYOTm(pL1lu@-h7!cP>%4HCd*tq~wV&UGt*KnywjYZTzm7Z`Em(*R#FVIJH4Uc_zn%iZ*{C3+vaUTSF)(aa`V}=$Kcb$<;%&p`mLJcANp>$1awF@w=i()Q=l*R1c>|KGjW1x@c`}s*yCH@zQLoSgsq!H63*jT%(q1|W3iIQ_e%zTGU#)J1+4lqTv&LUG8?b<eglT@~_S<?+X*U2HU*zO_g#T?SH4g%cxo8m$)-Ife#1n}9w*LO=<>Yy7_2P0bk+3z5lP+g#Jqi3V7%>ihDL@;Z?NnY#=H&%zyJ)IcpN(b(scCYvA7f4OrlHkS)<tQ0V;|q9jM)^ZQ8EmE>EJyzz`)1%UD%Pr6Z(Tf3o0g^<nz<5CuOix9F&6Hj;yBAJ%Lp~Bt)DkPo-Fx8LWKaN&+luwCp-!uYCV~SAlEv@
l?alhRftt$yJh#8rF}4W+?08`cmYnpmzFLG5cyX;E#gCT0`IXAHPG>F>@am4v$*D1G?R<>@nu1q?R7SBE+Ee=BP)jeqG&{0)es`fRAJC?o}9l(A8T=4^+Ww?I>Nn%i@|JK*aBQxSy&R(QF9$DyU3QQ!{f94v6dIBkNQiYY7Riq^dez7;yjep*P7zcr9y5@4-g&r+{f2sn{5rrJHvEy{O|$1JS<j|@Hi}sPfc)8z4P74kLgM0I+teVi`NkGaI1tXD5QJX8g=dtTN@s1tE8W$3<8ZNQZ~00PoiLF;N+qXtM6ovv)bME9#bT|Crtt2Wc0LKLezs$_z={~O5|x6`*MRrtJm*2!fY&orFwH?f2zA;Vk1MU=WoO~iiS%*z@HqP6w(9|yR$hf>dBFKlJRqWV^0_5P1APN^s9MZr8z9KiQ;Zt5dC#GK~~S4_pW?Sz)O!VEktRg^bI=d8!T5bWIHQzMQh!ZJBf_29ILg|7fgWXi2&*;dFEDjv)?3WaK(>Zxz033n|E!;@g`d#QnaO8gD$tqY8=}?CO+u0m}79ax=!_`xiwHhF)h~^)rAs|ZP5T6oYsUpA6416?PMX{g%h>NhzDW{Na#6hd&LB|GkC&#Yzj)9z5=-cb2USrD7PLb%u?Yo#5yA`m^4LCaKL8CMGKG;@3qjzE(4K#_?cWDuaHR9ox4q|J|pOrD+;i9zU4}+vvv&nE@qd|v7|o;Ni{M2ny}qd
HFEbwe#EF~SX?HERLb^ad-Ww$Ssf(CTVdb*Ri_0&bg#p;7$R|jz-aPk+FU-;36$FT<skrV)uEIB&5N38bj~jRK+HPV+?;p75p?36QDUQzEa*(N4N@vwNQRCjgkCC&hYr(j$bOVgDBFzP#Bgm71X)4Gp9~rEn)`xk(XalpWS}5<d(s<;5+3=mz2S8&ezvmn;GPq1+IS#NoQ1Fzgs)y*y;xh6_1kLCrv)_|SMgWAaPFx4oFV+OATLz=j`qTotcCIme+g6iC9rcuWc2jjF+}d}iN=sIV|}d|BTF$D@^qm_Mgy@|*T8wFY%Pm~Fp;aGGkHHxV*Y2=3PF$iJD_GK()j>EX0Rdzal`tj*f$+mpdP8G(v#q-hM>F|9M-Q(Yl-|K)*i_%Papi7@qHKUp){k~SJI~PDpTxPr}bl$B;$^1Vp#_|s=aC7Y%;^c68pOYK3Jxn-DaTD8kldLH?C41BTvQH+m*-PolJ`xzyr}Iu6D7-Xgti5F1RVSMogv+$gV6Fa*8(0!^I-YuqY)5)cV?3>=c8Pz%ACR`>TonGG#_})}a;E^HCV7i(uXJnn&OoYMfRX=)=kbT1_i=O}nhJoEVnYV7C%Bzt!X-8SK7@)xnai$W-boS)On0Y~F}TJKeLthe0ELZ@#~Nl`yXqq9gOl<Fr}TU;hr?8MQz!N^C-M)ntyBVvDbZut;)!`L4bxn*t9l(?!d~Izf9o?a}>ZUTjV10kj6h
`WjwihJTIoz(_*M694HX@>mBNB4wRBw-tU|i#{zn8SF@EK%^OwY8G5y^>afnah=-93`WQoOXyP?GnxlaX~uS~Bvx%J7&$OGG=`GL&>ERRY&=e|vJ0@~F^2N$GNrm@E;-Q2J;B}07#T2(-Ta2BKV@h{-fpg6t<(U{=`Mo^iK5D)ajW_vE8jqB)vGK?kkD2}6hcm6yWn6v+Kgh~0@c&ecUi2Uz`II3QO*4G9!p@*z}un|;cDIGQy0aBKJyYoGqiGYMGN2>oIgESUzo(J+5o4!RJuCm)AvG>fa#=$^bWVV^-gP6t|;KwV;)GLm(9Y61D-AM=wye&{U3&-55lrzuFg7R7B-}gaaj-x652=KQKoZVfEO~1V=+s@h_npb)-r2p@H4s<B3p<D4O;7uBLrU`ObU%YT<gA)?PsoKR8$Puwr>(+$)){Y5P1m#{$Zw?NhVAbPxetPzHu7YQv^J1-C~UvjbWYC)N?w-zRWe7%)6`(fvx%=fH=_rL=D1G>rvMZ{)vL@_vOI2_&U&67Etm{-jlA^$0l#C>m@>IJDIQU53($WWEOEa`jCfcWWt(F@M`{~R|O!nxvt*JN&R{u;-`i%c)TbE;{tw4yZ6R6B@q1NBXh%}`_+YvF{%$L1o@)1%fLXSLjt8f>_cfab~tyYu6fK&V|?*#)MO_ItfLtxLc`Jm^w}}NHNM$llnDmy7X=3XIxBsK_<qsG9k20WZ8G>j$~%Ru
_9K}#Sq0gHD8-vGi06H6hj?hnbBXKI81dHLvQRr$59QzI3rtJcs}IjtznE*QT;2o!?Kv)i)xqS7v%D1%%UVb<!b!UqI380WmB(+A+wlaI|0$jiI*yk&%%r3{jQ|;dm3xK)M)hSFOha++lLPQT;+x;SKAJ)!Z3w6T8EFoY+Eg|*;@y>E=3i8KgA3o+>~YcU$4s~Aq^7^oa79)*?_`IAZG>mGYIfU?68D=o6S}!(<g!ihc2e>+ARmjt^zGX&sjaVrO@Dd^aMxP<cX{T9l)~~tb68AFTKOb0`ZX+KwYcQ+?h5ZQV+U>csFI*5jbxJe#~JAyLn{;Z1!A4>k&~d~-%fJ~VSqpM#P!EV?T>p)nFEO=it1TzCADTWT3)f4XvzJ9OM$hwC_10v`F1E$B~@zSUsTE7*-xI3Cn0sKLy#?IkS1AdBeXcBE^4`~g9BW1m~f#21x~%}>ulTU6}Y_t#d7|V<wCJ^;>jy?eRyy&#k#+Scr0d{xe4)(VsHHqP<U~07L%B>sO^xHPrnjhPEl!+;NmMUkWjKg7ks0^7crjZJa6{!$6c7PF@s+-;!1CMYVs68zuEY6w2WvbY}@Eh5OOWo)HtHEBzor7#>2@VzKqc-^&`e0S~y$sU9SFb7o1^fav|pD9@b!WNPkphaRd{8&SP0FI`NJekDvCnVGQ68bBTWLy{g33h{c0L+^HuDCqDwqN09E}^3xnW{|+<h8I4$TEWyYd
K3b6jMw`OyNC@6|@ytIu;L?rg6$`$T+#6RZ{$U-KXueNGF54WkC9bUARUr)mIu$56mP#h%q}QG&`k5@GaBrK@$hsf54V?<eQa%v^@}4vfn6#603VzyK{tsU@ss&+YeX9`q^%lLCdx;!4lZ=IBDmRA<ZqK}XsV4n;*{)7!Dr42wLogqhgThB5zfkSUsEGe|PIT@ish@@c-4Em~*s4zaYJrjejA*d8N-OUP;Ax~T94dfAAW5w;+6(PejAK2Xz7zwzXWmtb0`2XU*dWTh?c1~r11L(Ag47Z-#*y@g0hJ4kJ3*)!%#CskeWP;geI?k@u+4KGx}*rt%i6DZrp{e460kwr?8=PJaCZK&k%!A1y17z!j-f4K@ykYZqi2Z=J7x^xonGZOua=`y%XX9gWiaFag$D{fE{%K$?oS9~_EqAiHkLT8ecezYW)L~NRGgz+;}UvfAFYlsUCcIp@jcdj>O@F9IaN_I>@jJQ#fmT|YJmQ9?lDE+oinwj@D08Oo1YXOO$c`VpW7bS4+qqCKr1cQw)e!-A5_58lVtSE*wc)Eu)NI@BzQix^cP?AU<f_o**+0fnihhdc?xH1z&C)D$!o$W|KhchsJ{(&>reIZH}hzVt7zHW+3n9yc3G@BR=PRWms};OYF0qiyLAug&>DdSy&LT65a7uuu51lD8z1Jgd$R&|CYP~rMN(0_y~nQmQ|T$!kFj>F^p_eBDQ`^_MFu4bCbDr6
!asDf)XhP#CcsJe9NlypMTxq}*?Xfg%4j34&M1Z07g?&qnc12d;#D=qIY2GLXlegZjj1xqY5Y@XCOQNtn<<hf%r|NBqC~btWbopENo5(lwO9MM_<C`P@!Pq)y!s|jd~vgXF5SZj&QjfUsz$+4+;Zl>FAduDmVbIu5d^;S+D>UsQXrA93;zGjtsceqyZ>Y2%Kit7<JQq7B3BD3T=jmwus?=SkAkuF36Z;d6LqejNKV$(Y(lf)eC|FWM5#maWt8fGsg#85Wk3joVR5V-%>Mo&UlRaW=`H~T6_AB%{qOOXt@_N<3%jNk;)PH|bH^Uz5V)2ee0;Y+V6d&#8C?JX>=?o?^~v-a9(vo_VvF0h=(*aFTd5v|gB2{=DH3}?MHh87ixHwTO)65x6i#vkxQ9^zQ$|P=esdh%?GcO74{iivfL_=@teZ`b>Kf5sXq{6cEJB#)C}VOMOe_}^wOm(-EJ8v=;zs^yaj@plbUk3id>3mM+zxR-OewU3pbV3|%!5^Z^zkprgMf=@Q@nA-Yyu{FFw|y+xjbr*r5-AVCQ0F#NUi|1we2eGpj6^^AZ5)VR;Lp76_f^lHix*Hj6LJsO%!;()b4*)FtZrDR%$sz&sbTOM%+M3K3v{T-p+{67hNamL;3R5k;YP~W-F8O?vFe8elr1f>55l|%BI|cjIcb%fJHh+lo+)02)VKG)?#6Z?YTP+nfa!kcu3NqXeESaJ?h9tm$a0Y
tyExLb{7n;Tv|AGSDj-MNNf${WU;K!w3QP4T$FL8FAao0^Pfz1^gFZ0gqec!@UwMW=s!W`J<_U?HlrY`V5}UeO+Sa^J{eA(fK0Z^%E9cm6>WK`nr)~cN@Q8tRvo`%Tl(L0AG$z`uSKgq&^otVS4r)J-{Q>bn{-o}2|*@`I!t_1>WzE3JPobepqdDKZJ5ucf<T!sICs8qe_~2wO4@J=VAxl})bZ}*q~k(x)HHxhI)cwCWAWqAvyE;98PNSiRDUHv3^H5r&6v|F)vJNyMRTYNYz60NZ70t7s#UEHdXhL3WdA;VXo{4~T4mp`9GadN4G>5!*!>V#yTdiXXy+DPw)Fj%CUW?D$jv(KIAkI1wHsU_^%d3lo+H}RT_K7*97Rwp@b9`UhMx|^zE@$9<07TKBIfjnz`#GpA`zLpV+pr;hk7$iGY}&<Lil>BRg*yV#&}IL#Fnm+gX|m|<)4M)7apaq_4ZpFf;!Gh!st11Ru{N6vIO*9sk#;5=hKm&ktb}E(BK{sA5<o?6n5<)h?9Th`3i@qU^mfqV4u^Ygxhiiw}d3m$zlF>i)k;hX8}d5F0B~Whf;s6<@Us}N;~gPMOSJHg-LNoG!;qvO^NN&$yOc;Wm+9mRZL`I;>{R`+xLwY<{C&q@t-wQLM~@MHmmCiZX3Dx<Qct334hskbzx<#z+10~hhJ-m&&{v?0<HgAvOSIs21=BvD*nSE`9G|w@{>@tur62{
&+^jnYjV>o?tmMs%TY??0IP$n)zAE1&#Y#VM&~Chd7t0nM!uqVjn>dRmjQiHiuaG^&J^fbACKCOPkBMz%_Tjk`E4At2s;dI1o4bhy7mlw4cU<Mil@7Zt-|<%U4tgcIk$wX5OU?qI|~Mz2$Ql%!0!!<Wh@Q!CLInLeMIgKoB<HRhWc@$GZn6u^{kRfn3KbhdgYY_5=$X#3CsqHNsxRHYGx~SEBJv4gaZW*f^65YVlm>%Smo-AIGt+;*Gl~l-y}cgd~IW_r3(cY%++Nrl~T+ILcc9%s%uJvNpDTOWEp33c+$9`tW+WCVij1r#b#%url@}yU(WYpi&_VW57F@qbKTxH@lz^hrUGO4n+$J8d_4z!ZU5XUv4}@Lm22e{CWJ3Ewq7Ie3l<_eX!eZhKpskvU2W~zZ7n(nV2JJR!S947!7c)MuWw_0_Ha>(^9fPb(a?~Ay^M`dhH~srH|++4vmrD_%xYl5ybvejCIhpjVZa(Xkz>;k4H)*I6oK)EL`zoZnj~g5&Z18-7V_!sU-ZU9biCdYW+r`c_K_tlEA?HDydFx?a4H}4^uksQ&3wpG>1({TodfL>!~Yz()jA8JK5K^7XZ121IWd7vx}sO2+C{00ZO0HIyWb)ukv|{7j=mA^MmNkHPH4ZzRm|er$Lm8LyxnXdW#>lqP-JU2%b=K6G*!MHTh7K0IH!J<j872f07A<QT*j2!SQpOXAD|B_HE>a{@w#i2
oE=K>Am<&dd7R(e2E#LgQK;s+1<G_pF}K(?lhHSkfSW&X^{qQ{XL`G~qPOQ7ZGf%WJd9i|9IZf!n#305n4Z*&YB7f<*AE}iW1#-ER7yIV8LKJy(&$6pzEu1P0uZl63!5;&Ev~%Ae@>|}yItdCHPz!nH~+AxIzVPPa?DG4WMER`<YY?E?E(hQ7GBhHnhI`Vf`&W-&nFcKupxXGcYy-8fB^SnTXER@s-m>r>Q0J;-g!3ec)YT(ro0ZgL#hoSkK{*@qP*SxY5{7i@z(srf6zTS{XpHcWB*S*6H`4;%Wi@C>wF>Va;+JeOv?+nXPWbRDS4tu?{kAlUbngItIK=oXY@GF?OB<#OP8!lDgT%FSdY1cvRVM8fCgY?G{(Os5lBE?9iqf9%vu9{f{z&AhUjoQutWGC4T#wlgTeSZShpoG!!RA!J^HbPT8$<yc4y)X0_CZ~j+(wHi@RknGzZBUTv3xkoE2AcDyi3rU@cUX(h_5HrHzx)v+D066y*JbXN77>m|Jb&_jN302!C`+Yj>#5<pj77XFo2xP3EO=W@pt)^8?iNmKx=>0aWWKo<bx5L#Z|IFA1ol;mbg~?{-2m*JvZ?j#?wq9ZBgiY+M>KsV4y!2O#665>ZEB>kwvr8r(7(e4?UVN(Ht8?~GiVq81OEFAQ{=#?J^!4_4BKSD9xs?*qF*mvTyV@~tH{`Ozd02xg;&1h#Tu)$&@I#k-V@oqLzYRD1|L
&b}R4A0Z*38tk%n<trs4ZAWoY)Fs8Y*<WDU0KNh%I}kUq=0WHudJmgSuvu)Q7Ux9NTeDM2zh)+SvC+}&xeo0^?W5}Vs4|p?_6Vgwe9E8IUzjifb1>GW)yb*R$<|n@ZysL}7z)+`lq8yyaa>F2#nqXEQkR>2H-y~ES$yJZWH{cI;N@`LsAW)aa-#GTGL$}gEtH*SX>T7&d3fPhS#LDz;dPaq5p;*;U$nH}x`aP*h?H&ZQRDJr&A;~S{+`gY1iq)r6Wm<-G0J#X7R8bB{xdo$jq5q|{9yHqO5BT0eVnB1uz0jNaX(GZ0Ma0nN)&84SX9W9G(5lpm}+U4iS<`A`M}2u5c^#~N<oN7H7mW-f$a2wz7|pEDLFMdz19j1{OQ}P`-Ik6AwvubKm(qEJYLLSFhihlrz{xu9nbQs?X#K@oy=o-@DVHC&rqM}YnyP+ZwGu}4x6^26KMkPkb<d=YEaflJPBJPUwaCG?@Iy*>U3zOUkyX_KNRa~l0CUbPnu|h^$N^9fmRtr`mMi@FfFvdi-tKDHY=Fi6FA|7CLZJTKnx_Y;wZ5)OzsHsc}UL#;q4{TjhYf#(6RrR)s^?*Kx~fi#wiH$?HW9uEdPCzDCm}FcBUUGtV7`Py1;_s1nrf)Z~~0}-B~FUekuuFhk^=l{VLA4X0OBki<i22|BZJTXqL9$cud2;qW`?}w<*m+r;xe|CPr0oKESZRzxAxdK0@uB^}sGO
K4XLJIV5{<3*KFhL-krXeX`OO3)<&!=9kSiCm0idtR8a$BfP%|#xK?p_@%fW3ST`&(rBc}ALkaIvC(a=2Fv#3MvFHnCu<iS)}agG`-%y6qlh9|TJP=}0hYWVXD-|t!)fqq2P8w!hU+o?5<dGbbbLU~eqG;q9`hErouuZH@A3;oh_V7c!c(=<R}tPsaixXTjIr(-{`x_Lo(ceneEf*?8Sjio(MI<jomvDsdHlpBjTC7xqdZhJxLiUbLD-=CP`;`!bHfILgJE@MUdJi&lS@i2?uHSJZ<|yhX>>g~x?$3GBZPda@IK9RxEYDXMda1Spj?vpnCST~7T_eaZgm>ExSkr6VHWMFm5uW3IqV823QyY`<!ToHxs`(Q5F=$Co<JIUq51(H=I&?|J*WWmwf&ugL*g^XD&ndw4FzM$cePDsQL?hn7rG#KZwAZ$s2T3!eHN`oOd}Q{Y8U-mu!Xp8mzt<WV!2mmd*%N!S;5w0%qf0|v8jePz2CHys&(NM!>YcPyZ-J6w{I`#MhF~E^`20?qjGD+&mLp|G^3LrOvm8-@^bpqt+&*Yl8up)E!UAjFYJyP>!HbDo|0n{EEiMyJA<>*|FkT{rPRMXd0N$PE*^`Mg9Oy{v&@;PGD(dsLs?#>^|wI2;)NHv=T1%N3%N>3t})E;G-t;VZ7VO+yc!7;hP63Ea#E_r>-K6({tj?}D*OByJ)lwGf;oP<_ju*u4hpb@WN_9N
-Az#u8vytOlt*a4R!2kdnL607h<Bx>iIfnG3$5I7z)@E0c(Zi23haLz;&x226|TSvT3kR0Qf+MVLwr{bP|&GFfR_Y8V%3oLx0zi=&;<r|h=uO^0RJEDh|hQqircKm*|=^bg-YRn^3<^jXYtQCj-%RVY@ewlEzd)hWQ4a4!3z(Ha&Fdz6Bi%a6~zlk^@YNSTKxv9CAPgZd_93KAw~|2ORRgJosvQ{ftwm%;;uxFn1igF&kUt#yKkphx!#oW`K$FIVbKGlddGya?`-+b$TRvVH-L6hTP#dQ2<hf8GpWKxvo1Lmz_EHgwe3tTsR*AYG487bKBAKME~#w075KMfwXy$9)YQ!eKlIygiS*S7TZUnDX=>dAVE7mIZ4#qjey-Rft}Iieknn_+aQaY;7bO%aSm`T*h^e_wx6L`s=)VHW;+rV5zy`5tvY6vwaw%#ZJ5(&qlA^AozVq#};0Bp`T)@A$zMi>-$#tq58@UpYblRufyqC#14OgZ&L0(c1pA&?^S*;?38)O6#741NY%1`-Iua=+6cLT??-gs)7mq4U$Is_Zw(fn6)aNDVGpn3JR7LV^}DQ%+b0)K@tzY9&`$4ggss`sf4kIZ{xTm-Yk+Az!w=khw{uIQeZ$)|z|nO=deOr+$GFT+6?wp;f&phk~^I7vdxs!db7;l-1iEFS`act3PX^^h`Zmp@hQ^2tNie;5wKiQs!OgOFdd4}!7w;6j62__;Ia
djeR;xL(5;0A{asO?lV;Nz=7gMoW|{V(B9jEu4?2M8c(r!MZv$_ItR_%atMg6iNOXaNZdOxx&hdi*|44eGXN@$)+V5cCqpcOnZ?n3g$_7iUKdN^6d{8nE(zTrA+o)bdTG>)Z>b{k>q&rVld5GOe|=8oVTmHe^Q>+`I+~<F5}##U;_DXI>^upI$v}vXNrI(#xr7MtcP{8nG+DOCP%bx2-aK5H{K;59vVnb0-)+%N)SifMECJz4eg<OBF|&r)OV#OR>yCLWcpA24K4PSp$g4ufW+2qy?d}m;HulABTNYH+1KCRmf==JP?b9Hf~^3{MIExiS@)UzDkqud(k6LhnFm(Up5Z4`u%?i97k+1Mdso63?|{m9fux2a?XyE^kGao^kOYe$c!`^<rGy!Gv~Y0d#QK-10XJIt-JnQ=?tUR=O_R?_CbS*buJ`OVmc!0W$ovF7ZLb(`k+nB+ln!>ULLd37pN*=tagv=`1b+WQ3GWNRJTd?0`zeg1!=bo5NS!kxmE*(RB%qAN7@H4wgF*8Ml^M?2$Ko8OJb#89Jk3ojV9cc~yfjvD(ZUGRCmdVbqat7+5CAjGr+|}oCUJXFo(03Xg`6vZ=cX&0y!g7zzJ?Hrj^4UWM)j{k>lb$o_N>*XsT7i}!S7$fmhHr4ya)20hALb0?p7L#s5Se5_n_o)3!KW;{-cL~nq9*YSb&kf=x}i7s_o+UW%HQC%SPaRDCnf4CD!vZ
57d@2)cp3cSmrkOoU|~L+SFB`JVaKmhyHV8ixuxV?&jS2inZzln#}SfHaFSdIFhBxtHJiir6%8M!p6CLTRA`@H-L2GYLplZN~ad-vrKAQx<9O0m1(%h<xy{3c#ar37W(|J!mK|o3LIskPLw{q<>xJQ%g2#*5wg${4I`UR&}kC~Qh(&HYs+rfOU)I79yUcTM#*f+1L#*ZBm$w$R1$2y(t(|5rS=I8y!*~|<M&!yJ&BvI06F1c*4Cnb&IgXH4f7M~HPK#BofN*rV-doFffK6A?(b@qkb9smmtzDGmh!+gkWf%3BSu%TlMZ#Gxk}zMTSl!3%VVjw6O>C+ccrSdDOZitPqTd?vBEX018b@ix+r`XL6F%Zz#s|oor9O)^rSNEZ1bO>AM9U+xMidnIXY>0V#)ULN=DT%aP!Rm!oautk$%(*(QCUobWDNmK+$z1i5F39ox84Ff2Gvc0CvRyD(E@_{n%Q)6;Dd@FL@cb10BP7vhAuHu#Nc`(d$tWG<r<^*KrT#;Z+jr6*jie6v2_O5H?>Hs@{t4^Kvu8E!Q+yeq@`@GhScCH&6PxO1^Aai7gX?TyNDpXQ%e@1TR#Z)>u_^bMj}?J@i3c;_1daLd{I(Ef)<1n234F?QhZF5g~X*A)mXH!7$P_{>^Fc)A)Yny{@sAc5y^B{-&3xm{IZNyTAiqmB@Rt+h6PNZuL}~#%mA!vQ29?q=K^608K*`vxYu#cDEmj
@klvWYaDYL=)VMIF92}-gmJJfPQv4=J33}2S?M^$hFznEVYif@N9_;T@@uxG<Y-;~e)|HRMho-qDCS|tG<nkL*!b}-#XK0)7I>LrV=Oor0Y@^84d0-x25VhqrUC23d&`%?;v{`lP%1?hjr$izx?4F(0AW)86{sKu3}gLd5ofG5;QuF>C45;IULfYNRNxgqNN<#1Q*&~!-kCio+JmqSfB^)10$Mc$iNj+xT-&Fl`Si1o4g%chf#w2m8!36csO(QDhF5F*!w#urJ)+`NFwG*>-2*rRg&@}UkR3>rr7oBXY<L*7JDUl!-~<Q2vei~6D`Q~KT%>VCT|4uI(Q_Jm!Veso%p;T|#sqd<3I%MmHCIX@hhMxPL|mR5KPzfRP|r9cy$>Y}-D1R^7_VK5)hZ(utzM65mbpJx#nCB~;F&(c;uPD&fFl5Izzy<5i=EB*yin7C-RCD_s}kK3S4_V_!BW`g_FdEo<P@7qK~AN`*R^jsur)uyuaJZ0{MtSuFiX(V=%|UvCF#J;k~2M_E2>QF#3tAJUIwfohnvS_prnxdewd!6t3FxtS@u0TnIw&6Duk3Y;|+Z^-<Ae5d9qT83qEQGu7oD%fp_wXyt2!XJV-QOCZupeC14n)UgE!8xuLAQ(7s_gx{++u@qnd7oNI{?Oc{Ixdtc)fa=pp_J=ZSSJc^Rs94bEh-t=_rdS2h>Hx=)yc%zkt(n{j*^$LzWbrA*RB{WY#
bEeXe<qsh3@rVD#38v;ZT0?PhIXSd#Cq~bG@o52o91>#ki#oUi3D)o#4<VNf`)H-=XrwpZKS5F>Qi8=Sg;YEJvtwhXt5vduOF{mC34x0J4MfL;YwZdH+d`>ON_G1E>>vLs4T3xc@X;dnFi%Oz%!+%aDoGc3^S&51%YSj}lgDGwW2Rckf7J!7PsrXW_TbRPtw_CilmxhfuBym;R%3n0N~T`;!jHx0?Lz&PZmCypOq!-u?m~cTX16*qt;NOm6gJ$e`FVTB*L(w4G=!G5l-qMc;3kOD<%4168vSr^Hzo)}=VxH(dmBf?7a@eQ%L~{s9Wh;}CedCQf*TJBPTN80`LV7r_~SE$JjZ3YFM+3bM)$dZCFfXw>5c_@M;^bP+HCl)R`T=0o%O56$q<P&ieW&kcA+)Y&_n~!dh3zVwN~><qg}u}6gK%gLq`5`frB900$vyzuwZ&186yo&t8Lm%@|-n*X?apqrBgo~b<@)3!I9_1mH(jh&r$@~aSd3<CI$!cf!q^S*B4|!QV}KT=}3fEj-*J8u?2*@qD7#hA2C<)XmF@C=gzS5Sni#SnfxZD6tG1)d<v;+OWi<z4`2|F-#~*@L6z7lw1vAquu9bt_c8rJ5b8^sxUN(@#~E-@XgkAuA02lQe|H&~Zua&1$N5GbX*JTiW!i_`YP4LNc0_+Ug9YawmN$OZ{tcSB8ITCu_uyub4ZIu1j)T}F`T$*7<pfWIouV*Z
pnkn5T_3w<Q>xy>M(iri`AoA&XbdT!aZOY!>zk(=OYSGVyL{j+(5${eqRD!C)#PyB#%%RPT<>4_Tt-T>L#^1O5@3XrWNmu`!NF%eZZ|LFa3X|3g{-?+En%|qIsii6)4Ew71j#u7S)(k6W`BL}It=z`eW0YA;rz8fQs}FazXPXNqbo}tl@}&1e~i`ix5*E<jmjdxOfKr{r!ahVsCSDl>Un}4CbY{0_cHojUb`X^hbt!KXZke!RU)EqC3PC619X2|IKG|k>a#)t!aY|(tHH34K<pMXj3F`iL`K~+<ou=Pqm#z6|L3V#%UD0hNgrE_+Je};=DLWbO2Tg>AYXT2@K1}7fU!^Z)PRV$3IKLbU>SYjY#`+$B{#*MI%N%T@@O4aj|1S>9!-SfdO>RLbel92qiEvG7>!qFFl&D!S!f!m8~4y8{tAjh2Zf~a2b54fj@JL$<wOaVg{9nbInM@n6cMC^{M4D7k?j*xq&aNv<n?v0dp6=#>-<f4VsV-h{|ze*qqG0|k8nX&<{#VvevvocFoe=A@q9k@l*?&KHie;z(dzT6KO8vvB(4#u_o_#GA=9b2i`~d4YDqTk>a0AkE6Zujj2su%AZ@TjUE|Co&!IZp%9XM{!QX%Mc7_J7b5HPD=6ZeuHPOPh1HK1j)1xFbag?ZY^U^$Kuz%XdTt9^T1#<{0?d5Y(I&+}k4t?o-`W<C8*8(L~gIG&y>ZP90MKOL>c4V}R
L)Kr36m9Fm^L1ezqhj=eW@x&?K+iODmhhtpd({HrL1p~MIem@iB^B|G;SVbb%7y!0e_(mT6R0%^MAM5_SElB-U`zm2TmeVjPv^JQCW6z>qk9MWZjC8XIS}2>a372_EFQxdwvo5q7~_ZCUIX3$odJad|6+<Yj6^9R)!~`A2yItZSua4s%!So9Fm`ZRbOA2CU>iw`Wy~()p0RGJ^&gi6*Ijth@>&XooLp>aA(uu8(0S0m<<xkXfy(L%z%5>5)-Ifjp3i0h=G)DRgS42C8@^P}Aj#4KX0KeNX{4Bo@L3&tVD#FS2iZe5Y{3M`4Yt~W2^xi+mxy9ej<>nbO+dZ^-W6S0f0FY9kn%q0q}GF8H7h<S>w<(D*g3Idh#{^$joXqw8gIwhRA*n2#OOqb$P6|V4N;_1cy@SM`hpe1r2<3}U?2#TNpn)E*2@=oX6kG`(Z^*fUZy#K&)7)O_l^B{<0rAc!|A?Ydc4;I()0^qYTL#>g;7%A+ZeSwNOd74trG6>ziTKy$ly&oN}dJs!v`2mNON}V$`ZYAv*s_NHhTrH%IVj%c2%`md1Hmg6F5F9$L2P&hGMT+6M;TTd2%qU0kH#k$*rv;Yq*^0DYZ(~6FupP*H&9@IoHneq)8#~!yhH~I{gz?GRFh`s`oEp>yf0^BHY4e!Lx_hG6ZNFus0>o5OteyEXbli%cOg&BwAJxdgr4y(IyH=sA_PRemR<wW0vXJhZk?^
Bd(aQ7X$83)FpfW=q_5XuQ2FV*tnasig@f4xV+}$ulxEBqDXrWWLF%o^#`t96Yg)f<g}!#INlRC4VW*s-kHK1{IDejyMP^2Eb&9A(Y=W->HrQ*4K>0XUSscl@@x^O4<J5=@oq>u|MTg==G_m1au!)GoKOSPFma5qC#@2!(H!CS(!Z57#l_-)@lJYc$^f|q`EMX=9`H!vm!QQg+@-(<>0*<C-6lDuT4K12a|f6^8qSh8^>)^soTI;t{mT{PDTGf3M&K9j*@{>gB2rP)xT^y@XV;e^)9%d<cJk<Ow!j9%e)0pG5U$6DP^IYhHTdNw%x$_oao_(fjY^QMfwWvHF|8)PA-7@*FfH*<Bwq!FzJx(|?C3gE>)2mkOKfiBzSDl)4&tZ#;Cz7g7W7Ei%&i$C0W4Zti?&U*<}`Cmk<fuoO=U-eRzpU=kCSrn@ouFbL<byb=;otn3FmAsT$Ut=Ce_qP)oYhOT1J(F2JSgD;y}WiuQj$Oba7U!pL^qzSOk#mt9{xSX}lt?E{bFZcpPCWJlux=+CIzVdJ(STg+25FX98P7Qk9<Ktk?_6p03>~2bAq0N<WUIu#Zi^efmVpyp|hT>1=mGZEDpXqEd`KqO>1EM`Yze&R{iNA_Ot=qa?@z^jn(8X3B1Qou5j10h^HhQs5|`CSw>A_MAdc@uMTVjhyH$tzGSnY`R~dZ_9LgMR?DN=kB!F|MX;N+SQ&Fbc;7ub9!)8
e!zk4>Kt*WFj&Mx^4B5qysL>*^qZF65qa78kqgH36Sy?rn3_Zy@0Lr)Bgxxjm#GN5&Neopz2Y#-nG{uw4Tp^-0AWU2yxa}(8)5oXDuqYiLXL3Yi2nnbl6Hf%s*jsH>%*#Ie!>6;gf71#wBb0>%GOJWPvvtIa>zo_3D_tke(yh=evN5cxo5e%eAR2PzMGRv<L~-Be(aObsEmlp$o6-wXbRWUsOX)L16MM@?k5~pLo%+E-8mxkjBE9SItH5%!&%;#PuTtzRfcvo(eWIjyJ@4g3(a~VWD$Ib5j``{vIw&W+u@{*v2a{0DjY9v+rCmtwh{!3gsS&Lx=OZQ9AYVArgu>`yHF|Rs91y08ip5kU~&;FSg13=&Q4sF)vG!+%{+@SFS%9En*F~u<Q4I+2W`|hA8&>BO<}}H;=6F#CNwN=E52xr1RxJp_GB9v7AeqkK5EW=!f?w##<@$grP!a-)bq=fC@-U(^pd&n=S>n5#5reuVQKJ+KjWbEk+-j)lg#PFN-riS+>vedVD&HpnfA7<<nyTmzhT$Z0?}9*>7!b9N_A2|vKPucSx&_ZHgpHv5-G;A2`kqFLgW-17$Y+6rjD+u113T1NQ{lh&a;)zWWP(+XSz#PP9K5p?dEwAi)$x7{Rn=0D1@%*iDaTD{ha0>6{X2(Ouy60GsJk3`2}Gk72+Xt=75t9vBwQV01hS|wU~&mG)Z~@o@lD;rRyTbU`R-B4Pnj-
`I`CYyG4_)gNb_P8d=4h|AOJ^8N=_oi<iv0vy~UJ3ijB>KyKSN1g~1$x{hWrjwdH~Nny$^IccVPJBRNzJ?E<%OQbg^b5syLYxWbYOW&GOCs>tRH#}s+*<C#`cvuHcbX2Rz>Ps&@rUD4=5su7xZ=rZ3bO&7sBPA=7fjO{s2y`dQ!r-HSve+>L<qY9uPkKR;wgmr`x(-&d3;%gjP_`!SV9&>~0qbPpxM8%kdw(0i0_Fv9&&Pz*Z!mFX*uBK`bHOIO=M^AmCWDAo?Z*l64p2QknQ)i%+LBFfF{^L&Jh|8)*>$*ZQ%+3-f$8wo!B9cMEPmh{SjyE_##S3O?6Rv-qvtV{6i)fM!)U5guq7(umB)taZCWCAZUlu1<6{0XOEE&<w0Ek^wCm*UDRPRcZW{x7L>BxN+r!&IQ`7D9E@t>$(Svz?;lZ33#{MLw=SrT=2T{;l9}MrCN^4K<Rn8-;j>^vrh9$ETI9x`!26wRRkzt|{y^Hs)Dh=%P_J8m3hBr?2?Brevu5oYtH&QA9kZ<FIe?jLl5dh4NvXRCdqwfUzjPJt{3+g?~EP#QbTfoTGl9mSX5NWr{Pm&Js4>{!n6BRTYhtsfty6C9yN&Z+4+ymm4F{Ws=!!?@BDt%rtL6!viOxImY$F$O(yxMhmJNd<vENLBb<TE27;HQpcacY^UL~4T8VQA6!w-`$v-v6$xWI!4%G_=#7K+_<<TFB>+N!5(TDPs!8
tMOz+%wF~xIvq%gu7!0ZTe4r7<V)G8(b>A$C55Bju0flbt5dm}$D%~{gxG@P_*B`5jOJk&Zr%-^DU_F@a@f>Jo400_+|sb{Si~kg>46kVa4;-jR0)Dp2~R+155Ma$cP$(X0?Et45d8HVbV5G9t{4vVnAshAe<LDW?G=f$aw4It7d_4~j+=AV$HB9*c6fN{zk1E-obYvV^JaUia*3{h!ftjGr3}m^g^C`P&S#-nutq5Z@b_;@c4S~{A2Pv%ft&#isfj*^6lJ{(l#V{$g#JswL6I12I(_*R0=|SMW3<iIeEt+4E!VDWw^x?MYSASfa-1(-&PJ-%^*pef5><+1hf3a{a3cJl=u{MD84}vBP!2rGlERBdireYeH{gfnVh6&e0y9~054JyzL2^)-{7*(5VMqLf4!hWVhx%yDts5HEM3q1==9H#CF(=^KoIy}H-L;-_`pY=YRY`F~_Cw~jxzGf0x>g~1Q&R~>L60<8%q0`jOp2u?^YJ&QAwAznW=ZY<lNa|j_|zd-BK4_#GM{^Xf+@kG!3n(g;OJ$F!RRl(13)Kf^Ivf&dl(a$oHfIb1d5H{aX{86ZiL>aGO72@Iy0_ElAvlwga93Qvhcm-{;>p=RIz?2XIKK}pH96ga0&OsQ3Igwzjbq*L7>gdGL;TYz<mMbhZfNeS2Ld)uw$1214t-Bv_C9yNHO0RZK-+rKF<nm#$DBdgrb4N`gq%kcgGM7cN=O)
oyzt_<Xby@28D7R8ibkrKYoAG!VP6T`!fY`u!(aShK=fMPI?eP!QtBjDpTd6)0W;J{wJHw{CggoNk$+CyoUx%Hmtoi+hM^$x*p<QSg4pjOHrG%Ij5ztfEf3<oRNl<>Jt$&1Qq7;3>q3UQQwHP(rq~6*BF=(n9i`*OUt|XPcg9mFj_#=hvxpEWuddK{X*s^m-Do1N4T4wIf(EZO8^_D%1ypb5)6?M2C$`HRbH|czJ$j^N$-}>Ba#gUCADh3LK7y9^8c3UY)Hv>f&67giXtkk@z2E$uXzW|@cj<-ELEcQ@q-$Lts;y|(8a%zp04;&ohF-&ijB`wS36h)JFBJ!GMu%`UtMhTOdy_zCk!Q0u#k5C=8bA_Vp<PU>Y)!$Xfj*h&<QAK^tnrk_M!DHCGjkGnO=B;kQv|wHbK^_=D;2X4y)_t`Gur9yW@A>3t^x}cxAA!4GLadSn8`%=dXsTxl>}h4)Ft6xQP@1=+Ypu^m<r%?IT_b!8YN2#AtasRNHP5f|AxLY}oA~uGvxoCn*v^v*Wh#il_2FX@(e{cHUN24U!pKSalm(@56m8aN32V?S_h;-ZxJFAzT^`&qX$a?1WL=<pqW^pqKo)y%tGF2!O)oF^Rm*4GZ4|her+ZN#);pyn3wEDX@y}G!0p@oS~OTh=9mHOg6seKcl+PWs(gM(0BC+aTyaO$F|csMCp<Vm2I+&6u?v+^8K~eJefW%4|gGA7-k7y
FdicH<ZkjnuWtk(0E8@)$@I2a`m`0GzUJ+ozi8Q#Y4k1efXaN;f}11os1H<w5?4NM&#6*uG}l^SHmc^^Qt|QWeyP6UVOBq9!&=yUM}9rNc)jPO@+Jvp=1QzfdGss(KUAhd41)mfxx6X}C8(q{808YEUVsG$WjoJ}{(PO*TdF^H-Ft3)+Nh{+87<{)c{H~xMPpu)ia4AlFjxpZ8*hxFQO>EqSQRS3I9Cdf0>VO>pN+{_wXYL7kg68oaYZtTNX8L7YiPnVgeJL8yJ_)<+-{gi4jceQK4vL9^jyCpF@-htZOR62W#Lns<->4qrtqnhBXwf|%nE}XD#<{(icZT-<l&#@n_byymr^cUv;>c$Lv4#l!a%;i^!V-1Pno68u|bP76V|s{kw;b5yDrNqpLnbXWg7JYC1Mr%rZi%Iv^M+EbzYv5M)gV_C?ZEH6clZuByrN}D^a@KNIh3<3-55gKW%T-8!=}vQ`WkBr%9LFpzknEFUdX=i_^3?y11G~t2U54QJeP5E``30xzYBt(tDUb_4XcI!O<}F59=7}^PSA_O0R}M;=6Fk0#$fbBU5N9m?n!>G)*$0B)XNi_wXAujvKcWcT-Aj{t#0?X$X>RO#>PY;^$g$Gm8an+sub`-yDIZO0y!f;*oJ2u5#PjM`Ob1!DG{S`0a?JN_nfl8kKY)e5K)s$C(tq3qV>qk|M1b>WUU*Y8Kt@VDNp*SJwaFB57<05L0wB
&F8{+VocbFlscNV%37#`&hSI+rft}XufX>x#GM+<;*2COkkoFmfiVB79*?N`EEMlmXZ^@pI2330P@!AkJFe_b0(yjlvHY^1(S3WO8g3k*atC%}j}?@r8%i$9*tX9(R5D2rxOf%=PSn`VZ%C8#=iibm+&}mc6eEFt46wYzgdt2vXh=+V6s6I)!HKHbljC|F0dj7!FngyDuDI?Ja^5&4EllpbNdlb>*@Ex1c>qLD@`BWano7wQ_?=BDXpqB3<<efJqBCx!cO|meHK?=3vX-Ju6)ARZ{84yA98dWn0qh(sC=h8M2}rtKrBnnba3C|;3(ex<5$d~&hkE9?E>RNkggii+m3z%`IuSgsraOg~A@v3zDnLH(OB=wLOj@<DvIhekkU+6C^K(G>jalQ;4R?ba3%+zxh|6<igeVVjRG~MYe}UP(>9}wco&jKL^<sI8GSxR@vSMs`x)d#ZG?+vLp0IK`kZH0tJZy$D>e_Thi36|cApB<sJNDW!krZ@&^n6}0zJ$v>jKLQ=0K@*^;Gl#w%4JVNdC%gP^3V*WX(9$^Mnqf&S^Q)9*-V&xmsMort=v@&fH!LeswZPG({xD@oD+eZi9eiA3hbT%&>v^$6FRSq89ppuB9ak7Din0DLx9TLL_m?aurrY|z6ybw#8Emn0lgP0x;w;h=siE=suBCd_I$<fD9H4H^Ev#nN9&%%mQ43PG|q3o$<yMXwTA8USBuV7(1Q!^
HvCWdmTdBLA(fn5iVlkTB!fxf9oN5o7)vh~;`1BJKt%NQ0znQC2^pLQXp@zMvFTKcUKW-(;)c*is%lp|8W9ekXjuO{*u_gArS(aXW82aEfTKi~Bz-5iyh)xE>O|q4pX_u*>1X};bQa_G)nQxE0TIq+=R!^-!<8QTQN<SlO^H%oi|!1AT3s)$myMU~_PiE+k*D9KP69#qs9YXgrUbkf3@cFXUV%d0Krd@Qc5sAX8#<SylgQKIkP?UK!$3FSl)!3*4rm2BMSOfI?l^T1Dbi0`t`7Bs$3ViM+~ZDu8#$gEe9_4sJH}=?VPIf7EHiL27QQ-C#mv3$e6XAz0|O<7<-JYNb2ij@lAIPR^tr-}&??*5!biVkEk9o52h;iCnGlp_Gt9z36l7qL*MeWHdo6E2`x3dSm7RI{Rl0cceOIxqG(^i*-8AUFtD8#u3PfXk3NMYR1vMPlxH?GlSN{BO(@FNZ+)qFG(3?X?CdM2bGRZqh(OL+(V&M#|H0uz11xS<Kr670133>UB8Tw9pt9-P9x+`!vv^_~JmDvposZTCfD*g`Y?+x@8tYwuL72Tt-if}j>aU00#e2)<TMHCD4JR32dg@EpPPS<7&r^%^)+dVBdao6{C*iQOXm?JkNQ-Pym96<T|kMWYpAa&q)tsKS`FjewF%}qjZ;CMX$TvO#b<>7R7^74RRe%;_qDXbnqw>%Wit2y^|mV6u9kVNe#bAsh_ANt#q
AHX-v<vqhkzedA%@{ia3GwqYr%>|f_52~CKM~<}aNVXQ%_*Gpyt<xobPIs<uL51k!4BTACbrFKSTXwS?g`x`yt@AC`1qLO~JmN=m*F}z6V)}RQzh1BNU*)?Bc(f2vQ($=Ns88PSlBTUnJt&ZE;P!iFJ-n;g{NRm025q-w^VH+_tB2{Hh{dq*Da8e)JkNm{Fi~@d=hBvBYUMB)-$(6!rSdX4VVbi&GJ6l;q%|j1>J&$!mL%?OUzJAe^L|2U1N6D$(Q{cKmQ{-ae5SC6Z^CTi4RUCGV~DaWN5O7ibhaIY_#0hH@{OwSz@G6Or|E?;OgdP)mGz5!6{Y$HSvL*>5=OvX>Al(xyuH}jeX`db(j`;~ar4_>!4v*$XI#F^9Y`rq`lsT_OLWRc1&c{)uX!25C}AA8Yk6FHRxFz`(NW-1^%&Pqwar|a2gLbtA5;>#5WW7}-^;@=LP4ndq<L_fX)@<3c9!RMv2#*)e9U2F&?nvyC70>dUS-?CRhn8f^^Krl7tnZ|C9{%?tiJG5P~t|h+2rV`ubLWmmtlYtW~9UM;hz5Wm+;C&5}|ggZQMtD_!^(+i`mHoEd{LfGT~VhN&GBg)M}rm*#*R=BI00Q%DF?XDQl=%j7Zm$JJU3Bb2kJ(una!-wd1ir30AfLjYrznz2oo!9uGboB*LM66bukC!zh_UKFc#9xLeRxe2z7G7TZgA@W(ZJ4L<1_L6^w8b17V|F0d}<
7gBpCdiIlh0Ib0e#)UgPv#hSjbPqT56Gb2F5$MWMEH$PLWCsK3aX&B^<pCQCw5wNA=TBbIftqjJB{Ew{Q%Uikt@!*aEU-VtB_i7$J~4;^v*mI4YPpR_;ImjKDsW(n0C<EK%n?qP(!Y%}KWFy-?Qizd4+TJ?`>;X9(Sx3f=>5qesUoK6w1tg9Z+hN0yYgx5!i`?#Pd;l5unk9RXOR2N3@RFmoW=IPWHe>)DP*AjZvmu~iZ$s^BXtjqCPrU$IV(}zLJ8716TW3nds(u$;~6~VZONr)fE$8x;#<rxhOr0g>A5-rCs#*w*$*5`g|6j&E<a;M(p%N#kpaC+><pVP-t3KO=-#veA&YqpS~nIYNguu?WB07ME+%W+OhyZ)2)W1#xLM;klH_jABo5{vjz4xwn0jh|Kqe3FHhoku;T%{|{Bj88;jds|7#?ZR9#s&vIS~+yHmPj_T^P!@{nnV1){!dB5~b39!$oia*K>41*ewUwO+pw3ZPC-{=Y|gq?F<kpL{+{#-l(uiw8X)w4Xj6EnP_YrQugsN#E+P3X&lMny}NdUEzspC$23UuQkMgmO5tMMO85dVpHzz-?Bx?yiERiD?1vNhMfQGD=Y{c0)f@K1QoVEI*>3s{rxxy<yDpPwXjLaA>r9MSe`dM3dzTrVA|Yl?IomiZ7LVYtAntUTn~y(^<ip9k1SHjz1RbA*`%EP|I@k45uT}|Awz`+mrzHX<+YU${
Jyx_Lcd*N0WU$~qRDJ056Qfh7b4q)Sm3FyTHD;ZixmA)Q`}AH@Ys*Z%y54%ENW~Gnw2RskfZsHFPF8rwMov8&JxckLUpH!vo7R}7=PsnBxFK3ZxISnch(CJdIzv{!2sHTTIRKaZAKW_QzoEno^<wD{6FelsJ%o)PmEGjjU+egABF!*Is8>!&l53Xq_Km2g63MO;h|^u~zLh!bm$deZrmhwRK^2JaA^`N_$CihEvy{#qRWrx(<wW>w)GL;?qzbvS@WXSQ1X?%5wBDB6_;O-8X!gTZddqsoL1y4qQ9HMQ^)qlp(F&jmc5U*>%ErO~KWMCEjjwA*zG*7N@*BaDahkA(Zd@F>K8l>C_fq-GK<ZH>hOEk!NMEPan{_Ldwrxb;E(!l~x3%f;>9udai24o$yzfqr%d<|(T?a{~Lsv2~8TG5!g#WLmZh%<f6F1Ct|6Jg0&9&k>$JqnrUGJFU4@O8}MO*TXduoAH2p#D?yXZi&@S$D}0ANhlF<WR`W4P{75{rijZ4xwKd&hP0-Lj}hIB=LOqZT*VF3AdHiee_nV#|BOx21#*Gx~XbTx_2YNv!YnJufDaweD2PnHdzgu!92H){_mb`7O`&gjcl?jJm7dTiZ%TyCzkc{dkC&{K($^eS82KPQUWlgZhXpMqMeq^UTdPL2ZkKtpD^xdsCW`gFr2(pAGJng7_*KLf#F4N{*pbJMnBtq>Qrdz~}Qa7G-kmf}@;b
Jd#!YA0|$|KDQ^HlPbUyY<&#za2$}C%|-rzoM6#olM;yOm}@%?jE773(q1HZW+kt9y3pBUB#>gPT!IHY#PHR?lB_j(-qMt!YWX+iNSpg>E3028-6<^FvCOKEPy;RUEAWpLJmS5F>XvQ8yBPE2&ZUu1y>P=@U+8U1vRR77nbH-Li=PyHmO5c%-mW9(D;e>OJzaH*a3U4-+P9TQ0i1#C5`_)fvgsl2(GJu;VIil<G+Kp7kB8-_Z<1+;i9da>BGMtjV1skGBw-iPbAN9g&#STAiErlP(Pl^2<NE1(F!3^il@gb8e7oiH^=gNk8AJk{c6r&?O!Z(F79%gRqC~%Uw$F%4)y8+XY{X<ay{{o<Q2apaX_z<DP=?WN9p0A+P_~o$GhP-QcY0rRsrl;ukI`G0Guf}JJsa+27^N^QJb!~r-EyfBYH^{bd*3#Gwy*Fae_TT*DS@dY1sajj7w$r4(zPu1$wjcF?7SwKu1+#i)^`6vcg!amIEZ>+^_QYmdPq{!s&e3LKh?6Mx#>G+a_M00yT^3}I+B0y7K_*-fk&L{V}vY+?qQXRAz&92Pp%s)j|Mve*00%=<-(};Y!^jwPfuttDx*s=FpX|p!h7R}HClKdEZR>ao0DVK8F08*$%R8EYB&B77|rb0S!H=`(V6|YVB8)3)1F*B;YpO8GYzL@PX*VS2od<;wkk4Lp?B*dX9SzT^qLxhgAnuQc!22?m+Bd+2W7Ir
KA4nMbp{}kJ4KqzYyVEzEpQRLv3mY9ia8+XJh$dlcn~t`u5^=&G>W8OwEq_#AW(a*^l(zI9eQAAFrd!j!u^3uGsm>$F0)sXMN&HHL-*uGSqBZ&mrCMApsf#roQ%INl|*$4qNEivR_iDWQdE0*#H*i-U_t`Ij{yBxd5|!Rf)NapTlxeTb(|2jKS1e%SaZin(-O4fUDYy%oCehCF$%fKR>_p_#+SAA9IAL8R&{fkkqo&o(dVG+nua2MOSQ;XYPyzjK_|D|#sJNDCtUy=ehlE0zk!ubsYZ0});O{9C+9xPghy%5%#fSXvf-UV1Mw0%zVoOT2Nw~dTn|KSC5=M}cE`;febejlY7roTy&}WMuSDU5+dV(kxpwnebLjnM)`(8(`XVcw1<t@99hu<mh&O>1LkXSD)Y9fz^wdxMyyQ9gN@=mutccip7$U_&!TYZM{LZb8!cG3FqTF=Ne1(OvN?C{EwA$1_#M!?gV%XT3cDBwQr0kK#A5M8kqd^U6V5f$9EQ|kT*<7y*ZiS||j17bUJZ`ZXA|tWWco3#~VEsv;nF^q15tMlM(9Yd0&b|6Ox@8M)-UV{kXZ#S_AH@k({A*3}S}@I@2<&$4`J_hiOi}JuL>I+Y*m~1A6ZWnrTL!$o20cR$AuoQTW;W}yop%>r^^e<j{m>kPvKH0r<=ETt-qj1n|9gZn`N}@c<Z5w8$TV4E^2@Y3F~?%b$!-{FzE3$?D^H8T
K;mBv0}~jRPgEDFA6^5tFLDScoU-e2#7P$T9~>0naG$uYd(L0KkFX*tW+p2S*mOmk4Iq9WFaeghH1*J1x~?r%(b|50OME?5RLA?fj}xWrAioi6>y8?Ha_Kryr&4fFzDX3pNe(m*)8EM=ejqGnAc7&t^W_Wt)?OgpTKca6`Vy3pA}nDj)W;c$Qg*XhKA)Ye@Hg%DKikCql8bS1NCbTQ^ukp(f{c{AznMlQHK@O!MUh8(hHbfc+$^izJg5$ZwpK2S4oBnI0qaVfaQYCNHeCVGtJ3RsdP=Ouk<1V#kM2Z)gO>Bl@qA&lg5awX>}Z!6boN8wsK9-m_`+<|J-|SWT6Z3wz0(*!m9c66`+gKwO{kxjitWpblno%+;ZDEmd#7q#YlkjCee4pmT>m9(BtqLR(>C{g<E%{HJ~g6g03u77<}LB|2K~0Q+^G5jR{AqQEG>FMf}Q=}n7ifdN!_mbzTj!X7cw8UiYblkXBoo(KJux#EpyirL3r-LUE8%ha8>G*a~YB&rS2E8VFrUDF3VJU2uPm$J3!!pXl_R6jPfY(s{R2xqh<3^C(l~1)_TmjR1q4{=Vs#J=+asFOW(o9t%6KyUS;shv=^;K?W3cX%}zUC+ro^%!|~npUS72!oPY4hHyOY5T?@y)d^(7k`ycGzlN`P@r??i13N3BB5pgYA6mi-Y#jiNmbFKzUMp62y`%UAsWvng*-s7CqA>g~GV~Yz|QOc8&
*}z=ZYfW>$zO){P2Z`>Xl+}m@2+=5i4OKI0&A0;6`68+Yz3jYWhS!$QL4Lg?+#w>5S-2n?nM)TWgCAXttI^MES0O;x$oe-7xP%I<)DS>@F>X`I9>n5f<B#jrg3i@+tY$IGiO~V*cN8Jg959BHM4kCL(_E<&*`N}sDan%%D?#yB7qGFm96KP6Ow0&T`mUXIc!X{OC>$NMe<esa5P7YB3rk#Tb8bekqqVyw(R*etLiuORwjbd^5vCWl5qQ<9;Vbe0`rkPh5urG3pHUBZ%M`_@z|cE5bH`Z?RuQo3#H9H0k}BC?KOVm%k=18TY{(F>h=FPMmx#>lhw8aP^I6C1IrJ+|YIi>E8*MCvngdnP!gU{2@Q)HY>C0b?PhkDA0Fb^<L0{1Jh4N*_{*|*ecSGuu4#Sbo{Ty4u&O#apyk2$m77@h=2k22H6>KETMPs#^;MWZu*<=N~O1ymEoFJ<pvPPhBxmMDjTG1)VV__ao{yPXRLC0TuTjWqxr{ZBxEj%)2sV&JNJC7JJ#w=&{|5LhGVy1IHp*a#0<V-jBwK~Ocx6`-Q1*&iqIHY^PrWc%O3izh>o4DR!cz1Ym-@R%Ibj))4F6+?IUGcpx@4da5zwM6U<KVaE1<sWB$i*M=D@|;-ws@GEZ;UNA<w03ZrB%0<$&H$h<o;nHfeC;>U8VfI_IduEXje?=Xu7&!g&_za0Sr@VC+b06l3U#Bre#pIW$|{wg<pzU
Ax<umU&FOoYjE#~VKFxONgwaJxcz;+7~1r}ui@obhRFwtJRZ)E>dtcqp6}g@6jdOxqf)Zx3-BJybKMI96`t@^jVy^rU{I@=?3bnjN0RIAX|X)N!_tSpPlFT*WuO}OuQ&g{D&^NO+!(OZ{sI?9%2VFg1HqQ%CWeB8Na(8Nf~uugdOh5zX(;G+od_LFIX`UX&czh^4eOk5=j^)OoC7*>&nz+g$@ObH4&~h#ZbTKAs2L2R4zzUdvjjJ_V6xIGZBrATk(?j#-Qg0!DQS2O0t8{MQ)lFtNp)Q$=Qk(u22lA%?+e~&Lw0rMsH~*OOaElU6G9vvlYUutlU+)bvu?T|=5#x3(CJFI`mY)9<liyAP&WGy&&gPg`H8G@wr0;MO|a{M=PRmUQzIYnP2z8-5(V=302;CfO1pIKG}CuAo^{;gHIyK>io#i$t=jZS;O`i`y*FUx>auW%)Hz18ezJ)&R`9i^klc9aj34u&L>fWrHDYLwL%$vFSq-net3*mW!83UccN6u2H*Z&=!_W2ju(_+zgh9yW)8PZdntxXVCnuCJ?b=#05RjvYgCZKr4qhVYVH9K#O4I%0a?3f}F}R?yM;*yB8rq)uuSJ0d<u@1vK-e4b7uknJ%8L%xSb%C=qOv@1H?tMjFfKSaj?loBTH{CxnvqIej69RiwhVm`=dH}){&?WwB^*CW233@D>$!}{7f|-U#gEc=DDGo9(E@R(y5jj{4q;4u
in=4J@ET5f*BVdh+K+MfLm1VUd)dE*t`e)*oyk7pFV6R036r7g8O(IgNP?AiI!->HXi!ApG`C5TO2)Wgi?mEWIS<+Pma-mAdi$|6K?3t-bEpmaIYEk59f32WO6sE?!(vs$dud#1={mH!<5+M4V1Od^z_#JxQpx-*u331cN+fOEvmKy-cmjNS=H(Wp;}5O%kDu<5halGO_BEd%{21hW9?U3IZCE=nbH(yJYN(z#`O0`RSAGIT>L%Gp6)&SQ8|14z0uGX=@d2qhr1yZ|+^faiJmwJCaRU|Hp)7u<c~eH<V05J-1DrpAN@^);C65kQfVU+0mB=y9TcOF%wqUjn2G&SeEX`y0X=*L}MIT%`8Nrv7To%4wNLOUHEXV(2*3AS^;tj{t|CC7Sk3!SFaE~nT$~o+r!5OCh*`0gzl$Ub*^ASb9W`{Bl#u`qm(Zxhr^t6Tb#S7VP8M*;_6TzW`f_<5Q6hVzvkR$nEfu|FlSmx3oxG_;#Y5q0j^KyJ@K@{qRQth9Ov=_(POt*49DmfK<WO`vgSX%Hwsq^Aaqs1e%1t2>$H@D%Hi)U{-rig1^psbD1R8$SA9_zMV&)71Cq>soF)|uvzP_ghzOVvwAj=JU@Ve}fU4WPQMHpFltT!Y^FBY<*_Ga={!Wg^|fBPn`zCuMI3Dv{Ii80DV#g(B)!r~S#(LkC{6j<Sy2jq&fojxHOS2hUp{5w~4JNb6@LG8&*&3AfDN
(AINf1xCG&(j50BpoFP+4=l}M{9my8+odw(uuAFMD%he)qouI9edoPguU)cS-R|@Ekmg|Byiwf%hPq!G5DXIL29$F<R>MWIVw_dDr=C1fSP&lUwBC&8EEhS?ym2fY@o*;<`k>U^F*5`}5V0Y_zn#RAgiZOE4F0|fhR7W3Y>a0G$rTmN-ka%Vl>ycKk5Lp@`Z#cJB}juKX;{@@Q}6Bgu;O7n-JS6IxXuzuLDpHhO5XrM=7`Kz3RR@UF>fUEN6+D1*DP>-6lDQFwe~7Ck66sOX4j3{P~fDkTR}~b{js`X^DR5T_{W;H-U~PF0iR!PAbT*xmXQ|3m&Px62FY=o2i$L`^=@QZttNmZvFwo#9YbCXDXD0#hH3s%zpg;HRSfc_D3RXjT*k;Z^Mg&vNBG0k$p8n5{~pwL971<lNq$9X63))K7`dh8lapZiWWoBAl8dDrtY;nr*|x;*!VsDN`oYi|I+%<VrAF7A9b})u-j!eq`qGI6xSA$B^sPOc*z8=UOfa7vbwQc`_!en>S!tNrS%IG-Wc_}9WRZUXJtkE%_TRq}S~CifczX>RxBPoya2UfoT!nUT@-&hlZYbTTjV8iY1Mpf)xQh2#i}tdvckHJgD%u~}Qje49HiFBxZ|&*md)6p7&d5~HmQwjcHJx>?K5a9o6JNYSOCH^X$S?Wa>r-4y;s4YnSgsV<+Cz*Sp+-7|q`{6e@Neg9jjVfsf^Q#*uzsNo
z!416W>#;K*^}m}E)-79wkycU+-Ho=z8(lTLhkAy%}ooyWk9ZoCe9QA{{^F})jePD&fkJ=X||@ncx6lagii}|?Ze69$#v2rWGxUdkl$&2v?3GqieH0euhD(lir^g=@I{zvfQIi4xmnw#`M4!~3ll14gN!?lS<seKxUt`)3p(aNadva82n@Rk1-HY1$yOUmuSX*p0uzn<ELm0v2sMzLee?X^hu0t@;{{LZ;a%qcP*!Z~JGZEh93LY?qCAy=vhb3RN}%0G&)FF+tMwjC3F<knXaKt`lMw1bz2cF=o{BR+xZNCLiaFkM={-)Ch&e#Ih<=j-1oF}K%<Br_qTw)y1BpKJ)~H?s0oM4ipO0u^IHu4a`ptbvKad?WV8Jg6q+z^){5M=bvw{dnDAeD_E+Afu+(h^sZ_9gahDAkH+02e)LxqQ@%Ij8ha%`~R0nKl`X+$zadqmFgZ$4YR0WBn%b7V;l^=$`W@vM7n(N@6)imNzxj6`B?LN$*Kq+^tmVmo)B8Neyk-?LFJYg;-?$4I7{Ga|?mdaFVo6mkon5fjDBH+OKVta5lZMEW9{3n^VoVtdCl#_XtadLTcQY9t$ZSNF`aPVtdVMwKEn(%%mH1EV3%1`^pE#=_Xs5nNpY)HuiW_b4%U?DN`{I9_W^$*fsd!?&i!F2H?=gQ(fFaPjy3Q$`}=uyw;EPqb!oU84O>IA&I`i<dTIxKcuuIfJ{xko)AuXT~1H
<A3u@B)}sVsP0dFpBJ<UYVKU>>J>xz1|Dga?<1e#p~wNM$1VC;QxyRxPsLGL^C)Orr|j&&B`^rd%=y9v_)xiH2QBO5EfV5|`s}i~Q{)M@1|3np!PDNkHukEdM25Pq=K3oHo|`4;3|oV**61m0*NRZ0LKGRhST2}(?!c?tw1tIz<056m>88xPUo|wWzZfHmA5TrdVSNh14WHdQiEIfZ*KI7(J=B*M8%cY8!kVNS)zF(uMmh_hH+upGB~6W=T0$tA<x_m~)G;8cJcXH~B`L^-JMY~}NWEO4H-7M4Hi@OX27}bu75latE6F1_5JhEN1}LOw&`W{M*_Tr<rsBIegX<^hbw#8reJ8d2gh=O%-K^xIvKj-bDw3WUQ-gCJf9*N@$4w~!zZL!*ATAj9Xr-p=SaI=BSFwFl5y@nEA}iy}$TF#A%*zK^E$#tNpkJXQ^Na}kO3L;D{o?0vr2W*ErK6E=mij(kt%$H8Su<sj_FVy15LSoQV%?LTTn5#G$A6FS_gh*a_KM^$v>aq~H0+={w8J)-vIz|vKw>J`<o&?pVlc%UegACXHpxCis@ebvP6bVQcT}%hv0x@SE(N;!@QI2>?Ttfg$aq>qYJY}&ZjvG!&PDTKmT@bUFh7Jn3)J%r_D98NArommilB-Zv+f0^EPt9pKwjc3n(qp|Ut-~#SBER!mTVbM4AbHjIqLXg42-RByNwkyUV~Q`kkI7i6MopbY~gXs
c`+z_l)KWdpS!b7|1|AXy`6(KdfP95QgF2xNY3NH$6>rda-)<!EH_UloiP{Z*S}TdbH^2w3ih}7;K4PI?(SC!25eb>g?c5J5uf}oL}uCL&Bb+8C&fj)<l%BX2xe`7oY`^UaVF)*02`pWCSn}TSF!&0;_no2`iv0bU%h82`q9ng4gyz1)mfVfPk>3RHAqH~9o3E-)eaQX0n7@{ztEe*LzgqJ&0kOX|Hd&y1uT1Qy+W*tQcVfTEC8TyiRwmx()S67G)i<<uA|E;bF37AC{S~N)$K%@;b!ybDAhjztFy*$9A$HVeW<hl*@Ty^#_Ow^wW*w?6k`rIp||qI>yjv`82l$p!}7c?QHG|{Rb~+TMPvMy(5Kc<hE|)PiHo(kt<GK7f>)u=7J6{58z72vX5jh$zMsv8Q=s%MeiCj>m)Ie)E79x{=?yruW9;KI!7`Zt&+^zgrsC0**ABzq_YE}4&MfqE@gvmm8I)Js2u0hYwD)LBNpLQ{pSpU`ej<KDJCvL{mpk?+#Bw}lGEw=SRl(`e?Zr%eLH6UyNgbLxv_7_u=H}xWJX*5%r6|pi*>&jp&vqOZinF8l5maE!F<LIYR*RRH8Zl_HBj-i!W0!18^&NQ!A~ymVSJ0E0SXGB;E6<y*aQchr?ol>e@<zak1f=)s?y0BT0rX4msYg;jK=S#E$NY8iJ|hOJ|360KSZ7E=(;L2a!&c%}5u;>;2Jf8en79E>4wk11
T-p;c_+oM5t9Tw>sVVWt_l>_>kspr;rjAl;i00AW%iuOQ<5FQk1DZW{JVw}aTDgBuN#ohxT8yk(#V#wUyjtdM1xBF5cq1$4+>7MMjXxy#Ji=RE0dO4q<=p8xTuvNzWm4Bvy+ttAQ^}8%KZ3%O>@Ha(wIR4!FD6E{@?eOT=z%pQF_gB0N<=$xMKqKE)JZGp_xpV7fQy7alA$q$2s0oNOG;OT+^Cm^ehhkD^xELP&MbsVkhh$k6|-HP)|ke1Fx}T|_PJ6*K^P|e`*~o9RkWCAiP43Pv!h;`M}>^#qQa81eL7wz8?vvU_wmHPAXrQ<$+45wBhMC*I$kV`v?_}!GCDh5zDGqbESAjoO-ei@j*b_JvZ236@bGlqOrEIL158XL6|g~8!wru~DZj^mNy|N%^4UuEyZgPN@&(K)`ny(h<e;7V%_3uOjyEAqaCZfOV+IuQ|DMb5af16#-|Gy7(!yMR_edtw$ip8Ik!A=kmuB1iH)=M2n*C6}UV%L$h^g)2pj!NT4mXL*i2Pq7N`-QMh7L&s|4PtVt6OEXWt4x%S{+8}+(Bnpq76;gpsyy{0ZOlRdcB<08?YoEdPR6qK4qR5fUFJ)fn#j-EW@Z*z;(AwKZ2`09eM`DTQykOZ>}1ocP>9Qv*@>1NBXjK0+~mol<GHNF%N7WR9QCFmWT9!`hW#Z+WIw{T{w}C;p3r4I{zP+evMR&;fFs-1g!4_XlYW&kld#G
>l3h4gm27)xh`G4TyuQw)Y1B80{1Sf*f@*$a@4k30nwB1(|N=dvgNO>AEUu-mML`fD2pewl9#4gjK=h$?8IiLenYVa4e0ZwftFO<(FeCx){~zbq0vhYL;AB-4d_~nbzo@SLJ$-_aI|aq_{zLHM@c%#L4}(T3ci-mVoRG>iBL`E`JJu*_tnAw^+OyN=|^vmtJq9|mMv$LvUT8UCo9Z;@=2uEBeq_4jSqrCpS~W3D=m%J47pT3lPSdu5B+(iNKM|s{T?<~wKysXg1OuAGvUzvvuVlg>J&fR-<%$#Hj*RPk7-mF`72rqJvzWcUuXoSNn9BWW9U}&N3$JzhNf0tgMG{(NF&~=3kZCUsgThL!N#9{XW8?j<jFqWc^}f9V>-eS|4zG2!_$7Yuz<2H5^XB!s@{c5Xl_$Qb=Zgl-_6Smz!FT2c<UsAFA%Cy+|hXG&a$IPWtVGKTZK;M@Y&LfwAm+2`VJ!yP3q-b1^W_)T(9%4N%ez;G<=Z8aNnp76!QW(D~>X76$+XjR#vCUVSNqfH?vphwFC)4+L~5%b<tpq+n?;YbIDCeyJzOMF-2=(rIW--kZIv#rv3t86m-LC_XxRk_QAZNmX=LgDKyf6pzb*e3^$xYi18o~K@u$@B0&t`HhaQd>n9b-dA<g*Qs24(<+*=+otl;6aAuv?4Hn;?QQft;ot1Co)QpGU<m4tf)F8@fY(lz<VwxZ8az;l`O`#{x=<tcj
6N%RtAsoOds2PVV`82@O_lQZzD};TtUt*N@rGE9x95B)coc+Ls%94#RZayuHlq`)vr^sP5HWNx1(a|Q`mD3G|CDMTya|9lP%r~H7%!Ux1Q0<l)5fST)If9RO-U2Ed64r3?XsP;e4gWcD7DewZFsV~U!Lfc7If6$>(unB-%7d+}W&lxme?ecYVF9IuH}(`aEDW%Zw6lob3t}m9-1X+-4iSWLdv?_J2`lf+^uQ@H69X5S1n}c-^(t=E3@S(e%=Una^T~3zzAP*3Q^{2lMryc)KS-DC!k<@P*_3f~qa+@LPC6-&d<-gFvhl;l2j*|1QxgKD>Z!h)^c($H4juwsP=5N^s;_H0m72sw6yxyFJMH5mgr>cJ>_IE8VFKg5DnS5*inEpTfiIcC*wL4UjOvlfWl_=r%blOQPLoSea1h+Gz`^&j$vGzx$+)J?(b>qab4CjR)fV`(uMh>m^8U5V(fvZsWbt^0LP@x&pYi38VCM-@J9+#U;lZ+*qaj^QT=}r3P7@p_Eu(TLKS%PPFE8SY)84ti8{`-euHN0~6XYn8Z?VQx8lrX>p#GAA;J9p7l|Se6q5ND16t&|K8AFo#e05KC!Q^i1Pj^|0cp>96K?wQ#)=_(7r}7aF&s-SuZ2P??Sw!)5JFv#C!yEox=b#3~emB>4DyH#<alW2^g2Q&UMd+VBC#x%kFvv*$=1EP}+<C1U#m>-gN$wp~)l{tM)gVz+*9_5P
3?Ko+nuk}3W{1Q-NbF^PA3Xm7u|Yt%lzC)k0S-T~L$!xcJpUl=?|MBw)1V=`Z8hKoduvGt9BRyyT6{%nz*Y>IA<vm6-=F;TK#N*qoI2o?FI@IPvXqw%<Hm>=ZBPOdimT-YL$*G(I%hL_7;yuYJw?@_od!;^F8SXe6C?56qbPD`)uEs>bf=lRhaP4=@=8P~N^bUaE*hJ8^<z>Qp~?-776@EMZ<aBJr?PHk79h}whZ04BBqTtCkJ(01vwA+~al!VecA&hKA(XK*mfbGPflpDT7QsCSw`KUoJ{Y;%nk+&XXl2=A=of^_CCGoTLV{MOWu%wcwQ(F=i+KJoq#rC}t8JRo+=F8p<~_+j?ac!NHG!aOrN<5<#)3SIqi(p8iYx8Pb6*Y4_IW-8)BIt)1IDI--aT(vLF`0Xr}zmIqI75^DT2@doLZ(fKV9w%CPMLY%c8cj+L;T%-y`e@`;o+0TVL&n8%eB<d<jxvR&H|qw)^ATtjs2HrVY$KXOR*^tntLy!9GsyWOby`uFT|bYh}#&>*Hz@%}tk_-jJ~f^K@m-)vjLOYsM?j*A-FW@Xp)t*9VenP*p<VajqI-OcZkw%{KQ390k5D^TFcuFy<faic@^U<EWvAARwS&g$Tc>via?A|1Gw9rwTK2PF(mf=&_>u&)0kPy2ZU9qJZ$>{nzX!lRK+seg{$sI2-ZbFMv}SJ3hPAA)N!IwhyK2aRgqmbSM`YvzsUl
+qvQTXTAga&U_F-YO(y+nZU+NL#5ORj9SG0D1hrPC_?IJ#D_0CRrE^fw55D|hll}zqu8#;>Dw_1V1CCRVR>XQ|8h;GiybeF#g4B@zQS7ac&W8vVi0b*2pk2_{fsZ#ksd+mtYbkHS(nk~mv>w{pz3P&lhb`DN*lM5z5<Ku>LNU)vC3PP`e{e8tzh~0g2e?LGIVVJ`PLHdJv#$s$+}(eUFq%db4SD^iXi*E2Z3h-6X-<WFPx3!pNVX9gD57u0x(TK8&dx#jhsmBQ?d#Tee~%Ujd$+Ljp5NkBSqX;84-q&v5*R`>E0`9S2Rlr3CEpwt_XL8a}3vLj;+RuWGreAr+JbK8%2@Fof@f<k@Qe!oh5k8$*klH7vR&>HEc}mQ~L`o@Y<jw@<ghU0&VphgA^ePz|N<8wGH~ILH;f5Sb%HB*B~1-f1?owQ9k=aU)*Z$@yt68NnQ`6z(EVxKJ%YE{^cnbn!+i0QT@JLPQJrlIMTFP>H^FPlh149fbc0%iJo*||JE*89(w7Htb9<@fUQy3J0%9jH^Fl*1}+WuI!uGpAH+X4Ivb>8=|`=l;Y7<Rx6UA1mha&qoVp;Dx8>!!IRRCy5Fcs<W7|j%dnjb2`a-NPHz4W*f4U2q+nzsE!q&_Z$Cjmmc!$H*hJoawcGKdD+TxfJcQR*^*x4Do;4%%XR$M5}Vtuz?vkb<du->X(<7+ymqH@Tdo+63|E;vTHIwE$f71J0}
on8;E&1k{^vQ{4iNmgnECI?_mwV+%WLJ0|8)83tedL44)&bR;k&x8SnW8-i8d{kd<61(=I97#~HnA6)swCPiu{KzE%A3ib0HxI6^S*YuXZ=$RW@N$q1rJzG<E_gpiMyRCF=g7sj(!hvK3zG!i705rAYr1{op>-#uP}Tnz;W#aC#G&;#hXh?$uh4x#z|01v)w6}pT>bl156>JA{t>Et<$>#G*h=k(&AXhG!NVIXjbbu^fHZrXedZ?-&FxoHwDl}ibK1Q9EpVO^J`trw)uk$PTHLtik>t|V1T9CFd-P#K2Cx~6h|dEH;*-NuH9v6CzjIR-<qF9#h<GD~1zxa$04y)P42B-)ht%Owv}A!TQ<W715Dmk90EU5HlfhXV<B21$bi38~8lca!l^(t%jfvfH+r+mn{x%WQ$W(uW^@!H^rnvNi<0(qAJYcsyC^vXjFIsNi7j-Ny#8BWF!->uuvi43W9OD1-uzv%8vNVT-t>f?%!{*&kO;T4(^$<G<tcX!Ql5<1cpXQc~@sS&f<FZ{lBrbX#Ok=)eJ3w~rgQqyxyNu^8guVE>)7<+n1qDe}SSQ=#kU=%+-r{Lmqf;S+C#<_WKJNo9w0oOMb;j7ARJYA?#pMm4r@ISS?LlfYEL*|{AG?d}gb_`E%?Qk;!<M-%X@1XDGj^Wk7?H!1pYan1CBS#!$vRp2V)sUzma4qKyddphhk;tNLIMq9AAiUHt^`wno?&VZ
cGz=f02MEKx~K`Rq9sW9Tz4=5O)=J+R{KEuv%X*&1cE-f@FU4g{LUEI(8AnS)Ze&|b+9;zWMCTLn@ICu983;KC{*)-b*;T*1PO>oV4umRTVSLrENJU{U($P^1^uQF*02)cdi}7=yj54SEn6$yVOd@k8liW&9y}G%txYEPW5}A5<8gbTW3}gGzScMBZzE+BCAfuFUj9{P9Etb=QnOS#5oWPgWui{<C;7_zu`E;hVn}8Oak#TyH#WRdvm2aMIHDVk@MLcd-{ih+n$1M{g8G1SC(kdSfLHzZzdz9t)wp-&;07hzI$_3O=%9g~vf*z3sDZQs-5&mF5hCoR+|G2r)tVrPjd|vsq`d~0KS9kFM>=}H$wCTZJLH?S$Y;u7*w(Jr)J7o^HAc`Z9%yjwfQ}hQDatb`F$3lXv0~hWZ^4&6C>20R<a~7DT?@`8g0&NEOS8&m1;Z$1EpDgjij@$Zq*Ff-8sNmB-CiI!T=G2<-BoFdVJR-Ef`3SNYbydkyo;IuLGb?z7rssF_LHReuy;Lhs+z%FAuIlIQ;78n_|49bbHPucNtS3192Rf+Eg#vNv*XEow;0R-l=p;B+}DzpyO%7V^SnLrlZdbYI-WIEZYo~0Ou2En`ZGmoJ7Lfm8W9-&2!%KG;SAl1Mlc<SkpmD$L%k^F@?lSfEauB6P;Q!x|0fG|8{-Hm@e};LwSgKvKNY4y>t`I56>UyQ)H*so&8};$RH`~=
(9djoH8f!_y&S#Xwaf!O88U+HFoex+J9qjagZd2Vvi>mPShY36t4WV?s=wWEchm;OlvBYF2?EIb&Jc(h+%?kQ@uJ+ohZ>J2S}Nbp5nK~eb2|Tws;?dl)T9)6^Nv&O*kODDFd~vGEYRjK{rCvcB9zfikAad6t;TkNz{p6R2gYE_Oz}OAfB2OG*>C>2TW%JvB2OC<kqArSiEI>umJ~@c*J^!0GQq-k%<-)sdH3u8cgVIZ^2SxEK2w5cP_Nc^$*9zRWq3(+!u9rKUN$?v#w3p6xS-$rorgcgrdDw~$?7Y<N=ZOf3!z?}w1r?$E-FQu(Up|q)+yKdcw+FKzx{<u%aQU^>{d9Z-J^@Ak!X)>`*V4&Ea;A5V-vKxxBZu#uz$bojdf;@AB^*a1YceAy0M11fnz_o9Ts&<cbdfu<A=X4x&7T}XN9dg2>v~ck8b-m0ai1<u9zOJd_j%d%xO>tD6t$l=;sR{Mha@DJQdqQD~21%H(v%U(R;A4KF@15H}A#Cv6p9&#;qZpcDpWZOBxVE7jK0>EyWT9e1MK350M5dSZj3a%Tirv>U)nUgIdMBt`;*cjGbz^?dC3I+&T*<b#+yF9m-gxj=!eN#-jQ`KS@>#j2<-gl(sWA<W~@k3bX&yAY!Yw#EPwWEI?uCC>u<jxIyJuZs{m&*vxW=VdKX2(dB){XH;|H-`Y3R>_7=I-k+j^>@!x)@6d-ZiOGSF01o|zkAXJ!
n%yd|uwrT1Jzmyt&<VLX-;jdNZW{V;$$AZn>z3%|OO(}slp~t4eOjWbV0${8dSq`&*K$q%xMgbFhT4~!-g!a*3;W`vZ^1<-lTGF1CzmtLY#1b(Q?rkp%ty!%D#=3qU>xRAwP`n+nfn!s_8l0^lS&(s(E3+GTFag%!`3wSkSHAesfbF&P~RoH1HPbbV{dYeS`{pvX)*g{&+mFzq2qL?iE>*0hKEcU$-4b#_Go+I3py{6taRI!er4#DBh290Q>WNTT;<vxok?s}o+|4?qXs@`ClERUV*GK~cnAiNGOwSamD784s?wQVS5RUo*?+UyeBPFcIANHa1sIKNoi>M(txZG$3D7t4JnodO8-<P!#8XsVoeS3?YDQKQoJ@|WBd5qh2a9$D@k@<Egy90*9+H;Q#O-$u?xCvm2KS&W{W1FccJ2{P2BJM3Gp|I=J5n@-c8Q68Uxqkl=l6{-&n+XR%1F(^PHyoUrmrI@k8nt?7^o%ZRu;<d*xV^Dzq~+^ArWDj-XpAHEeD=Ly=7tdam%?oQYbVsVLmpUqaj~k-6Z@}-``6Pb)DiN+(NBaeXjqFa@{iOz<d{LyykCU%E+gO2LRRAC|+k2Fs~E)R^*Ujj<l_yzvGo$o6h8x(0By=y-hA@r#3ySaop0=vb(WrH~@6-J&Ny{vdTJTCki?~=;nsel3cs-$NcWpF&i=Jv-@z|7K9Uy`u(3tCc9Fw=LMorQhKFMUkg3I
B)_jZP*U0~dg<^U$OJegW_EK5#D(TE#DIf*eaqS<??XUmQd)2O^?p2E$sPby)<>HdAU@jN$<1c@Nxu09xHZe&^#v)?70kY#66N6QQldnjtOrq~JCC3f+PG#~ty`%^=F!NKJDq$1zcndDVJjT#stoU4w}Hk<@N}3}Y%}P|TY+o|e5>Mqx-_V~Hj(%y8Qctds-24v^pfWevKbWCns2dSkeF+A+swpnb5rXUbB^(7$!Q=~WL0?)8e}~CEy`D2uKvU+=W`P2ho{*c3mF_#*lZ8<xr3tX9homT{`X^hgrgUG6Kk<U-VpM{sS0q4q;kWZMxt$`xja+u-qmxSO8hD1;~2Bb+V{h!ZIpH{Z`W83-68s*)v{*IglbjAS{k!fjN}PJbX+85Ncu{v$<IW~Qr~YoQm7fSA>3sr^@nc6OOx!fIDMA@Q{(~+#l4AG=XoE4LwG}&;t<c3r2T%$uAZ4(Lga6Pt=^8{U!Vmg4Lt&7_R;J06ANslD9MLPGd@k&b*)H|8CE$ZSiJ1M5Z;}Oy_E-(Mf(3#lMrO=-Rru50{qV%XMEC3ml%J@zZxEup=xD|8gLhNU#d-&A`XC_y}XHv;&JkB>enB_b0p#`tgc#+;vY0pN|NQb@1i@zZMv?%cNRwWJEvgid~D8*>J=7S;Kax3u;8w|#rUW}az!#0@65={isw~#ES^p0JMK?3wTQ=Xg#nR$OJz`m2CHhrqYuDCxO!jyWgaLP
UcH&JJ@wD0l;lIVXY=qTU$mS;X~NQ%Yk$=1ukY94$j{O4j(wqf@6^o}+byNB+zjPmQJn;BMGvS6CB`RW4;L&i?H?TshA9mwtYs5f=@h~PGc!$}VqJ<+MFuW%y&9h_^X#dqr`1n!)ZuoStmY{_`ikPLfa%mX@b_RIhsYN+H#b<}J*n`3p-(!Y7ZEb}NFiz+eJ0UKfz9e}UD?KX#L(UFq27H$Rkc9$@yD*&Wkeft^4HLF_rR~2$imLB@9@T#BR^glE7eR{=u8Q6rm@;4AD_v~Yuyz^NJy0;GRN@KH2-McPg|g4g1%Y&*gb=ziZ{{LsJQ?b>9t8@KVDwF495Gf`Lv6ac34S)v3ad{5V7(O8<cl`Ur^fgm}w1MkKfXFFB+)A;QzC8BrJL6jrMCKIY#))w=D|bGJ*UsH0ljHBMCdn>oV6|KZ@Sq0I$)1%srT{`}p=Lr&=Y7Zd~0&>iLvvITDL-JhAnoH2*#pAcDL0L7tgpbnAk2m$3JXgUN!hS4Z&zSezrv;Us0_=&4WIt#a&f#|VFP{7Zq@754dL*rSeGPPrqp1oq!G3-ZMpV%dwZ|ImPC*(-wdsySN?d9NV=cL$4P`HUpsSftwFp1vC#(Xe&Maga5}>9CMLErT^Besega$gk2mr5IgFlGk;CAxO`^*S<feG{bhaG&o?bo^yr0Kd|$e^!^xf7<EJ-v-*ZTz6+f1s&yPBA))1rxj6fsSx0^W0%h^2
#St|ExMWAIMULRC2Frqt;+#|BaF{9ViF#;_2mHvYi8uk$VvhgHp2dt;9JI{Oj->a%LT5cuo=(El#n6xQwQNcuR!N>)&k+q<pne*@#dYT6dHPbhixRRUqV$Q%LLLVeq=5@jkW9OibAkja%<{~2(SV-Z(vl2r{Q@}U#LOnZ^K&LChPi$ca4fCd-TsqJJEFp<((i3kY(2~3Pkp&c9IasIOn+(LYk>3rLw8>U?oy3$4*)qetyPz8i-bZmJC#S@qzJ!0RQW@<)e5ya=DE#B$eH{KTgX+}X`x38Z{P+~*Dxf`+L69V2sR#P4OHP4na&`9eFU1$&G*nkdaN||T;Xpf%mZ#ugO*<~P=wvOgeSSlRcxCiw~Gh(u<2i8nG2xTN%$)9hl-T|N-ahyzCJ=tHJi$&3pjwt{R>?Rf2Qr)>EzVRCU5+H*Mt1SgD+WR(I}B-59jhF639iEv$PqY`%$Um!%!{gaU1lAL-~_!C-Ol`oNJBl)AhiOR!J4%G#-N$eW4Cv*l@hW=;sNJm`e9r@>DMqH3QruRN@d1M3eVjPsad=`k|(QJ#q3@MP|ZEP`Z){A4zn>G<H{hwEjEJ&XiFje94cfoQ^L43IJ0r=nscs91n^>4Yb=aE<DHr5z%ejz;1_v%i$bUEW!Ky>9GpRS!(TuJAzX=et}P*lHca9UndAPnCSK0j)jJmYLXo@-*yBEiOJOQEJXk9uly&@KPs3~ghWtYR77mC
x*iCL!Sc16U8l6Oou{zbArChnX?n;*yiP<;=8-aM;7t2;=f-$fkcLjtbo}Xzl3JRI2Fw(Lw;u6vSC49sR)5S%@78tlT5NT22_FSB>KHaeyVOLkmY(3nsSB+wtndeF|7p03pCTN1NtH1-DjVeaG24`d-q~dsjiq;#4$$H05Pzs-VLoZdKb;JEp#FtAUqw_kWSTP&^mpD8)CvdCIBVphy<Tr_`^@7uI;a~7O&WaYGjme7PwP!-v@nTC3l|&n5FCO>fHpfMuS5hlp|#EZ#scSkGt>Z|M!KhvaK?MllT}Y2f?cK5KmsS4Y%E*7#-bzL(04$&e1`K+kHQ!xl7!nm`Mbnj$ET#F{P*{1ysaBA)3fjrpV0OM9Bt<xv)L~IRqzmJ9+Ljs^|QCAJ|vt603zascKD0ifD>k7td+ZU(*>MA!+|fkk2gD3gv`*t@8It@&^nku3LkONQyeKuiF*f|wg5!HIPLaYL;U<t9x0GRofT>yBIdi!>5<7fH5+G!F(cNXrZ{({hF4}O9W5`}TOUh9f%ECYpM2th@8qkr)pygB-8K_Em_%v*T-paPr`1n_Y2GE(C{nFa5q8WP_-Gu+O`#?R4Mf!ZjDgr2hj;yWMJirrWR&eB&YUJX1*{M~Zdi1Hf@~8MF8ZrWzq^Wp8R<a7L+C2CqBzSp=i(PT0)YnBUPem0Q1u}*=N@FoM}J(-2~6Y)_5JNcvLSS`Ru0=!&lt$f7$mLA
?^M0iY8U;y9P&4H)M50Zba@CX-Aop%F98*inH#qC3XFBw3YGK6DE7J<r*B%(c6=?Rn<PU!Jhp4erCs(cYM8y8P{FZkb6_&4$;3LSWZw;2lco!>g0gY=m@H}F?1aIQM*n-1&L+Payl+xNd^OKgmD;pYGNo+X96vkN^I}x|Rizj^|JQXUxh#Qa2G1jjz3UPM=toW}g^12@Vu_c@1D1lkZ1_d^LggU&sacRt9>AyfXzP7(Wbv5It_EYK)DYm`UAvWG*+I!gr(%?+p>`{KRj}sM5KK$#i@RH6fEyQ7CpH@dEH#8t(P$X3YTo!4V$SPaSQ>V@iN^d%AG5FuTev#u&+?mP3?c`wwY35g)zVv~UUK5m1&w?UCuOBt*ix2wv4pZ|^K!Ni)44zGnP7$>kze*f4}dGB9OzIp2&47?HldjpVR8-txdv6$5H}!z3Ym*Hr4S$Bk6T0^Mv#u?r*|BHfFwm1D#GePC<AyUgejX1t%CV~V|!k%EEm5gY5J~_%Ik<BTL&byN62!?n}aR{DUr;mz=}7y6NP)TLK>x=iS_$ulbW?OZ_~6#Eggi_m33jYSn;$jL2SyHGAx8$f*&Oz?Z2x@4=<CH+E5p?hN)R)vPCcS*URZ_Z;<17PxmTSE$U6gyKxRhYv+%br-=9<`oVfHkDBYzkzIsKzcs*$)MeT5p=#SGS~Dq&_wM#CqdnyTYJHL+d=JlQMiAdT^Qp5GGBMC3724e;
i&kEcpA6L^7ui_auS&3TFgz}Qr1EG{3L9CUxz#Eko_TGmQfH;RxGkfll&?d85Z-q^tC**;^D|8NY69V<o|Q$jwFC#{$He?Jy@g|tr*@;IyBIZ5stkZo48PhR*EI&f$S;Zq68T7vEWkM@spSQ*Kwm~Yyz#<yD{+<$8fkYEi}^1NLV&>d3iZ!<E<{@Q^Y1(nSlL}x`yN-!AbT~vu3vQeKnUF+tXn+|{<>IfK!RswxaNO{%h)ArW~n6>Pxafug&>1Z;l#yjWd3TFChN!Hr{STp$daA*_q4Q8ZdrT8*SH<cz=<8eqLhndg%;mVr;=lz_@LVqJDq28Xf^jV<MTM^e@jFV+Iqgx?ZEQ^=_vtS$lSkJq#&aw_RBIct<z_oDg@kh6gxQjQvR{Ox~+erWIQ`u)LP&H=bILuD|$DV`p#Gb<sVWhwxf!A-cwCz589`$ffT}-QNTLMs1B(wgTT(oPOcMF?b2vsx75(>SY*Q!;#Z=QEU`pLK&wAX5h+cBiqewZHWVe4NsDbgrZiy95*VF|!5eY7;P*A$ZDWb-;gn$zN2(5HMW67)#o`{4^d1qL7$~iFgv1=(tZ8x260tjV&=|Ry0wkk{{pRMZ%}hW6j`k3b2{_el*Yw@GL)UxDVX;D&tCU+r=6E<6MRXwBz~Js=<swb?grUp!!$Y{MyJ{f}56S<esDY+NK*VSHYHCkIgbymuZw$?xhG=y|4{MNG&|GW<34EUK
zC$aNoE?gEz8)iDPd*&btsHNvH0-_!^+xDckkBcRK9*;S4u(UMtpUiMH>X?nr1EHffO^n@&8>LxPA3>#3y42bJ$lvEPnA$^8eI(Pe%bAw$Vb1$Ar9(H)>$mCA(+(q2@b6FAYd|8vvm`Hs<{0JE77N8mr(p3@cgKggwUifGu}pcx5xalcdBX6?-Lo|%KhPL_|xp!BSSdHAj<M?55NM*Z2uCMwrH8#!g^<9Vw(xmppT7QCW&3S(PfnWp2QI;xIkxX4fE#-mY_J8#X^AeAa(Id+6?X$=I-2{{+e{BW}mGi{j2Bwu&g7j{g5l{%}i|GTm@iWl8glV=CEHs{k{2f9BNM?$2N`c`pN(N90x<_)=Q5y+C#Cnc&7|kN6wC!d$goq=iIB|m>_0ikWA)B78AKpuRIpBs9y#%=A4}(aTultP+fY{zVn`H$|ghgLUm#-Fu8bV^-=4;>Y!L5pE@c;I+jL@YOrvHHB&S0JKSMrzb@=GXQqm0GYP&qwjs^Wou5ffM_Ie#Pxvvt`@nZ1D6XC`a1s;iF1~f1_f0>fE_H~gF>jXxtpB{SXbZw!#*G1c7glMY$T@PJX+ZYPl9<kt4yk-xrXK@`M^{9JBPq%lKtY`Z3I1JP{AdtMh;2a1JSjpr?+2DDg6Dn}ht(P}mJb<&Z>1*Ek887${rYJ9Pu|2eUxwAb9}LOsT{P`OrFyYxms%b;oM0vuEiJn<;_G#PxYe^RR5Mwz
GU|#ka#j_V<B?qvg1q6!8|V1%mL9C9A!;XgBpR6~WYXgtDaQY3IjUd)00ySBz*!UO$vyUFM)u(NMQJK)jZzteB9|;$&jZH~;J=4LS2*Fy26In?7#f!rfiB>#R&`gxEAPkoKHZE6!r8JMcGilHhR$j2_O8(&^}6^mnTW2o@F?KuC?D-UR6ip;;s(v!5icALKXYZd2;S7hE+QvY$@(~gjFQuJ2hwtt3Nux~aYEbVSuuh#545c~*^_ihBhPV;j8zM3lfW<vRwAO~C6m(1HGLen%%EAF4kHg_uIAAMX>W64(QXc~^M3G=4&G>Ja%Zj6QeqYM-Ll8(-$R(iNn^@>5JTq3A}?KyppS#1fg3r(!e@%s{Lz2U9jpI6L9&f<V>C5BG?i`KyrwI({=w-P$R>BK`6_Kpa%=D<lyVcq=PElG{KzKL{efq0x%~f}BK2)k6{{vnyeN0dNiA)d;q8X-I>Z04PO6m}6JUA-dJVqVBIjW~s1~A!S&38g5*C>Tai(zyl_-5^-`}yQ;`r#%)*m`Fwe`k@1=0Sm@E=myq?P`4_5VuqHPR>fCfQ7cNzE;g>C~*qhMYf_EOR?CV5KyJ7Kq}&GbrfEe-vWu&xR(2h!lv?(-$T%H<&-PO}+XE?#kh^kZb&w>4jVK05P0pQ)^8l!65i^U>ZaDa_WByiSIAxo`oX4*uYoAhx}tIn2i;wkbCObrQsg|rk%K3xxDkqxRud8ABo1*
r#{Ok@ZkB=0lIkJEMDv}x71EkSjY^v6C>yC(5cNyP+#{P1!zzO!ElScSEd9vGJvIUFOABaa6b`}j*5I?9)YR;!&W<WwUdqu1LufBdNNl_jtuB`s?^WJtisF8=#Zkv+#HDA1Bg7`)hv4dRi$whqI*#GYLR&>%QE9TcyJtrpYMqhZSBJ8!OG2B7-wb=xXzr`D!ar<xLbT{Rg(1Q4W3g7d?gm6&GNgwDU*a=TiIL9{L)KqxYZN$d=0P5#-8Ym7)_|gT-!b|=FTKGjz2xScr-~V2@dZh7i!i%ukH?ZmxQ`jQ+K%ngVz?(Dp-z>W@XH{Rl2$^wCRtKmJc*@WtjN!>ggiCm)&`*3B(xL5D<Iaq1-Q|n=zNRkxe13jytJ=y)sWCabr=h?g$YAGag9Y16A7h4Xyh#A@R{N8!HO`UNi+s?-_hHR=bd!A87fJz?Mgh1n}2DDKc5cUPhO}ym}Pa5H?WtXNTNa`*uYDxv-00$N+gs6mG_ZYe%DwD}pzOfMJ-@OJaxYzb!}lT^V92*&fd2hi~f$PKJDiZ#P5W)mPI2y*L)bq>QP;DBMcYMjP{d>S7zSwWy8TcqmkNQ<&`f_}Y!MP}^bboX_hSE_DM55X({G?*T%qDW6$0<T0E#Uxw$Or8oKLKe?&%6RX=U$?n=3)x9jcJ5*de=58zR2fZT%&on$9Qd?{L6R-ovBD0nIqbE1yhjMK!zv<R|30=QKEUvZYKNL#*
9sRXowenJBD-J(h(nu1-gP~ve52%Xre`bxl3Zu4F3T=GwL(oq^Vy7Yw`XYFxZarOeY3vT}AtMe`pl|%dQ^;taN6iG;+E16v5-Y@1dRab#7Ym5aj!V}wz<Mv%YiCIT)=JxctP|lTI&PGFrN>w!XG9`X6lg-Zvr+eqG|i22uD$6a7L!Hq=GjFP#|*#aZVOR}X@aLU%5bEn4l15izm(1p==!qkx2pL{S1IUF<4=>4Dn_fyuoM6#(%l72cdfV#IfR1pe7^dibZwnZb)h>g>JF2=)Qe}t|4FQgYpbOUVIM}V>exUrddugHsDbifYipu|b<xt=poE22cxMK@q=;23LnLA*Q?dXZVp7%8DhgwieN~kz_$X-%SxNL<Pt0{dFK8$E??(6etr#rH$795-AgG=AzA{oG$d}s@z-rQc^bnEIH6C%;g_%13JEsmB1G>bbj!+#$fK^y8r_S7XGOMLE5S{}$Zy%48<z#Ub)s=2XI4mm+KzfGS0Hp8v7H&|SVvoq8HSAGaTW8h%eq_sOM#hB!G9zz{uBECOp8w(kBv}Tm=r>fEI3$K?A>faG-IQOQDpw+Bz<vgd?s5{@x%R;W=Fk9-sr*7_n^Ao0U&2&(8mw=gN!5Q64o`5(l5>D0Z+vM<=DY&{iYi<<&iRXH8&yN|4E5{LOFD_b;>2q`tADMJ(#JP-0Z+RxB5`NXCq%gDWofUI$q^d4X8^)ECxvmMi#Ia>L8=Ag
Hun2^1TL`H3~8W7Ho+U0vxhwZUmX5GG%dKN#9DhbG2u+-MFefgZCr94Q9r_boJ2@lS4P6WHZMZ4QWpYDi2jX+TJM|)5~Vwi)<Ihn=$0Il%Z?5CnnSr5Pdq0ZGnQ~?<#Q+&4LEFeSJ0=xFCEM>0FFJ0A}nVZ4F~?!bFy2iS9=))x!zpDg)Q&p1phn;?vK_fb<?^RO`AOefB45BH-&A=_}cT+M|62Y7r9;{<9>un8h1<-9q0$$t}O@9A$)ZFw4n-;L?k>VEQQ$5G<IA!5e(c3iGK)f43@h0!l&HwvwjneYR#HH%`b0b@zPIju$Cl{akXLw{pstMhzl8+gl(Vs-hZ6%aXolJ%;Vh%F_>lY@2yt)UXOdm<R+v4vndhLj4Kv^Lrn3kRrP7BAXVJyIQHTV-NDuww)K}KGNBR>$OiNU&sbS^aiNs+Ik3t7ZH#&nxfx6qfKy3xQvAY6T8Oa33h_ScGZkjiO`s>P-_=(ua2)fAMVuyScCx1;uuxSi%0;8INI^^ugdG8BY-O0NFv1MLMTtjY=w`dgFqH)|wEV2@O2-Aw5=bU_!GH-AdYBURQ+berkD`NmRZ)FXy*UI?4}JkwD(U+kSS$Wtk$D{gq7*)hM_}{%s{#HR5_C@1n(sas7vMNK92_yG>As`!iVS639T<X7PwF>U`iUKFwMf!Ik-dWl<350sJqqZj4y{aTEguAk_ow?n(w}`S`&d~+?pr8ult8%1
@HsG!nNYhBh|6-(U_p|gbh(BaybMwNjZuJ@4);d=4!%3Zu|r(Iy9e{g0<UitdMu4&0wAy!ROpne>p9SJqEnbp7Pco#3>%vJz8}%ii#lrp;G*AJU8GhwDl;V`B|u9I`%TOtISh7)#fsj~lkTG~RFuT0n*E<7>-COg?eNWvLs5yT%bAwLSgKej8I3$0@fO|!&wQiXQG<&Dk7>3ZT@2h21u{2?;ut|dGwK;kIs4qghs>a#slYMp%`+rJe5rvqza4*XzT<knu|&j3<zYERF9!5<{?}n}VWA@0Yd4`q`#bRvDT{<&?RvAmte0YLC8m~JH$q!S2}#>YY@7aPk&youbBKxlIux)KS-Ym=vxnil^6{i1Wtd8t=&y|)Hl~n;$T`J!KX-dusQCFV^}_MXP-(i&;YXwEO_)1f!7J=4TO4G7_a=4x%oyyDbC7G+3_@<7BZ2?HosTJKvJ+-QS@!+g6$j?|=XS69?{h&K>%r^5%sCLpx3>MM4-*VOPW4`8NsqeADr3G`-*w@Y3rkWw13`U;{U6EUPUn~9zNf95D;|PHvkxX`z@>WCUCN9TRqSfB0x1}#&Td?yGewYe0gL6sLDeR@h?79f4s{>FS<X*EAjLXlCX?6=sX0o`1XW)5{-RZsOK)>`epN2DYlJFak62NasfKfVKQB2+PAW`%cGF9AKwwFTJrbd_5XQC18W|R+29F5Pf}Z2}6tn?#wCehGHLI@Zgcaht
(+sPkZvM05x0HbAV%-B7f2}bX3(0RkG=U8F(n;aO*F}lHwX*vmeU5jl4ZYX6qGC$M_nt$Gh^lmW%8S=#yAxC}atCkChXIASHPC}fYrB{yCEDG^aFUm$gO4-Byx+~HjI0|+_Q7QbhYH0xfde4mrkB4_4{TT`z(N)-Fg(V0{`Nzm$jJ<tK@J5=UVAGmb&=UMd!4$*KgIHjv{tCSC+dr0nNPUF_hT}#Ejcpc7tVL!YoZ~ckZmf@KoCyG<Grr@^YU#dl$F_fPUJ#RHkDdW@#f7`<<?n2r8{INb|*Qu5{gMi=L}nYgZbH|iqB~bTFQPk1z#fq&JCdNi)lJW66jrP4}iPjsZ!pd7n5RDhk<j^QHbK#QkcXmnr|4<`0!Bu)fnu?d)lHSLJ8)9rSGQQD+D!1G)_(j#ToO00?9W0zJ9ns)-<Kc3vveSW%DexJMPtH7+A{2osR-Q`w)1&Z#-1G9qj=qKe9UamU&PFIfk}+4nkSe+cu>fnsDv1kl}ISbejlKorX>$-rTUlfuR1m(UUbyr5??SK7^c$o|uY{h}4!Jq)>^iQ4i$XBBY0-3G8pRDPrYT7?(vdoh%xuL<;}0@-~qUSe_Q##7h2?XtYv&p0S~mt^K(8Sr4U(z>+n9E1W-GFZ|-?#8$rYoF?H1IuhR$oeigb=<VZEClD1R6Em)Vh0Td|*9qnGAEem)(+Toj001Z8^hN<?1({Vf?cQlv4d!8YjR*#W
p}uVnLM5-79$4G#0<3WsQr;Z^dxRTt@{m1lJt*GMh0M6EbnCHY<P2pE*bBm*gMPsAx89Rm08Drs!&pq3I(Uq@DA5hURs5b`QS#g<^jcA$()M+V6P0_X`e>8^bx+9{A~m>(`y7ugZC>1JemIn}wf#hh(L-*0SG5a4g7yXVztJi2+sY9F5meZ1#2w5tDx9EweOHt}dvKgIhl^H?^VeH&E|?&AF5+=WhCQoO;AMxkTO^Bi?W#bnS=H9xf_PZ_q#uCg`1|MPo*@jo1p6G1hymbblp+<8)o@M~xZ_qcpLlj#nViyQV~8fG4ToNRCTphB86_bA8FzE{ik<o~?s7B>fdKEO4`_+0qAXb*-seUCi05&9N8N=1V@CQF<^0P1g21+=`tG_^<-kVx?p|1eYe;^%&rX4n?C&ZPvkRSD)9Q*ER0?QjSQ_YMfpR$Ki`}d3=|a=X53*_RJlDEe(;}c<fd`qhjYG{Cxpt@90NL=muONTmn-(JMM$TuCQ@jP7GRA?%FVVglfT4yP+M$K*VLpLEOBmcmKtL!B=YX$0g_Uu*f%7{Y1pvB7PyF1p#VkKHfp?Nen!Ic$Ylz<^8tED|l%Jv`HEsM!I2pTP5}m$tE*e2rd7uhhZo|+=fxYl_=c)G&AZfg_FG|Q(;<!*YXuOWogr+{IRuriudknw))**2G)fJ}MVNlzhg11KhMb#HT-_kCC<hm4<Lv4rCPkuti4a~ht-?o~d
mgUHCn_^RDdP0I;FO)(5@%_VOhgkOL?q82uKk}d8y#o(YNBbJ6LI^s==EU)#3!D@e+U^8AHU)?V0<}#Uh7+up4Z-F=39R8>40o1=@qt;xj&1O22b~LkW4b9b|3LSL9*-9@KGnQJh-`{+UX0n)C`JEfNa3UeF8*ooNg8qETjk<${VjlZf68?dpG0~+2Ya!OsawgJ)Q%k4S^D%0!3xtowPBR-h-h$J2m&2VU-`iY1Z3k&v<m`l_@MMkdowM25zoI(CrHXPL1f*tQ*C_GDZsCS&^Xzgfn&{~PW)2LM7lfteUeIj&JXy}st+Ig_){T&r;Dq^s~k(s$9@^A7QmtI5c_1ItwxW7K7-bZHxaIPn?Y4>@Z$c&I1^uU>Ljk%C=xgk$Y^44caM5KTWY34snTVT;^nk?prU>P!KfuI9gTPGYwFy%ga~r(NUAm=1tKE~R?=;w-FnUJ9bu+`Fh)9n!fQsf#Zzj`Mq#vsVCi{~^qB<<rlYDqMC3<S{@_Wd35)UaVFOwZQbv6)!kG|$Rlfq5qxKMEj}66)H+!m;j$HKr{j}S^pu%bQ8swHc@l|#0Pk8CCM8Vk6F3_&@+TqVn64b~9M(U3SP@f6vn4JK$ySF7qxs?2yEV5wv?w=P-UPfJ?vjri_I`a%96i>E?5R+NV&M|$rt4Grq7p3u5eGXywE|})A4$BBhO0{Qqz2FXWG9m=|-Hy?%PS<d6pya(K?I86??@ZDb
sy{O+XTauhF#NlJ0!m{Rx?pF*s$k*~tV#YqftN)}Pv2SvS+7woJ6ih#2*UF{g&gtN=$>HH$AlnN-HhMD+WCN^4@7^2D$-ZqSMRv=jjlXwh>-pYk%mevvH0VK7_djAFs_kGemww!$4wh#+kS#gn5#vSPt|3F6?fQ-NS9n6-ng#D@|CLN3@Nxb{`FPORGcWYpps4YRGYM;2Bf8fp(W1>`|O-m5hW}*8kpw1dUG?OP|bOFg@DgM`lKF}E)aJww|KtnM>G(c{V$rGY+bnR54&525)Jfqh$PmapR{X~!_3AHsxl=`qafnx$mK)Osi-gqb$pXP$(Z<I*U;AECaf!2(O%Z>rhSvpQ<q$Qn16<m`br@s#f$AEfG=f>ah<s{cc_R*yc;HcSlqe8J1bOBJVsdVXDluZ?>>E@rS2JeGv9#KjZPJW1(;r!+@N|}qBFYYS331^fDlH)De5y#n-HJ$S#abvpm%3-YQkM}(933wG>eTe=at!*MEPNKYHV6yznFFEyki4OgBHp_3{t5a=K^5FS3py1FBLq{X4=@hRj~&iXgcI?+diU?G5N}|T)F;46w$8^+xyEd!tx9td%$x#p0t!+(TCIh#Xb03OVFwX;JoSfE*uX6SS&7GEYnz`rt&!$E~77@nrU<LgpXTxrBYg3n|dL&1h;8AvaTC&Xr`=kZM70*ae?sMd^lQrIlSedm%mfo_co3*OX4XeFUjeVwR!hyb#l`C
9*P+B3)dgn>pJ@?t6|B?eHjD)M@QDqqC0a%%!F17KjZ7uwNG?N8lO6e`rMERd@T^*=;OcUuhV!7J;`jIy;|qrm{89rfOVY&y~!CxT%XWF7%wv{%ze$L&lXb3Q9k@uhN!+fqU!2SIsxNU%wCayxGmcEVg0I+Bh(B~li<~XS~7yGskpgvv2El+3;C(ZuTPp>Dy(O+0xl3Z{XpfjY9`XMQ)0qOCn~cF2Qwspp~loQRAZbIBZLLu>LU;`Cf%60sHnCJH}hk{Sc(XAB}{y1MLxpAciQ8sz<jR>%qo(EU(SP*>ar1c2~`TCf2YJZ1Sf1zyjz<cF30@)lj|&}7(h1QYHAvB2a5(H=TXgP?SMSh4fNBr#sXDv!VsaWBmn}0f6)$u?X~{GdtD#^i^-=Z>^K?T#Dkj+DhaA-%;^5`5Lvx`Gj@tL^LB~7v=^Ix(}&Ta#Fv)XiQ3jGRBt1BU(I#Y{#OZ2z)mB9r*?D<Pi7Dz8N}3tDqFU&g`nl~2OY**c3?4eoAa(P3P#032)_v??{32x97$z4S-GbgsT4bnbGs*;Ha@^ut&fvySxHFH0nVZ$b$gD{j+`2=MG?6h>d<(#kW$Wo6_=^ZhXOO&aV5(fuDBxl$Zd?N2*mbTYtioa8Qo9GUp2k+^PS&C5_-D_<j=B4)>}mUmWyvTf>z0LePP=?o*eRnkbu@<ZX3BP9=EH00S)PSpTUHaS*@n2BUG|0+F34Ft-lBC
vICD10JA*SN4o-=C1p;p1Y>G%N1uoviM92?{A$B_w1qcXFba4Zm2J7(e4Tyf<8BO&)a;bO9;0i#dA-dCq%e|bi@zCK;&PfRmimDD=5RP8tD>iJlx4nM=ou`TrfCu+Pv!BMx(uTQ6w#TiTh&uXPrpTk!mien@l$k?s%;qE{BV2~Qry0wY7>}Wc+INrVRiiv06emgkKG*M=RX>MW^6<goNKDEMa*}iBNmSRnb_V$e83=sa8_IP!wqIh@pX_`vxY(VINB#&3_vGj=q|ZS&)*IF{1(hQmVT^E@kU8+5&CQ^5bCN|*lGS7h7}19Kj0u8+PjR}{M^McR>Hr=H4EM!DfUy*x_z3R2HKB;5Q)8`@RFMxkQP2V>m4y&iZJxM9asbVzaH!-u#jFU_0(+E-@@)EEDI*ZC{>oOzircttBrq2G=gzBmBO%@&SkyKZ+52o#AK|;k3rJN>LMnWS06DwM66!CMv5}7VE5z?*a0y&aJB`46diN^r}N<4&XdaAPkxY~3{@?yp#A#ZFiImQCB62wiO4R06lVvBjs{Rn@Ku(@9@xf+a$<NhTkRObAEXpn%6E0NDhlS@7`bF~WM_c8s)N|#muTRf*owmsx&U(G!vil3S_V-2O=1!ll+>>?IJ#i-X#>rs&5hN#PHXFkWG+nTx&zRk#SqBz!9^nAxoq<Pr~N=)?(P)x4*pCRKDY^I?zmvDTuGrmz_uE#JW%O`KH@eT<I0+S
a;Sv0tZ1q1{vK1O(yNC6c|-vEWGgp-Ab`=jFa@idOnePx2<4w!qC^4qy(yxuJ2I{KDgWRVQpu(FgmvtJV`cDe%uJpeKVRnoZsGlf#m}H(V3>*z=rIOn6<2%~cTE>MHcN@U-obVp8Zi?owD6LpJQj0Kd9W5&iHP-Xl}yfCT?C2b;M8mW`DF`_?iHicCyk-qR7YK*-}o519F_C)D8E35V795&K~HsQzCIe}NeT`U#UGGr<hzW(83isahI>h+b=MKY`m=_#a<rg*V~)(^1St|$ZXyxL4g!}Fz`J(cQ`wFT*{l<}_Yh?6F8tm;a(Hq#E{~O_9R%t~+fFEThX(QB@yKNcH5&zRHx6E9xN_Fb1V|sk4wptQy9138T4hLjkX($^>u^t-$_n8ZbyzyjxO!>FZNuSkn$N=1amXKmZQpeRE!Srf^DqT`R(z>~I#fh$Uvaem0+n^g#I*MypsTdmu8BVDKS_<{sR)OVdMuS~QX$ODRa4<OZEPfWVqqr-oSiiiV8&JS%X?@e)Q^WrV(-u&RXsX*%)f^VOoR2>v65#_rK}$WwII4<0&cXulh`r|v}KEzXYPsT@<RJb;lgGNrf|RsKYYlPVL5ngx_~3efxg6k^IPKwnOK}&Vv(=tokMt&)i_!JHe2IkH{HOV2RqB2b*^$n=J44lTPtdg%>Teh*4Dr+W{#MH^Atp%?Y9QqV)2Rt+*O}CE4h9*&k{vSmJsPBdC95+
@eCgWJb~enYELsZovKXYi5j3QOoC&+_T^F4S8$B9*@(xzMs~SIuO$8sv1@9y=5G{`JC9*b12p7NMDkZbEcdlJ60fCSQQE@?8AX-@clw}D0<{QZqHcnvEl<3K=7$QCnG7tH_+O{%2|e{b^>yLx1y8~@$!I4TSDR8qGvMnQ!)a7V4ZAx92>#v1`c`+Hl?Y&jW~_ZG&*F)j!p9tY3{4i;)S6HcgCL7hPoqe6>G1NE#MvchA-@}a*^c{zxO(8UZ>lb}$;NuvshOT}M4z5$=@L#272>fB?i}0YxpI;e^vY8pqR`0cM;iS<TI?TKm_Aiu^ml$wMx9XBLs=R(Mo7_kn<})IS>?A29yf{X_o3|PJ58uDfyD|%T!!n;bHx(zC!3f|wqLhW1TnkmXB!;vxn!`rSxqT^+G(OBStX4=OgNFP5CUpDznk~(%E4UCla@=}2&nI9oJ71#a*aB*K=VyKu^{s)h|<uu;LIAttYY+HQWi`0H01wO5!Xjsf_#<JZ5I3qbZ3(plOkDJt*~M}{p02?itg1T9@%09$ggNsJ|F_jmprGgH@{6e1M!KSxA`_6xZ_T~!%S42a62D9m7KVp{X@3>3rCGwhVhpmjUY=An>IB?YTVgZf~+el3Oer@Sqi<NRqOfrn90oK4JHHRa{*<D<Xp7M#bD<8ElhlVPedJ2_9wRI?!D|Ds6cAJ^eND;-BTL>w5X}gg%bK=WO7aqZLD=y9~#97
4M<3H1{MzusE;h&$Kx2#!6!9+A6yFQnec*wA+VR)+0=TMg-aic%Q^|=qj<Eg2O$-x5ZQn}BYPXUV66UQeW9O*kssatqLIY&N`HqGUy;Fc!g|oV*lOeNK0gBsk}bR>EiJG1;a0cIEFDIP(Z0lwj-Jlih~;*#A-qNMqK#>>!^C6TFu;rj5e;k3dH4ndOSO=Pz>n}NaKi}h+Bo|zs2kiS?EjjE$Ct{>{4Zj&!Aq+B8J_VwQpXr`YcL#bGEiX`<f~ed4%J495ZiM_z%j5cTC8rHpugqk7ayf(rmWyN7>s%W+Whi(SFKXbSLerahOwJq%YNoM+RHoNHW6=7qWlOxkrzHQ73lf?rkzJ17I9BIh0j#_zzMzdB;0K)a?xY>{9I&Kp6tvlVH34x$6Ur5CtZ6b@^L@Hqzk&f(k)>-qJ_mdxjdEfAv{~+YMahTaHP&tt5lfw$)hh^gDrvU_SY0rldht){$3uic$;QVG*qMFi=lG#ePv($l=J8j9USh2c;{kMR<&ri{XX3SGYq6>XIqtO@fod4JAVdm&|)j`TF4o%Jphj5IK{?k#mPUvOA1+JqSp_;dvuRdZ+coHnGr5xXTeKZ{k{sa0(ct1-O$8iLOT;G;f<V4mh7j-$A1v^!}hz3b&~;8{WqNrPGTZIAGGRBBGdd$b<qxHJsR!OtxigyBTgtI!@3?}*bvMY8SX_RV2{t4`<D(bwnkNiwLDoZULROuCgObf
v$<vKrUeppKv-Gi5^WWcwi5V1*yq|bmw?)uh_rm`Ih3Du{|)q(c2+)rjM&&XTpenR|J!j?_I<fA&A?1!4y`A3TtRyq=Syf05#f5UQQpYsG^$zB)GIjrh~y+2WF^<mZ>Y&68c!-g9L;8Me1R-LAT75UC~2YiVHWG;)07Ek^y}OQTYEaG4JZ$;ivWD`R0=p?#TAryc;ue&w`>g|lfweuSjaObnn2@ZBACA;OUe^JMy^!x5!BJsJe`{c=(Sy$9;vjg<IwYnf+xZ{ZzU-;UFB}JSRjD3lhAA&DRRju2J!MLjfG;W<;6`8^SXJHj-F(dTbp~a!yotvIB(*BSZioBFKYrCZCg~2o$A(0Y-Xzk3@iL`3{z7^%bW3W`ODUf+7SCuWrUq5^`7;$3hsd!m1JfK0qC$H`uq7n+`KEhKI8BH1NZ@&OVSYdCu0+B^|oqYkp(<jiR;cfMR0(wD0Z>2oWsqLQgK9bJ=@glz9e?^@AYC-VD~EujURrARh+_*8skAaka<c)hPwphOq5=!7uU4ylIKD+Gpqwz-#Qle6BAtmun3z*F-{_!mZeDk1ImgId!gtEd`Jw<qf~L}0XBNIh~)SZ6k^YkgA-CwoG1)irft$tCf6+1SvwJ@VqGxlLdQvgFZs8C_>+=e%3!#Ozy9-XzxC4j?ZDH1(h)->u?A4Q5c@TMk~Ha-lpNQO$ZHL^7~tdQh9zJX?=f6xrYM}f;E@<pQ*^t>
gCW#hQi>B>lUP64RtA*avnu#>16<#@RZVq4=*sFpmaFpv<iKsD6T*3iP+qFb#h^&5g)6LwRHYw{89<Jbad5NSGAAF~^k>sQTF$X<XrMI;8MX?+eVf8!(zVx4ce>*fDOrfA38F-bpt2T;y_6Kd{!%Rd+0z6kwh)CB#PGSk#?OkR2p}XK4KGl02k|}?2c&YFF21euMq>1Yx!+nbhrL5DSy9<<uyy;oq$MokD*vSBz+T(af~j3hL)qOog}~$x)zRyzLX(K!?V9pr!^4y?MTA2NtZbA)2U<4-mX|Fw3$sPr!@_VWW9nxuol_J2g4EbBYW3im>QEpjlo2n1a8g^+SHmXb2b>fGVECGG3DUX((lpE3kJ|c#vNwHD|Bdne9(ry~#oTo$!1#TZ)XwAZB&CI}?Uj^X{E6kIOm;I%Y-loO#<E10mh}D$FvVX4ek`vAjX9cZC>IoNh`!<G4P@fk`k6VXrP>{`J6(^-@=jOwraFyCwJ9;t(9)s|Sn6+AQ6p`B8si2?Q*6w^vTJV%Vqjrl*}{~#m%1v5@Lm5%O^J%Y`>Zx81a(;(5)7avOPg!y(at2WnoR3RKEorV`=&;N1$;yzya)GbJ?j4dZh+7)34QZu^l6~0w`{kSLAWbp4eTSBvTet<$+bR1Za%qp^tiY{+wcwRgBrfua+jua65Ty=L5eB|@48UgEV+7S8nLSW$Q)dP@XGCLGh0)vVQf!JYwh#Zt0KR|
Ch=<t1ypFlQsQ5ZX}to+@Nn0-Y|_j}^pFmQbzd^a9)sku2xxc|;e?|{i>*1NOYyj6zy?DpjN@?CGFCxzFO#}-&OQ~8C(8}6m0Y$z*(~-H@-}}%lyEnwlc5(%m_NA6N@jlT-slZf-=j2>NDjBgJEwZ7)aB)MaXMf+iI%a4I?oXvVns=HQ)BJ^G52*s@#Ryn?896MKHNaZ(%L|0CDsHCQ4gq^iQJkCTE)h*`jOW!af!&2Ch5mVLZAC=fBS*nc1eBDY8>rXVR0;w0!&-A>Ma2Vr^{4h^qWJQY3O$KKQ_94EvCh0`oVfwM`O(|5-~^6?gd8Vt=1a!!nn`aqHS`0s8%5!&0mLJeeJy6G-8_OW6l3l0L8t-ixn_g`&&KmIC2CeFK{d2zdecyQ}ZSXH3Etd%S?0f)lIP|HW6BVu$a+DLIeMc$-DR&%?QP@5ufy6U0Z`ij{U(of5MKZqL)^@)NG-`M2i#@)&gbAT2k;FI&Iq)tWS_Z&?d~Ogg*SH*1N%0+{OlaKwo;2f&;|2ij?vsMM8x0$4q)Ol~qX}2Dh57ow+~<ve1w4vY4gU6C_R=4c4m)HtoK(GywNxH3BHa{oQ=4TzK-&A^TxXOLlD>sSPdV&5;`51>#I7OSMY)mbbGfhJ(~~6FpQgVTNORS=ov!tsXGWa*1_OVQgFaqf^@!&*{-*_Bpv4QlkYGe158hGF`$59X}ohn6f+4BucX6dM$@RsP7w7
Sm;Wc-xGc#83L3a=#p<{ePsAlCkN5u@At>Xr4P)9PLe()TTO@R4J-l~Ep*EAk?VW?g*+N~Hyz_%q`(HwDUXr1nv|!kmtlKgD%@QKB@H8egp^8rNoon``a5z0naHua!W>O#`GtfgEe9Sh*%)||sYIa(mQoEd9?%8l)XQopm1hr(%+LKn)Ee*O+8}wqeXduN2nR<*N*sCb2G$bs-Mx{&4kTeR`~`JN7Q?YFJfZA<d95+sYTWK!*z)BFw~Nm&1N#L_?r4~o09g0ii)rSmDLT6%H-ga%I1d&-4Cg{y?$LObwy=M6(x5hL-VMS>hzFdhCBWQZzJ(Mxq6ih>kGZiZQpRh6ZA7bulgjS$Fs{FyHK6;#-K^%83Sr|3NY{-|oq)FQW8`6c<<$IWK7;J(8iX#-Gqk-Vm-yC1bL=F2TYCFwK2*X?i>?%09xFIYntvUqS39Dz9tNOB<d8F#k^XWe3bCf-_y($=_1SBP$Iv#wE2J+lchr?Yns!|I|5?#E2<CgI_+hwyQanKuAH^#Z^X%|YX&D1kyN<n23i}?$v4Y>Zx`v{)-kpkO*-I+S0uz!mdnX%~{b1L(?VgW({spvzK$Q{#x#uZ)i$aX8`@#+1qJPXqH7iRHAOCS)F0cFiLdN*DOu?iV`G26&J)5G4rh<*9RohLGkWxr)-hyHvmjo&Q<U=NJmUk)Va?4S$>D@Y$zR}yylNWgK)M7G%V`YdmN~Mxq^bn7!
H`-{o_yoRtsVwIvidjlW$si38)Sagz(06Tqj3=FjH<voIU@xoww71yVX+aL~U<sHl0U@MA(KUSRJI%CAU^K3TFh1<0<bCRQ_1Sf-0ZqGO*oh}%I(Ro_IJ+wrm($0_c2MhZx^}v|kPHmYrTVPANn5oFqJ?nqft3&2a($FuLU@7(usR4U?bsRwypC$=7vW#I^pn{0O)$+w@&hWCh{V`m;(Z@8%;+;18tt>2^>G5{SN)MW2Twpqxsem%HKSTEa0WHYxC2D^s+Bt#sa;tV^p7*5XEJd~5UhUbxgjKn#)^bI8Hp`c3Hf`HLJc&IMvvI8c45LY=rI!0c$Zai?<4h%dPrr>r?4Er<-lIRK$FJGN3)p?MJ;3$?CSqM)L)ms0dMS*O_p-dtSI@jnPF?%<#AD{r|h49S6?L}sEvd+O~CxS`plabI0$`Ht1Bqt$MJEiml2<JP_;7F*ka_PHWE}R+*|v2yvefscjeOT2RDSMi>4(nj)YNV_nL4J0WCTc#CfivnPfI>1+?CR+48k7Z+ka%Nn?}wpBq;H%2?i2tRu1zU1c9AFJlWRQIuO~89sU}M0kQ_rW28^v7I=Ss&uEeK6J@e+%XJ6G5L9MO*$TOzK4Fo6qP*v0-o|xF`6fqjWZoX{Z_{K?(}mA*dJ$w$Gpc?C4z}*gDTzZOj3e4O5n$^h$VY|20PEGhuO8O%9upZ2SZ5keUij(wKlz}vl3Fwo;BK)WoWZ7
NBG$MO39v;4x8(MDZ0ADMp>aD$JBPY2la>OVJ82$TP~?W7}OKT1p&;+t=Q(_#N=eC4Jvhv0kEc+^GK9{i0zv$Z=syN8Q$|3p^PZ?$4Qe6ISJ+0qdz;u<dEO=L({3-PB2uo5`!%g8>UFtRnaK!&mut#htQdl8POOjTb0`Xi2VBKwZH$VL~{BtXA)L`2+B@O%3y4FM;ew<aNelUxL%iHQ5PGpC|hXp<Hr36FB$qUrt_G@t&}Yjr5g5X=@wPbeopXMNiDk8)vBamS8;5=yn5y9cie&cqBLnF`IDIu<g7rlMn`~`2q{1X0?a<Wm_m}KNeOx$-jCVTQflbtRQ#+io06qqGD0Ey&%r7G#%(J`;?H@^&S*c@#x5)w$3H{^AxWOWHiS_b;7nw6leKd$pJjb<R2$t)8$Bi(u=T0C%w!rnyTk}ClR!v}>*`__-@xG;>)?q?EyMD75nPWk+6B&u&5gV{lPoFfK}^1izY}j(b#w2mXhCp&mm-c-1CH#!d~=m!oDduu<o)#IGlNnw9lf$-dHk5IYQcF;k7NexVyc0ZD@<mkm$k1=ovcYWT7`=*(MGWEgu<P~43HeFpYjZeo1ZlghwoS=gK>t<XB<*wjl1RF-WQuINn`OQ5`8L0g&1__IX3m1nPrdmyv*HWaU?JMGG6?kde!XXeMxExlfa(@=A2V#bcq@`)2LsP1PS2~U6mgEdB5rxAx0QE;89*AfVKjQmQeA%
$BBf^YgeIL1XsC6(D#PbB40?IkBA%XWlo@ANe1_9%&!OdID%MK?ZSRrl#e3u(0L=R0g_xvn_Yh;Y@R-t$_i)S&<w579|zlvRE`}8LZ)!?F=SB4G6ygsaM^K4f)cEO-+AwI69f#KtXk(3qRAQ~CG=@g6iKnAoN!O~R;TaEG{>iZxM6x)XZ_V8pHx&!vBF84Q6W}oLJ*)iDeq7mt$q-)G-|}I+uY8lrr-<YBiaE)2Qhv~B9(oahVP5}Cy({5%gc83^uZe-@CLsZ3$~B%m%9NRs~ua*r+zBP7fFCQG{etlfQV|g+K|Q1Mr&O(U`f0Q@UnUK^45+6wCZP&OH)~|1p8p3`s8HXB>YaP!OX5~Iy<Wx5K#ckY?oZdfVIpjH?#qtnbG7DK#Hzw)v^7FS!~t={fhJ|6+WiJ8m9|yf*<}Ge4e?ttejkNKldc1z_nBAO==1im;Hl}L*H?2H}t)^S`>Dp60JyxyP2?Cc$z7dUPnQrdPTOShj+YyvP2R)qOe2#B#o3`!rpx{F`UYyjp{GSasdmNFN&7eW709({H8SpnX8J4oIRFa929VD`3Ku2ze>fZ&r`g+6XFswgf;41v9G;G%KywAmz7E+oNK89$C<f|J|0*eyzxsnRm3&sRQ<QUmt8vm_v}d5nNf1Dsra!}HpWw7X0)~aV}hs1)OC+P0l_LU(*c2O9hQ-veTY?X+Y<bN*pU98sT0NQB@%5P(#Qfd@ru~O
{1BK?Km9beqE01{i)m`|!JEz0(~37!BJ#!9RVP~fRYvCQ8=*BFEndK;oaU6EJqmM47oVw`(%fK59al!@oKA&XOWYo{&6~Ux$&&Vxl8#?c)dEit^pT&!%FYp%h~Uq@*~ZL3`ueqjW@e;)W(t}eBo3ad*ozOt6=d>k`9#hELkd6Q7_GN%QUH||BMGf(1bU?q8C$#qQ#<t3n5cfvPU7u-mx}Z}Av8v<3~${}W9+y&<P23r^9(U(5a=hCi9?!IG!_D*Bk{7sh++<-o8`vz327TJ+f;1X=vG}ojGW_M61?28rgJOvmwUxb|LtsFJ5ZE+c8pV**Gr^raUh^Rj{-zaV~V6gkEJ(6RFf9<$6Mtl_K*hwqi+^>#hw|A6YE})nh{rT^PtQMrY|9pnpQeyUt3vgzP(n5yD%4ePnz41F?yz(?MAZ|e%Hm!8wlrBBs)JoK4A84V~II<xGqeOs-SvUdZxEZtEDE0a`X|iDY#e9PSHIN(+1j1q$}{~2l9n!#RTzz+|q3|M<)$@+^I;7M)I;0TSKN1o(ckAuGqAj2A*NS7+U9*S5O#-oEX1w%ur3nW&%RhPw4*oPKQH3BsA~RvVhysFKg3AO-wG98io%#gp>+vCI+rSB}Pcft?`9n2t8tOgx$H*Xz&iq@i=SdHlRD2PtxFBm$1TdwK2*%QJ`8G+LYUx#(DZ@o|~&sB`04)2zlU`_$paq_6&$cW%W1Ce?<-EM9c&V
b}{L2-~g7(d)GYi;YxusbpB7ANt#e^2?%a%AJf!kuHhtLbY2SSp6E0zAQ{o+2j<0UNCh>UNkn76U_dNYlUsKLpktRZgILDCD&-p4RV2oO-%3^eZET-gUldb_2!-jb*)w*b8*sX3v;vv06M*`AIZv_@Y)BxwDpQQ~0IqZ{K*_xaPGLkNkiVssXtA`+)IKcj&6TQo!2`SSHull=*f8oD6)z1T6Eu>rnbBs*vdS{70U_TRUUvlYfmJFN^b(VqDlc@!9B6^s_BWn{8Qs2d<B9Sj9WwNW?vaOm^n6ryH&C36Gj0GZJVF|*y6pKPNU|m5ZnBCvv6~{G4LzV$HW1t)tl!Tc2Qa(|^%%8yc)e!2ZUdA5!L^cIy`FmfU4>#zGi>*%F)rgBkZo*;aXSXe9}{$)Q%{#WHaIbvp@E}k*f_9|z8-C2uft28P@0i4v@5fBeY5fhq&_T8s(zYOZyiEvlDh@~)v++aLdf+Am$zq?E9zHcV#B-^SnbySMKW(^4z#W_OKphv=&zrJUOWp;AkUg+!VuX-y^$mTBMGPE1^l-N5;vFki?9B0sAXWCe(Iz0;`D=QGur<SeIreEZKcvazft4~*6l~k_vo#aVrSSvBD0J7AO^&Fv_I%nKUW}r&l#<+j8`HWmm38^4S~DuqY5qgb!2;8T9Js>Y7;d;!coNB@`3ft?<9Cx15h^`^!@6K168q9!?(m!LC##<!H+O%rv;$##EM;T
jC9S=_ut+>OLewm1?UG!Z~Gsu3w$c2y%>`rQ!u;KS<DXU38PkaQQdcLeiE5$8~_o%6jxkpU4NUGHqJl4G#v~iRRACBYe%3&#r={wab~)LU#`^fk%Sgl30GMdqegR-L6zp&qS-(j{dK)cVA;a5e8U;<`~*^@Trz)|7Z)!<!;>oSOW7^h|Cia)++FPaED!m10(jX*qM~=zE+MXegZ8N#suDS8N@{l?_FG_`W#}E@BrIp2srN%eX+y1_x5c$l@K2|eWdh-;7Svb(-_%-yb^F+$)4)xHt!C2c2%OX6LH+zq32Y7QZ4yi0h1zHzJ;X~q`j*0UuhW(q1bh~fx-)w%`n^O1WI0p}H%u5Ta~<$@3|iGjA~PJfi&7pw8$sVFV)F<vRzS4`aP>&Tvd!++Pz+X68S6n5$u2N>X|wCaXg9$PtG^C*wzNe6RQh1i2Ll!2K!}<PZqFQ3R9LdoCB!GLNPaH+*Av8j`?h@#NCF{0TFRl`<qgDq&6qoEdrf~h(5#MjM5g-65>AVmMD=cRFC>{Sjk;w4T37VNZYOO9_=QuwAH_zC(0?6G=R^MiX8)Ud{dPg~R^>VaU>!(>b*b2N6Qt8Sy6$OA`avvC@@Qw=?l7@0m|PYOal@tS-gZ)^1X@Tx0}6nFACWilanAdjMqm9eY3{x?z4n!pW*j&igpD4VJ12j($PBvQR@bX9C1~@h-8)Xqj3ikSgaGCpAwBWzi_x_)edb}K
uG0a{+Lm(}ZS|m-Vt_1TXfVw{z^HO_`Fp~ET-fvjA}KCRr-LXPu)?h-WDnOj@P~971O`Ewx;1>!*_3W(F%BtcYW=_!#;-Y}D#4VF)s+7rUHXB4@@E^|^y`t7jwrP=K4sKE=Nmh?Kqkv?KW%D*Cz`)(CrI7fWU#AzK*AcO&fW(%lWVh|Jan5+2s4-!M{gL2;8QaMaU{USk#_l&Yj|4MZ~YOz1DkIHlUOyr@}Ek5jfFtH)4Ws}c=Kr-)T^ater{x={L^4TZhm(p+m&H+K~_(dD!^tQT1R;nSIcK6-p36O!JZYPwYoaG^bvq<a)kvmXsDC&*>UvS)x^WTu4hR9o$%xCwQz~ozjzsQg`ihXfNR}ivN#J9!+owMfq!h1V$BeiDV1{hLC8Rl{vn|tje<mR=%o%V49RV)*lbj%4_XP6C--91qrmAfpQGidC`0*P=3o+k-?(m=K+-~M(SLK1BkfMwS9Xi3lewy|;sRNYt*P&J&HcSYk869kMWaUWfy}BK%hG`?vboH;H&qR>!gTjx;+u~6It)(B-+!&}IF3Buo<jb>GD#dCl8SOqyA`q(tnPi`ZAi!6quFBrjx$YqLC(cocpOi7OG#kpSK$bx-t5>1$?km5y#UnRQx;`74oe(r6O7iFTp63{A0KONJ*Y;guajzB%B|E~a3NZJFhZfN&cm=mHJok4PI<ajP=Hg04yh#+oYnamsm#>(xRf=zWy$QJd;!ik
+{IlNxrT`fq_Jly=|QfIaf`2y*gFt@wJOyt%pNY+*k?%3Z{HTsj>fTtNZ$oRiWWaPC&UFSGNjBgk5pT5?r(}fa#AGUOcH{vsYWTV+)ez`&=l}FJv|P=zPR}}e84%UIw;^lLFjZ#r>o{aTIR_jZC8xxs2+MJU64+&6A#x8nD217sq}P54!28hpJ`|3y~OKfTz!TQ35z!*{AhJym9YG)w<l~ZmSW>Lr+J2c+5ub2zQJ7Y085ACAuuT)NwrRx7X)${(oU8-EJENDsZSlmSz?$72Q>xl1YfyM!V_yvc_>=8L_X$O<npa^nCnm%xt!|}FC2W@0Mvbw|J>q@>ps#Ef8ka5x4d~y@Fg7m<^1Gv<4zTQwMO_(KbFc})=H!8H%Y6bNU?$Y-o#Zs_EKE-g>0!WOLIqwEk&=Jv!|_G_&r%u04aS@9QB&)bPB>@p8__x{mzk@ei9fHG#*{|AKq~(w>P^hZ&{WTGpJCLecU8lAow!zhf6Ek<U2p}$&tA7kYM_S4+<RZBY%~n!p@tisIE(v`G9mX>s7s#;*P;MK4NaPkw%0_;(CY9u-k1?j+Vmzet>yRT=izokispyvW~F@HAa@J`+(SaZL0wFO2rQ$y6}!55k`bJzwxO9rjt$KwoG`0nsMR83u4PIV9AI~D0g(B;r^k-xPYnhrq8meS5ehb!y`#hqbZR(&-r3G2;%MxuDEmUdvV}1+|CD=n2`xU=S{#dDtbqR
zXYf2&|#Rc+-4+`9>f|SSD;tb$3ZNOlh5UA=)55fY9B|j$!I~40W!AAfuo-9h4*snjv)u$nxtFe8RQky-4S{Idh*`gVgKh4rWU+cX5RL_!I~<kUb~jMWf-L$aou1>aXuaGRZ*%vNO^wl`{%`tI!ndSJ)GJY82`>*#8^#h)jWG$;gvzPM<mOk8}|Xpfi^1TBjE?f5(C=UAS+z|bupMtAP?*gkM?p!Hn}Ub5n=G&cGv-0Omx50*J~DJao{5cE#;2f`|pp{+kW})n{W4Uzn1}!CE4=ED$9G9_IsjKFmet}g6JPm2;D~pxlim1immKwA?fXp2kX}B4Q2`XaV&~$d!4J+B)3z(Tq+4M^HOSp>(QS;uP$>>SCWlTm}Z{niwG-9*GIu##lxkctoBw~pCn35jwG$PC0)05+g~5<^zZO_f2*{zv$09Mx<M#C_vbxpd&x@4^ZHd2Dy%o6?|4g9@}(R=5Hr~?VQ`zabJ&BQ=zpLsPJjS-trfjf@9xJ9VlF0{7WDA?+Z9iEj3J3Xg0SL3gTT~-i&<|Ga+t%I1l+%<L3pZ`qmSeOx=p{#&a^EbAz^a3y8q@mnhol&^NiR?jnmh6&7W{nOW9RN_a%}|`Yrf#DU_}HtwQicU+rU!b35dGi_j=>uKT<ehriw~dg5pTy^SrhOBVFq;F7=2YT$D4GFhes_TPhiE{?+YY!88P6;7k2@;#Awrbee%;&%)jt4oTI7cx)>
w&<3A23|JPq0Fd9r3vPd1m9i?(zzJ+v)tUB>&OhUu^s<~&>oByZQErU;B@Jia>tN1BgPQp=+K>30*}Bp6bCD|NjI4hNS-_D$-!weDU>d=c2MCmM>mJk#=5(q0yYA#!s+_wKQY2y(fN-ooHuoZcxd?SJSlXkRK9eLNUZ$#>N5ZJ*U4UG?ANjiO5d#mt8KfCfdtSqq4{b19cL(NPM=Nfpq~dW-0)g;fD+i@JB*5tommpuE|=_LU22+?ZlTbYI!RJ{*^w0NEL}_gjTs6=!)|_gH0bsO&l*pvXJibH{yG)7NaGi-ZY-r5$9bk?Gw>mlrmRD&Lyk9#Oy)DjQ_sG@Pq{Y$JUJL}rMwsdU{mX;Lbc!Mff_>)3Woi-*UK^Ny-iX_%=zg;xY4qAN<0>+M(Q1_O8Tq%Yo(lAE6CK0@|$i>9(H*ca`D*M0q}%k3jc=I+3rV`Ysq}Zq$aAp9iFhE{I@=fIwbX(UnG^EhYScnSe$r(#1eukNGTU#2^Po1E8zn-Ql%5@Z}k5X_QFc2MnAELgq?PN^0XKreOI%JhNXW-S!Go89!v&Oawp)snamaO8x1)f;ZaI@!#vET&#-q8=(-=so4c$57y^5=N^Ia!ED0Mg$=+LF2IC9Bp<qT4<TF&v^_@6tMd*&2BF-@RbPT#)Y*<3f@BCk83Wy+&6fq(Z?al)!vC!c8;c3bwPG-e_Fp~?%vPBc5`}9+NQ6q8}&UwWMOU)H|
6%g4Y)N5$#ECavTbi3Sph9xlID2rWplQ}>T^9gPdAeq)6(CAa&&Wq8V&xhj3H5CcaTZte}J^e%G`nTXCia(oJYJ7lwzzMh!d%G+{1Gt9~>m+iSUjy{-J~VjtD|@Q%2By~7WJUV9BR#x2JBkqyiC6;)09c^k`~81=-CzIR5m+Wm`iLE2ui2NG<KQ+_Q)~U9FLMJECuc&}<hjOai?2-<zXr{S<Nc7cBA0SO{Smpeb3JT3&D1jXbrNh@W>5MNRY1BvwIUGZF8(F@(J&OtZER~YX@F;<0_K6y+vsKbb?BT%Xs`Ty;78Ebtt1)Cu|11P@6jf7!WWoSB0$OnYYrM^RQNoCagTZM7O)8gI5Ao^(0_LWbOs<Cx#=cr-50Ec?M6QL8`=8wgY()Tktz}e)DjYU0Z`hI&-!JMr|M8`Voh2e=BWAZslRYF4|K?k-=qCYpt`?H&y(biI-1hYlOg04ZzoV|M`3Gz@j-le_qZf%OFy}nUivB}f9wXgLTWVM=LVn}hHW)oBb?Z7@UW}5Bl2m13re04j0rHCjIa=}?aBFKSirq2CGoTDWD{?e9|{c_6C-{8pPcpZt?8EiAQ7sxJ<>kaikWf@?J?wqU9i9a=6JoF1uX`;X?%_whk?e>Pp_W49UC}%S_|M){Nf!RjXFc18aW{(V5)i)lc>CDUiz86;ES{+(o8lFqBxBu=~N9j$UI!Z2wt<Vjkg1v+oU68K=b_r5y&?(
p`t~+>(;E`Nv?&%2hEe^u6}57sJM=@<0<rFZ_g3(|9tk`3-r5<n-P;gFF2R4c`>KLv@g7MXa-j7V=BW^wQ)3gY<ZrQ^gHRUek{8(JStEbJmn4-K$WUi_VH?QqX?106wFy6wS}M;qmsuaZ1&SvXXs|;`5$bf>B!L9G|5&RB7M|X7DyDi!m75NYX%kLJE^O(wYTaze={V;i5QzEDn0ftqC&efQG;BtWA>&*{AOR@(K=`+a;H)?v(~5I*B1J)umHnyRW~-V5F5=8zaQTFF3*(Zf>a!PmdZU~0KGaLp<0ltllV7>=^94OYTDCV?+@o2vRv)kuChIQ`yjbXWXUHeJX~r>q|@2YGuSDH`o=nV3@3d(Z1s`{v$RVzM1+2o4n$YlMo7w{hji|{t(0+Ni}MzP$*H3C1nE(th#nxeff*NQQ&Obj4vfR)<#<C%0?>o1MB>;%s>uFHaa9A@>iHf%qr`;FA<8CQC0~>LbG##4-@#zdQ+ds3bBPk$s}l)g>ug6KV9qfRKyo2ih~L-?4J<$)>!=DXw|{rJoKKoGd2LYs@6c!BtIjYOV~>Sl^t0OEU5Rg3)gpX(>ds|U(re_qR`T)*Gf7`yYVbLKyU+ZREA&s)>Q+^e>Gq5tkuP7hkd7K{i>F_)FkcJaMx6F6A!9>WWCD=sF0i?gWh=+(i`jz{YWgT98jFs+;q=049sQLNnM@eFmc`5)mJ$-Se4YbqpF6gSHB?8`
)PH!xH&6x?f}M49h&cqV=K#mm+~cCel^>I@L3FiY%)IC63`gX4#E@VVbu)MCkLe{g5n$>N;<%j}`8YA(#DT;XI3~Go{^k%JlnA{C-<@@d1esmc$~Umr@rb)a$~h)6KIygrS~Heh`d7&jiyAjz96ecNFwPfVb9;fiz<#DhDp=Y=f*sxjdx>+37b`o-;FtUTj)U*)3QoAiFmniQw#x%YIvh-vmf?s=AJs?xKYUo9N48Hh|MI7&g}z9X>F5LYmdHxd|HrdLQXe~K_=3Aj&!m8%0N!c$_`xTkDU1fg1j4mQ45#uB4(|^20?@$r&d{<gYZ<l-jkpfyg;j$;>tNmo6YH$t{xhg9JwP+qx@tX_nQ_Z5ejFp3;l^l(Byj}=H*R2f_v5@v&$TC;lP5_mTimm5dD2zGZ=OQEL=gKG*Qx4)9T?I7|F)WQZ1gB?mNH?bd}M;D0Ae*Yhef*;Ti?OK4GBI85rqCWt<PCc=>HL#0_`=J=?1G_OH{t40>4yM^FN+e&Ech^wT^oWf9`*w9{6hi=obM_qUPsCh~pJF#SQrzExr$D@xY<ZDi*c!;>a`+#DonxYyVDzV6_Zf=7$I;yaEWCI2@Hx!|(qr+Nze9OGp4B+cS<vP5}OY)*mS;0Xq#8h{<{n7}WhdhN?<w{2gScPkmD|qLZFP_)5Pt`1=c&vfy~@OlY8bG9lhdQbh1*v)OKh#}5?s3@1LbSv*XIsqy<NiF#q@
77ps9+?($86y&R6RuTIEipwDXYT;Y;WLmI0W8wJgZUeis@w08EXPrArl?4L;J1J5TuA^S*%7$u|u7$X&X0WJ$_Sv`jM6-WZPcbYlj1ry3lqXFEqWlw88@6|UwP=Nq&FLogbrPm?fd?kDDto@OTBOResg%w5)^BrwQnm7a0WeAeLj!C2&kEoN9(i^PHD*K83i3Eb<RhNne_cR441^>2Ba7@@ma1j3ot=fXs8aw^d9I!VMnilJ&#<Xn_YzhXFg04Q&df_SV}n_eBT`IKem04D7#e><J_P5d_Q?Wss@c%m<N5Cn2r_YkBmvL>%bY;SjsDP;;v62#SYYsq!G%&baZ%E3%yjIdCo<Qefw1Y5=~z=Y2Jmxw7e_XI4^paBa}>-I0$Ae&UDhVL$MbODZ{4b9BqiK!WGyXy3EgfGlV#`4@6stL8gZrGXO&}%m|KJSNn>uiQfCBiYXo6b?7baR9<4GIjt3a<l_a)5J`&3etn_#>3uFQU^h4km`g;Q?i0w*QiM{Ss_o7H62EM(%aS@7U#^`pJ{9J#Pw&IIoge%n`I+<8^&aMd$4D;RML4hQ1;Qod=3<`)NR_boYpjn;{o?mW^$`bO3iX5xenRC~qN~CEDPB_TR6Nhl0<j1X<-`&69S#<S@Z4!7n4plUYaYI*KPqb{EVyC(0Pgs>egJtOSY#KUSMbGHGnv7jk$WQA0mR{s7C$A9rgvP!zrI~}(5_R65em@mv
ZD1kQ&RFKL2z;cF9`co-KkA=oZfM9!i90WbO_9f2a(<S@B=HH~ns+`FY{Io;5FbI2Bd2_FSjeG8IPi9LBj=vbFI#K(??)Mzz3aiNpK>dfQxghF(S@E3_?OF7E?}t~!Ex!!e)Ni=hyNY#Z6^h}Hh|3<xhynbM|9>J(;5E@0-~&4#biV?+PTwO(;@WAv%bAhhchH7js@f5=wur7b1gKBI?4D8RxllK(2XwV<!$}L7@5xi;n>{>luXOBIEw=0ikHIp<N%1O%)d^g3|rK>MIHzbLGx<!b?K}G?hyI*hEI;2b3{D$kY4zkC!ky!Z$G}yIc#;|7}sH>O|hEX8We15w|ja>YmJn5N~N!@CQ4nN5Ui7pwDh|TmzY5SeM^Obbz!&<i?vpU`8mRTh^Ut&pIyJ5E37!-_!I9yAyu{{8Klo}?o`GieQR|~4M_yO{`E`>)phg3AfkzWcxZpLTmms?gD8UP840;*+a<YSF`d@fBx(mKerNa<=bGep7I14fJ1E9`W!rKSYJ1!=cFXL|D!vK1v_#64ssKAWv$ut|ByBscc=(j;q;LNIByd1rb(d<n?bRVC_RscXVWPLSCVo7dCQQL^XCw6s)ggZCx+d^FmwQe_&mUX=L<<nIK011Ukt2k|v~cp&w_R<7Jdl!Pjizp+ncbHY_X^H)?dfk0Z3pYhEb3|KBnb84CIV=C9|5yNb*1Q)!rmA!C_F|PXFQcH6D%2_HMQLR
DJ}`tumd+gh(|DA)r9TT5U*Cu!4b14ly+*eI11;2r;%TwLx|X<RWv=^%4&D~a-}bY?1;zi0DmxUCQ~*+HhuaVIlUByfW3`<^t+{0)n#Ko_+-nYu^FtjpoGxF1Dr@74kKXVl6S~~BxIvAT+Y<$pDulokRj5C?G#($W(u$Ie`IRv{odFa-1wvI>i)8%h}nmq^n!4qP9m{pO`B|Kd4+IP)LJ&;5o^+%zPB(Ek_pJw-v=hQA;Lo9cDHE<4%V=t?=Wf}F^1K`SSn_bd5rlGtEY<v>mqq_aR-C-1rIjak2iJH{<eL?m`cT)gyA4DuE6)f1CVH#1nyFYS{SNEObnt4*~Z}2O$*GMJl*cJFC(QhDjg4x>o)ux#avqS7@V%<=4C0(ue)4TdjO%W2C|1m;yI4)iBW)TfrMs3^}aKYPWB^)DS)827QT%Kg8bE0^UYrG)p70T6=JzM;TKGPau*_cP?~A6ZK-$mrE6e1EFo4EeWcZ>P@w_fApyb@hbOGlsMY-5VyZya8DIAgU$GFhUxQY+WqE&^r37`-a^BF3pkl98{y+C@hs?LaewQUh%a?T7TwJ%`MlmZpC2u0*^ZDsJI(VVFpb&Y-{8{;vAnd$smQEfo7NpP4R(Xm^N)U69(II##tvh)OyD3{NTY)=N{@`OlHd|myA~DQUw^rG9+6NduJ*{VqtA_{6lQMfC)n=QfLV>?~DL5Taa|FV9ULxB7H)DCm5qaI5
#<)f9bO*w=AApW|x*w1*Mk|Kq&=LXPB_96Fkn!Fcq`ygpiq|C&R<6VmR@xxrdo>Um&|Y|Bd3G&wp7gxFbyVK%VgM1Zfka~a!p%&i3v(S73||0e-+Sagas&zz`E#fo)B9^^j?X}`0j&e({Qg;|r-I=Q@<>>Aj8eD!K0d%-mPnLWtWb)e=<u6%AmL9>+4~Jv>L$3wDXP-7@f80;{fXb_3ZBAAeKpKbhO*=d+acax_qWts53(Y|WyIQ~RRCWwCbEX00avH6s#E7P-c&AIQ6iXxjE~%yslpb62nY1)?%=s$WQZT|tC&8cx|t}?VcNCEOP%G+`m6h%9|(DZgl{VAofHpz@>rh(_%nWd65*3R0WH@jj5hYFgr~LU{CK%4Drq<f<wI`Zp9R?!wO`Uy@Y#$<jV#y0f3j@d-w<+xg`&-(rSjI@rv7p#cxPk<f^QfO?e@wC>a8wLeYEev3WhMnO(sPd=5SXoKs-W2_56#Mks-?YzccTJ-#nt?A&LQKb*LR1*)Ah7P}q^F{-*N!Fo#8&_*zHom}!)Zku~oCVM8V^N`J`M-h!zFe1P6zZU(RDO<vDeW<O~3@TiE}7%1K|vx=4{vy;to(Sb5HstsaK9h!ycyYiqKgex{s1>-JeBq4q*9N{Y2sb@BGK*+kKkp)!PhGFSPaB+=zWfWI`4Zb0>RG=&>@hm+RC2X@bPUj@nV|`2Yz|_^uGijuH8HN~jEKw;VP(HTG
js)T3AgS?s_*M@>lRDqZ=f@H@Lm)Bjf<=Xt*J_(~7A-mnzVES+3EECNxjV+~@Mpp@IvyW%81|#O1rjLk>ayzoihuu5^fMgrMf!|S%=V+oG*~>2T)@3^r>BnJ$Y2fx_*%AC$;B-(>%YVJBh72J@WgOkFqnd|d0ZCX8N;V-OACHAa7UX_1X4pFZDAJjj8_mHs!b5x&=8XMIqEHf;opE2a{q~^QP``87<)*D!0V=(z;6H}>nx9E<A~0DWiR!+tD3X|d%BKZ)PQ?sWbsU$zayLn3Zs>o8)}V9E*{7i22921?7k6tH&mX4Q;N&C*mGt8-HIZdS!VaR?&T>1PA9_b$PJZA0a-J7oLT@QKX9eh=P4sBD;Nk2bUeQK{ci8ON%FdHiL(t$dc<Qn{S9gz00BjLNdh93DflC_`h@&%OY$BI9da-Kz3KBFMM(4sO$q+9Q^!q7TGIFmk;)jbR1C|}s?jTXj%*I20u4<y%;q3KB1{atkqm@m6c=6!merwU27=2Cl~>*NvV|c~(a!=3!||GV#k@DHlVElBf#_VQtXSNi{HJA!qMr2tX+I>ytD`UyQL#$+Au2YhUdHTVW#SwJ<$4f|WkN-n@jj9QFSx6l8RD>|Z@SN?L5$_#yH`I>z9?kL{cLL)Ids1-=(bTl&xVI~EYH5|YftBnsv+Nn{ZbHd=)_P=wI*%UN;yD6s+eBsna@6RH=?JYam;%Z8Zwjbd|@%5NnBTX
c+T`G(@C!zmCZ^vAdZ2xWJm&mh^$M&JY~71VuW))1uI9rNVBy<2j*LK$^QG!FEZBz+EFPzU6isENIWs%+h{a_tck?hvotL_yInastzm{hjVmRS_)|`(uZ!!MuyD`d_VZ*<2B7Oc3A%8m*tQ=pGz!i#uc`&o+%m;hT6!|k^xmLILNVa%`>DvlewJ>A?lWJ6pHrc>XVVTGmXq{S-`u8^N;xS2OM<f)amqo&ltGVIw|VE9c`!hGB-NpLl_75Eh^&e0T3UfD{8loJNWYs}=*R(b+7i1GSM0J#E&~$J0T?~SG;9-D$UvdO5{ou^z(jSKgEO9};=QNwIjmI54SbXip`d%MRdioCC{Fcm&D9P%)#Er}#K~^_-Zl**3s}mYppsNHApLwvxR1#IEgpdn5nr;gDXB~D@o-DcBP)RIKNpM3$nj`O-+1QJ>q$sekT*}{JqYVdNl!=Cp5X>Ew%1IQV1lZGTfdC9A6)~cfB;}t__bgJ@>Mf9wz+t$!c+OR0={k<R1Se3uHcpR+b1*tb$9$ido5w}jC1NfJ`@juyj_&KP7jjV9UYL^1wEW$W<<bS!vx#-NC$;7uOjA4Y6@K@-*6h4&8G!rQa`cIWBHwe1rGaQR?|k$G~ritko`fGfkG4Njx@s8MwR-AtoHkwqA^B2ZIdK6W66nE)VOGzARTUFrmqyR^tj-bd`MahUS%(mQ$3LGXw#RV$*4|!sA}WF1&>1ZT9OnJ
Lb$ReN5htxo3ke}!Q-6BSn|uxs&IB46JM8A1d6sBuWyX%Q9me-gCHaYqiCl;<z-(79rR!sSB#I0iGAEH-o|&@4>bx?5J>b(y8yTnr9hW$ZKRUCmRVSSBs6fm&tHJdiD;_8MfIgO&{{OpI`k_!?~5RX=WKWP5xatceO=hGrV{mHxjjVw%-a+b0m@y<36?G+-tq+@ZBVqe!3|$h0kG3WmQtKXZaca`FNc^16e8`nyv#|%e+JXB@EB>qSS*Js_E$oI_xQ}_dmBQ38alwOK)RI0#`Kz^cVbsF1CiyY3IL9jRPipba462Eyoc5~@{r@XC}x0s?__jN$0!}TxGne?U6sF6^RAoD``walR%H2Ppn`B~1}`tTI{qWVljn=<5-~ZPf*JfswNQzNgE8=IR$|Y2?pCN12|Rx~IEr_;%(Gomo-hq6dR$H?B91prr=Di#^=!Pk#DyR?MgbGRa$DArTeSy6hJ|?+q^6Zb$#V5$%yxB{scTrAG7{JI$Ss!?FZy1z6idOQ_P&$6$S-+z5p64ZB=PJab#Kr45}AQbcF^;{j}VMll)}}@F+}jO)u~y>c|k`rwceI26B=>|j}1I3L)Eof-(*;b+`0+0vimDn948H-BAw;Q`ZblHTE1UHbq4|HS=9;AIMjPA6VuRv5jw>k&QJPDFS;f{9`=YUw;OQR90VUc_h5@OT@<-g%_9KjU0m=`yQ>WH#|nuDjx;7-=nxIGhm?z`
_Myc$T7R9fp{ymX-Q`d{vogq|V*_#ko}^%q%;s<}K!o{uP1;lr?R?qE+E0J!Xh|55KaBnG3JZGPMh|X2x_52c9YWG0Y%H30%@^7}(~853C?f@1C0beZa}7EE=X>Q(I6ATPy-AY+&>{dgDIP7auFZBuCI3h0htLW#vJEg*;pY@wR*GcRc6kb79q4P#BH`)$^j;ELGzkwa(V8yeMX>9Feaw=CQ>0}F2;VDRHn-#Tp!3SuTpOh)aXuzOrz#<D?gzAm)Q9En0PF<JxfPk*P%={0uEOF8gzc>hQl)%eAcY5klD*!qnHA!~=g?fj`+T%t@rZ)5k$AM-F-w@|QuFdU+%s)PfnFGpTb2niHn!lnR#bv{Rmh+<8q%Qy8#;m3Wm2!LeB5tcQPtl)P^+}39lh&#YFP?vQE8uMEl@y#X~*{XT>ViHEzH`8zlu<Rl3XcT%*>M-&eoKVi;l9wQT4i(Pk+#a7dthXt7r{UVK9D?_g1-A&5ix?st$-JmL=K}yz_E2CRoU|O%swLL4gUH@BRQ9B`mzlI%NuhQ%l{m3ctey0V@vOK39u&Wz9VN!Sm1XCekPXd2<m3rvi6#Mp3HWLV|VRcJNJgw%;bm$|N9i>gCrmQ0?kpM@|#)Tq1^+12*7lO4fHC)S@McL8^xz?H)x=x%xngSx`>V+&>3_;x7!3p4%d9ejBZgT6oSHsU*4Zw$eB$>?KT3jxv{S0n#qebmST6=H)Yf
5B`L&eF3q)jc}0A7^kT)+ml2}h7GkQyI0&^x-LqepR+6<Lq@fLSf%f1B%LO}+;JghK>3fg=x*a8vd;CjlJOtX8s%ao94~U;$;jK~MlW*{I5Nd?{^B%CYV6^ag+J7>UREMea~b4;SxS(VV<OW3Z1~6d=GhZ43}Yr29$Uvj=8fi)QCl5I{q_G*)X1kDV5)P=y}NI6Tk~cL!(nn$LkKfyUXG9*L;oh}S~C8dBc85~(yal-{q<$2)@8le1GJ-+>+={FCc8ldmvU9VD^kFbr<zTkF$x0IA1yIM($1XF`NpbAH9EzU&i;W7BP2;DzX^xk<CQUmxkdx27MT?uN`yURH9U4Uy7lX8R&CTXBhclGAEtwdd8g90I3;#AU6w|R3~DA@cuOK~sT?M5YJYYQgdf!5W)R1TeEsA&ewdfs8H&bW?YmShrem$bOz#yfU<BR-y|Of>fg@_^%cxqu>7}md-(8&VoJFy|;T_SeBJS7JS#^2}1_B{p6H&Sa`CV#VmG1z#<3dESQFvLzIVRf`xfxxIjDS`?IK!%2VCGh;T5I*iaZ6z(;)+de*|aaH+;ys~2>;SIAh6KiMI#FHsfVSg_7FiN!xFpo@ga2dsy=U+`44XYoxHro9>=|x#6-d!s+>9t_IhuKcr`ofu4B$LzFg9{u5EQ@xMl~_!Z@xhN1>|^ca<abx3!TEbeAujJugSoz;+H{({tnHC(VXO<`HWHNGY9O(c0}-
D5*F#{D|Ev6a|Y)do~5y^TzWtP75F8XGk(HK)V!!>pglhN=vTnkHkz8@o_r$Z+xDE9kwAE3HQ&D7C3Ny-W5Zm%mB*8^2as*Zp;mR0Rn-WTF7lYr%3WZI-TX%cGX!NSDG&2d06an)xHS9x*!{&n?j1(Ne}e)($3CWBW-d6B{CBnxUZ%Cj&@`9-n^QH7=&6$Ry2hf$>k=rO5{Uh&stIBNBy86oXRKbsn+y8kW}QN(ro}>MVo*AikJhBrE}7|CI6cZ<A{|n;*s}FI1M6MVuOLeZjN(8jJh|yM+shyA>{7w#B9%&m{q6lTVa9=czAr;y8&gEt@~_(?gzYI4yyWe$hKG;ybp@LSyMsm-uO^0{ASj1kE>LrJ`8XxKl38iFL|l-@%O6zb$vVIl8`$Zd67Z!a|8|`;8_2A^@4^8Oz;<hhgj`Nq}nKUM(ij?ea=CvXtKOlQ>4sg8iEmLzX(M5wzG5(@NQ4t3E2_*Hh&1t+nl@)#*)dxC2ZUqR6FvpJu?ThJ}s$m*RN51RYv2rX`9QtsJ0z^#G#?x3sX^xy)mKd3yeOI$e7d=jSEEfc74~o3a^xAN?^2igTTyJWjrh;A3>=BcHgXH+NL|~GE>D-uR3GV%rrqU;sr9s=kh8mEl5)*My8zX$V1WWP}XP|y42fM23vmG7j$<Bj+MT?g*_<YN4AFwY!yr6Q3wp0L}%9ht>wjJ{r&)!Zh1H#s%6J&9boNN=V-?Q
<1?1id~&}J-jcaCRthdl)KL4|_y;zr_G-cC2SaxAG9@2Zs$Cx0?GB-K>%nMGw)LwD@O+TzklFS%t_t?;@74gUuT_aCCYF+|&0f7LZUM`yyL2d*{rxS8p6Rp-#gKunl196;iyOxJQc5m1P))fHP7LPn&F~gGx~aRtK@10L4odE*tLt^0Mo+H!v49_wD)&>&Y9(+4!X@A6BBXklMEUqfH#k#5d<L_Hel`hDftMRuITv%w<eNv<o4-1I5?*7(FA+{Ph`}0m7mM1+)b}k+#Ty~L$dK1`kP%TD2BQi$DR|1%?!#q<;UK7R5d$F-*H(dHHF~IaJn9?*!pmwa=$h)x`E^;^yIYoiySN(%e<OEjXYZP@V_)MOB!RQT$EeY{dmca>wy^`0jIJi`ml5^o6k9P2gA2{GzfXk1p>JL+O@y`T#i{*-$yUI<PD<Q_Oq!R5vz(I{kF(wZF8b#0wS3C7uWM4h5w$!fh`iLtLWOE|QMnQFuEM`+d$5iW>4H)0v%4nydFotq4~GH`we7lLg~*wMkSzi{$SH|p4P}_pX<YeJkMO>Ty8prh{R_M97)2<r6F(T5W~2W3!o+m|^o+oDtDvSaJ2YNeCQXTS;sn+sN1hB03C8zvE7L13^TK&?=AzoeRG=kAF-w=SSVU6XFcN0Sk;K*2>InnFIzIg7vif3ROh~(|xTPW;@tWa;wtH5S#e7P9HnDRSK-)}#AjFa4H$*@=>(h?3
{qL3*_Dv@>6?gmkYKZ5dni76$PDQ(3y{k0?{|{R=QLHzzZff|44e4uoUBtGZ9=hkIy|}{ZcaA<OCl>c&`r1?K<|o-6L}7IS&BsU85H&G_b;qkw6T=&fn%iXDfF4C+Tco?z78dT3Nk&g%{{%X6J4@ilHI3ceD`7P(>MzUaWgUO}l3$V$dV?tT>9a2li%VW%)5ZzW;q^e)gjQcb_4n)0@Bu)lINJ{C^fnxt#ofsc75IvO3*M~wyHoY%Dm#{bUzoT(2r|RKVouRYrE#@(>{vM=6{mz&l}>`1=djtM_H*!%GVg4orm8G}PqmnBwz?Bkgr~wZPiD)Pb<=CHYAIg#s8Uq#@slb|4`OkCK#;9^_hJEpSb_!;Ah_p_5ZC)BR4_cr&G`Uv=Em*nqiGczoyq|FkP<;rekQxqL}eEk1o;TU;9UgWeL1pA(N<Q+;?*2kV;?S3S<l5bhcRyk_*jQwdvj_zjYO%Kz<W7s6C1GsD3Uh2C3HCaP64&d;H+Ym{{Ti&^}b41A=m%u>w5`EK9bVH1Ns<^Wx%gTlY9j3;hUS$d}P5%!>0X#Mf))`ZsWAFzp7j-4Eu??f&oPS^F6gic&z@9O3OtCIH;Q!HWOX~r@m&0`f{>Lh$Cbjj?zC$WvqvZmy}K)KV_s;F~A^0g?>ZYP+&5jlqN@RFT@e(LjIQBZpX+QE{{|T`J>hB*ZKtSt2e|x4d(P@a&1G&q=L%+;qBQE&@0Ka
(Q?4lyNHIsZMZh>xQ>+D7EUu7|Js6=82TC8a8r(arvmc1Ri9s_nJ_HWyR&|)J`*bC-+4?C3jooK0aJqOtut<)Qs*aw2DP;JnBiw_xc<82GpKei=qsweXU!}0MO%v_@?W;7;NKSzurV_WwXh)*L1pJzS*QA_`@uoQzMu_g$)OTd5aayFF<Xi=H-MHlH4$}4G!ISFAr=R7d!6|ERDW&lQVj}@;r*dm<6N0KNC_LRj<!z}2H=yz_jWTMEtx^_Z#Yr$DQ)8g_c1El;#T=<pFOH;M&-IE2U69!NbxbD=-*pp_a32@?q*%vpqTg;X6PX}eZ%_t&o@Lt+aZAFvRTmC{|JuY0$#>UD|re)P7%Gj(JZGVpV1YQUzC4>Gu6;lR~B3U>`I9<h-#_2W(I_DKt)cgo~p}eX&F0f$FUy8UbyDGt{&RF*0#LehV{2WxQ}|Glt;+SzapAo0E)?y#~f*Ks3>mznq4*50Y7)%lVBZs7UWXZCF4(c8M+K<hSvFsSL@Y#vUXMI7`He!N)@<ez}QLwM?Z;;;Coq5=Wq(Z9=V4px4d%570rIn(zf5vt4(ZOmpHIcn3{a3V1?2*sFganKn}yX?Z-F(&>J&=ivSMcLfo}56=Ii{)@7bW$~tfD-EXyW@2r*(Pkq3w9maO~aL!Hxo++t@i2B{P_ao9XnrEqNiFLgQ;dCm2&HDJSvU(Q9RJe?q*3tdGzT5lVWSH#+jx%4y4GJ^9
^Z5ziRT^X~Fm=-db>zE7k9cB2WO@Nr(09FCRwl^a2lbM|>_*xXDn2bO0Im~qa@JiqBuGBPt6V04c9b`efDA1{12}_+5=1Wx>2A0gHLN!B;nTXziymqTaHK}xP|?h0jo>n$J;d3GH0t9ulVSfxACgjZ(4~i7jrocusWqIhY#+?CsoJE2P>y(h_qE!QM;BYOVhsqC^9psb4>ddr%_TmO1PEy&31e9SCGBE#yZJ?x7_BCnRTWz8n?~I4LDwd*Ip%p(L+mAcgnAxhnX_2gihi8c%LQ(zLB}533sF!$<Vd5(Igo4-F<m~D@aQU{nmU|gpMCwv_sVeHt`|_QI~8ZcLP0bqcka2>Haj0hnnx}G>C{X%&QQ@K!k|@N%QsK1qt|==eg-hZ<LJwbhBU*Ug}?q2bEx2VBfmcE!KQ8?jLB|W&5#jz_QH*U_z^g>Z9>4gTAK73K$H~qc?GDj8j@4TPLO}rgY=emmypt~pF!x?D!rd0_sN#sPrt3};6g_Iy#QqoWT|?PFMNIv*1a<ZpmjTO^)?qx1QnC$COv4oFYrV4&QUN%KD?D!G`YFPv2ggK&AaIhUxvehd0^k@ztm*ku^aowySZ=N6WJ6sIZJr`GcMwf<z6*>`V{W@QY7F6yEH{{2Vu6+XE7z&;NR-WFQg5fujf_)lviE}(xDBWM4PcRjLN-yfEbE~h@G&GR#S=yR+VML#_og;r||jr0o0Ts&DGB3qdFgw
ISA#D)er19yRmi#KkLfEaX-Z6{{k%RiA9*unSfPEj&_$eT2?H_L}GW2oqNtVjto+lOatS;GxSSV@?#Nwo}`cTCB^M46O$daOKxS654RCbf@0?5;T-GVQj$uZhmvw{(_8vOo%!M@eE$UaJo_idZlyyJ1*B_@E-tYJBJb{R$w4R=Bs=GX`@NJ31Jts8p}DjaELHBCL{yw><|~qM{N=x(aAE;EYAo%-gtv{e=!@N(92EJOZOwqknLJT`_2mo0ZxyPI!ijP|Kd^lqC$PxnkG$UfM{Bh5TMEtP+<$3~B3hc3*=&OubT2@nf@;~kn$S`n_w4^Gtj;r-{6|n51QR*0+9oF47X;pH8?NIEoWx~8mWNW+3f1B}YC_hb=5R&;j0kX^Ukx}UL70=~5+;WV2HCQfC6}DvJqptsK)-K1Fz3NMgDaP;_=3Ni0wR>4)Ly_`ee!Op@2l@=sRy!9rzvUke;lYW=xuKtKkqdu=McBfw-1b`hENe?$}K(H4xO@a)mS<2##$|YhDhyY@ZIN4twe)xN65Qc#Al+*r@mx8c1;4{o|I(q_AyCq1n_3aMI0IgZm{@(X!RW}7UNKi#@T<t0ry=PmNe{xOvkiQUH5|rU=az5`U*BnTfVv?<0hEds@}{rp4xeF?NKBtU6YEseYA(t|D}^BR|T>kyReRTdgG;N!m=MKfYYwm=@kCW-FuU#V}J{37QwhJ3vt$=RJX7UL{O~#?lp;H
sEvOgS_`wx*LPm*7={I9L2>uWaVg{MnPZ!_Ud@><C@l#;&PdOtpVM$^C?<z48i^;P^ff_LoKxjoI3qY@j2T=-I+<2-gR~yvmwc}mIgP?)Y(j??Kr7DwZGPf2W+y$PeIMTI<WrQQGo>{kmjj;Gf^H<?*)K*CKjE?J63G7;wQmgznyFIZ?Om228KqSU+sOV5`s+-fA2N7lkSr*NwhRA#BIGiRwEZ_RSv;R)L#ZwKN-YOUW*{pRp6)#E<0}32z=7J3K_K`|WCFVt#E?0&x_<-W=g+S;E)d{hd+dW4z}-ED{JDw2&nS=oYRicSQRui3=I9S)jEHBU96wgp-||*PoqG(RFvm}NEI~{2p!v!)IUOBtk4c&5@j@3>2xAt!c)8M{g6XzjEImlwQ@CV+3+u+gYK4eU9I+Cv$@hUUT;w}#5_vbzs0yPk7#;j;Ift-d764HKrLt&95-t#9PN>wc_)1AO7d=RPrVP&6-?H-YA1^6a`y*`TR}A8&S-5=A3}r#%b}9%n6mFdVuq|hd=96{JFo+@GCZiIcUVATy*N&O6FCz`Ij8G?{no_r(!oNJs_tjN4Wrnr`YcN{jkBX3HJ-G`9G-ps>q7OQ-OwTpEDY-Z5&F>A7&mYVzGvDtXZ701#DD8bXy3?r2w=Q4)`y7!#EF9S-YjdQe9}$y1XlsQEUfaIOF8PQR36*7z$p2o_98l!@tO4Ml=Nw?%|Lg7JaP_r<f7+W!
`QTW3Ev>=c&iBAi*<ipCgJ1pFt93P#{wc1KvB}6ose=G=H?1aE>d}l^pxddwTz~FVP-Wjx;r&HZ<pcjPtRDOrkgH%*DTm>pTTp<6<H!x)RD(fO+z*!Nc)c|CrjXRg%G)Q;EKf5x?wF}(M(K%!6a9tvCNe(}#3S0-N3M`h&pq|h?1K6DiHMHkddYQEecoA1CB?rhvrhsB)E!!~K!K?*Won<W%=I}US|HJ=5v67n&-{G>`C$T9AM4C7x&5NiZ;E4ojuab8IZe{56?lh^({8aRyt2f5#UD|5KdNjNk%_uiFt7islG0_3{YIHM?K|;dUkNtp;t^e%`GSP(|Hg^lCpLCpjMCWiGBbVDDurSK)_c7Wa~p=3m4)i=>X~X4S4bdVIB;eaOzWlc%FHe?JsIj7Iy434k?XVGQTTtfFgW{$Z2dD11HNoM)$Y0by1e9!Hz)S}+6!P20X^+ACL}#Bw-`O&_?h#f!(sCq$WOrI=5M6w>H8nrYFexwTn2<w9I2$(S?f4<L1bq&EI0%nhJLZi{<)SRwA)zj>ct!qL#crUxlT+=NgTO>X;Z|@1irk!=<5VhTS6(q?2rf)KvSF;g<iem>fRC<iv5ZjU2nQlvZ`rWd9w;@EaLm2(}=xH{lr4CHx#IR+i5omjCi-$#{zb~i&}ed6>vHjz~ym!;QKapvXP!@qlAqa=$CM)bz({P;K76d;AD5KJ=8wvLFj~+I3I+PMAI9A
)lVo>oBgjztToiMiYhj6A=bg*hbvHvF3-x^v^>0J<5K666LIW949%*`k)|rbFjqI3?aRAJ@BIH_XSIFIEMr4pzbs`w9cdz2Gh;M(#ptd%RO5_N)YC?movt!yK+915D4Akt-|Mb}P0eQHx=LyjR^_zvN#^6<h@F|Nwik<%>0kJpj1d(8>AuP-P`x{)b1&Ozq0^}@iOIwcweQ9U7g2>s2vO;pb*zV|s%K9fB(@uNJif})7Oi2UHSpYZE*OFW<qqEvEN*1EV?a>Sd|g!zV@7AE*vISySSj$76Nw1xm4j|ltzt98=>84S=#>wbx9W%Nm0zgK-)qiMqh3L_^+0m=gLSv@qTefrmOGp1jKO6F^_6`91lV_(D~w)Gjd|fzo9;Yd48HHiE`8T}0u0@XicHw<yw^Ii#QF%e1|;lcaWtKZa4;716lia(Yp`i>-VG*JVkPW4aonx5q6AC})yisBU!S*gDacog`yKoph5U1%e3WZY1`)fs!=y8Ev8Ry1wOED^`|e}De=8!cxE#B$?WLt8#T+R{&+W4!0;9WhKG1|?Xp<>M$CP0(E4%BFS3gn8E%|)%V!LZqMdtNrx%y+X*6)U793hzBDfk14PE^R)3J5It{~<IIKv!IG-so>*m{jYD&*;U#QR`^+|655Izf*mGv*oIsKyCQ0I+7abfFW&ppE^4<QglH_@U08LqgZ)l0oU?bm92~@oqh7+9NVU-dniCkez+vv
YK7^Pcvgq7-?_>efc{Il%?T!2>e;{s+CyM6d|y;KP_)F>q_f)XYo*b@>ADA4mw87{HwIw0To{|u|BIwDk3j4wn(UErb7L?gVmx_`_$yMleJ_34EK_A-$!a?<)5W>{7qC)ewPN>TpD_xx12n*C<R!b~*RW|sr6uoOn}e0d-)0+T;5o2GLkC^%&o)TuO8^9<_M%0D;e(Vuh55j{B;J{B)?Va`JY;^jG$|<#;$JOn*3_jg_pxS&B}PY&9o<S6Ym~|`!-X+)w>acSr}`x8#Wzw$qd8{&P#dZjW*@b+$lZ_*I}=%~NV%2g(^Cj5FUPmrJa4KkLpfyX2uLp$?#4wuz#~)kl`|gw8z&<ybT#6b5eu;i!z$}Tn*|W2`+)2(pU*B-SNDw^CpHpe%&{GgSSbI&w*R7z6@PT&zMCFXaVUPItB%L~zXiq7u$HdANftVIKd7U%%_mRrZLZ16y52p6D_Vv@Zf(lF4gsDO&6p-#sRA_K++0_r8~}5PJ$ExSq$A=1vz);wX2_-`l0*7LdY6Y^eaeu*;B411ZfM1=3YHd7ws^fc5!oj&!5O%A1Rvy(_pN&ZNtQC8Zf1$Eb`?|S*M&$i=CzcIp~-l`9fA`G)|rk@Xh&{}(^AF)i86i-ikUdVeQM>z?g$}lmheDU)-zzgV(M4k;Y7c)sj0G&{xmTUT46%WqNm#jCER4ms>LAQwMxXjP-{TH#jcRwu`6n{&Jyq*w}X#<
WS-J<7af)FUparlB*wb$@nUoH{qVN(id(QO)E_>4U6F6(LTKa_)$ZpKwSF+dkMwp4V#s@*gJsaRe|<+nL|4RIfLu?Ql<k<_4O!NCibGfM-b;y$;HO4ki5SAjyOUA0lb_B23>;D_H~6NC|3Ya(A|y-zlz-cRY3Io)Bt?re+MEMH9)T~;ab8)Ol!@rrX>Q_p#jXI`)(c{X4<I-^B<OuB8>}qcRBng4aO`*h2Gn&k)tExSAaRkC?ub+g0y1kJR)8?g7Qs`bd}n2vCK*#_xO_-+h9SRpnF*jaTp?`T&3vYoscPVbqP~UQOkbN*U-Z*nc3`G(s8bO)18PS}<cf^nSTwx&ZAe!nt*{wE-QnS#<q?;XB$;8u8m0$-BU$Pq*i9FHApYtgY}Qqt#~w^f!BcYmGt_MG_cB^EQ0oNtaTSApx>R5U%jSHY;s+e5lmRk&u}x{5%kEZaq|HUXcj7`ZO(U%99R35g6m9&3-25rlW){10ANomrNkx|8)>1xHK(<qsHJj$WA9Y#u*|UF{Myuss9l%wK(-PU)hX^5MwDE3Vb!`0kjP&;m;aa#`F0QNUXXKLzjWX6#J(Z~-f|;*u`N`o|X$aRV;K_?|s$q^$DMS=CA;+ng|DoH<(7?*DP1MPiH&=Vt*mpB+%kmBW&5f?lQ>ZnjRXS^)t-hkzy@u0}Dbru+RsF9taiw)4H@VmA+RmjuhN?!~O3zu>!=pnYIh-K1d4>CI
9Jml#J!%GyeK7Xiz^LQO@E6S&>?abFg8q%CYBMPn7U#BS)>89s$RU$Vt)(<81nfp=HVE6Hd-)yd4^WP+G5@QN>XboI59>Xo9qVyIJ&8s{?)OX^`q@5wr<0FwV|E<vO}{;rMNer`io2P`te3P4zmC24Jw1cm?6mfYqe_Cv9F=?hS>c`0S;<aa1=3Z^n3Xs3tOlfJSu_LJ#9Efl!U{ptBaYGR{ipM=Uh~y{${L-*GG;qicK24?$-5E63F5Wby-SCTrQ=S*Q)`C%(Obe<Dp>+zX$LR)rv>pr;7e_r!G}whpVL^`db|xVUR(o93<eqP8UKB~UtfrUU_~rBGvC#rNIdxrp}_<RS^OH1*7oyxOFx;%0k8y_M9=yQl*Dk>S1w(?DtDU{RswJ+@0PWiqi0sg`1NJEtUi?uS4jLtNo7x-$Vo$&Ib&-R7fM@-&(;p=3E%2y5nyam*`8KAm~IG3Hu*b={z48Y(fvWHQ0hJF9Fp#&olkYx+3Lx84Zj3mhaFL;Mj1D}S;#e*cly(VtDH^q<%~v=pM?H2OZnUxQpNQ@SJ1CgT&yk*&O|T6jH-@VNoXU0)nP=S%;Ntx7m=7g{HT}nD)X-h?+j0`cpxgcC`-TEj)->dO^9)C5bzb{C9M$K`*q8r&w4dhU~8wW3>8OTHyc(EBW3_82tl_fUwt<JcMS(->RrIo612h`-tJqP8ti>}+CQ1!fthj=u$8eI)_E?hUe`>N
fP^?@kY+&`NQ~SIsAKq{5i=?{DSn0b&Z0pf+kgX1l5}myDh`w3&bZ?S0JZonGD>)A%@8;$+iIv}#ZKniZiOZA4yLhLb7#pwT0++pVO?BTJ+pjMpYi#V)X*Wv(q#f7Il(l*e$o~BqDP0XV-hzq7PR0`m$0{2zOSe_ewph%3kF^3CYKO*(&VBKY#+>n7G!uatf)h+!@BEm5Bp_1_9E63OVjm*Vjbd5%~rfq&Lm&oq)&^eupfm!C4PzAEK*@;iI*Z&Zzb^%79r<FlU{Ga$ggP{YR95YGV=_F6HQ5GzU_eI)2nb`sI>L>x`GpC5~U@(_nS*rv3sP<qJ6teH}x(8z}3ZDj?4p=XX{Tt3R4o0p9o93<sC+Y5599j;@y;^Ic)XGn0Vbh;eY&B(PyxJ?#7Gk!Mt~w!<eH<PU$)Sh}{;kk-HmzA=|-vs#)4d;|&*03)OqR5-<fZBFEHHTx>pkV2R&;q3)2x;Dx?`jD-<2kTH78HnULNvqANu`pkya2sOK59R>W;xNmHUM|9*7z+pA?C1rD8V3i@0J4H(1m@vC6aeI=}Lz&UkhHcl|I{paAv4O?S_-Uv9Sa;tJ_u5yT4<={kn3MGKfX9m#L2IL`9&Ch7r@!CrVDqf)zWA#Ty2E)KO5gYDOnHnuGQAxd_k&j+wo?4raK{(&az(v!8+QkdKcDLC_^JWQ-vH%&?ys36Y>Fhm5z%qrrv0J?Cq8Oh68hcu%96&n
c1`0;akBu~euJLOb4L;lLeS*S_cIOWlRNhPgpQ*VT7usx7x$o_tg|k}=vKHd3KUMBDnm%64?)iJQi@M2z02OBeEh(#SOxiU)${`P(!}Z9wKCyC#EXtGw`Gnf5&02G_y*Z<7$$66af+!QHZymH9`^)wcLO`Y&=N@R(Q<xY>p-Y9kdpvi9Mh5Vn==MujNf3UzV29Y+XX<YHmucF7*6@^$Ol2FSZ?y);*I}WKN$?(`|_JL1b_WrgCV=urQ=L3CHh=ek%C;DVBHvgv3pg(^OkoK`hI<ffTj!5EJRxct$WyjeB;=jiE%W)EgWqk=Osl!8CpSwmcdR$7;OQ}%s!nM35fpRmPwnZP&|{M4O-@s?Ns1xh2iy{G1%GwNlPkzuNrzK4jYgcx~^A;(#__N{=09S2J8l#b9gkrVPrfA7<*Cc+aBi<f^dyYX21Ag4em8JQ$cIGPt@?NAqwv^$@zKzN2<04ffd~DjVPm6?;JuQh(yqT{5(BhHFDpiUZ%M`$~nR0P;B^}nV%z8@~}LbEd~XYSe4rJ=<p+3!Om57f$8n5YY8GtDn38b?K1kfaI56;+`^UcDFM9Mwp?~Gj+awN^iB$sV8<5VpkBuW^1J-IAB<UT%W8zw?8I$xL}YB+X@lE@m92Z<tRM8-u0dBxEJiyyfJwP!)c4@<2ObTx*`y|~DZmzzgvbC9mPt9rlGS1ldc>TAbiiCOf*nHInkA@QGasK`4g%Xv
s*A{^>5r~m>Np;K&@~3;q=Kq@kRTyj5)*Fq5TamKc{FWCgNy}i{7C+jfb=p!;&+6{U?!Gw=0Q2T?Z^vUyx<raf+7Ud-y*ARWOWmJS&+|m9Z>&ll@A{7Uvb;1QTUv$Zav(Z0Z)nZ({s!-8Y`;h|I$$+eu+JMY0^*-8cRLR(Zxs4i;a6<)Y++-QC17YY3oXH_FcKD9Cz&@&Qkjh$1lGZ$P=`kk8jznF`lJn#a0J4hK{Sqdwx>`b1)q2$+^N-V=}$Lg?PukvL)R_b`=7j=GApvI!GgYs!toCC9L)E0*jV&N8*Xmrs`#3vV)W`aawS_X>_Qh4N+)0`$QI>+eVsNfm%z7ky^zVhlLjBL)e`BJuUVM4;+#@s+ry78{a`uwi>r%95YsvC0<=~q&#=v>9z%|=lfZck=Bk*9bwtmYj`B0N7$|JLK<q)j^6Rwy}i8m%;L1rj(BXCK94|3hF;2aeJJBosa_?R7BK5GZ2b%IZd)^n#^;`a$Bslt4M>_kD}%F|U*7B<Xvw%m3&X0@Vm7`YGEEHE=(sx7bZa7aPfQm-5YqyUj;*EO0(rVTfTQXfA9dRsTX+F$4&U9B{+BfUG4c8&SV@c!fn<|2adF#mo@p7^ZHVru7yWln1+R`xh~vmxgCyB*9%u)PRGqr9&}XB88qV%vDd6Z9;|8L86<l+hV2^Fz-C+b*Vw*kGajhSp>#0Tb-0?j6A7B^BuzctN!X-8j6yfGj
w)^jAmXrF>^9)<KjP0#f$=^6t#s`8em_Vv=nBs$7;MlE?#~5h%d*RExP>=rz1%f&{Gp1YYoAY*pa)zAlIXJ|!d6Q@6jy3?I;k1tPKX{HE2Lyn=k;Su<uxZE;!t~g|9HhNherGml&YxMoN7yL`B!)g%41`<|Jv-xz<d;-#&g#Y>t2CX@sCM&SXs%#u%CDhDWQoP~SO@~6uwgAso?!e=i;f576=l;^mb7u##9K|*Tl)nAPvWZ3wu`>-(K>l@sBdzXaoc?VmfBbSsuw8JkATUTbwdY&w9QA>4?y1HjtNs4|MrJ}=CDQ$7uQ$jYhzTqw0)a_ty;&M!~llLgia*VPCI8g@$NF4z=oA7>J(#$+y7P}3;lV37!~ur)gZ826-4zBTtOWL$z+b=G<lFpD?UaQ;Hr}4fMmAnWDQ<E+D#9t(*7HaJIxTPS0|go4mK;25SUvP?WM`Ku~cIi5Yat9v4?*?J2CqfFYPAjy5;r_N;>|0nm-Ke5>+CIu0~Aa3Vks%+el3V=v$yQkusLTA;lx%J^lz-(3Rj$+FdwnmK%%}vj80Z4)~Jf1Wr%-jRp7)PYtvj?&!p~DjXvoeNJU;e_vY9JM=>YiTg7q_?{K9(D968=lcs?UoTkDRfA?Yq5cV!h%<p;iCF)<GJkwiGw_d-0uKNd9_&|y3$9g2P$p*XGVfC`7?G9l+*b!fTw-|1wL+^j^>;Esqf+u4^f~m#<~jq0CA?Hh
o?ws9;c^6?33#fvs49-U3=<qHnYvEC^%Pyyek4<H7c~;2sN+C}GTOK(6EpEVELoa|<`D8`8|@<naI@t_DJJ$Dra$0%1`$Yv>I%k*@Nl-A_B({vv*9!<&mok$X=^%CoUtv%YH-R*3#Pr|dQ^{25Ev;#(rjV?-r^*1@pp&p6A>S15h4A_8@?zhndDhpX|?^3rBCMY+T}avRS#BBXQbW(dK2U-ywP(%qNb9$&G*SjmTv=Z<H*7NkMb6$N9nJBfkp=Y9H{1O<H%c2`fMCEE^gg4^3x=dN*k5i|CZ5#l1TN6ydDuU6(_zXd-O~ciA^K(S4^g_E-%a*L<4+Jf6!x4P<XoM40XTu1cxE2Pxx+z<%Ot0;h~Y2NZxRN+?63|>R#9-aAaqk_GpMZlXH}j(h*l>1d9}J7z+WEh|Afh&bYg0Re{x)KdZ`li9)6sO%|Q3#Vmt?xuq$SIYdLkU5@6dFR}HdH&9VsHm2(ob`_uSbIun@GJ$ROpOG>4uDv=PXDSR}^I$i^e9*fBfuQ<d1mm4oD9>^z;jl@99+&8fTXm(`mK{mV2eEAf_yg~?IfikX)R@Ry5biUEKe-uee+)lks#h*XEI`k=(OCFqP2y}-Tqejc86lrZv3mQY9)$;?X=ODqCUq#9LnYuJW-gBA)>rANR~a%tndvB@HVCJzAWE;go>Y4vOapmXbDfa)Hx#BV@taaRT?Dim3<VCIRfyGy?H`MuJR1Y4
5GVz(k~=l|rDmvATpr*c^4{sTs%imcM?(nDC);Ib2J_gm)Fp!nX5S(wcA1IQzaEWQ6``|0&MO+W8Jz;G!N|<6NhytpxP@&ANdtbjhl?Q&Nw8rt7|g0vVP3eqcK+u|Z_rh)-0TNlJI5`Id4ZW0Ai%=YOpQ*l4q+y{9Lw7pH!;+7StTI9474buho~7e%*-DTTtyoXQ4M^Qy3KJp7rh}v@31fjNbfkx(9Uz>p|IOu>`$*6ogLuY`D`4YTiB>g<ASrWw1MxW8$}LvVgdlb_;8FWZi0UC-6KneqB7Ta^lkG<7z~-j5xujjw<S`YKx?7$2mKW919!f74xIiDa19KEi$;S{KissL`}D|M+^G1Nj%MREAUhXS&($BIM{6l^$DC$Gl+gJ4p3o?=FcP*R)JLc{z@QK7MCJfb{FUiKK;8n}VY#ZcoX8awA;Qtv?!taxW&*nEvtRbZ-5(dS9GCP<Fx-3`A!dp`Alux7x(b%T5TC7yk5Yc}eEI}Lx=v4=lFz(pNpKGLv;OfX^jVS<`fGiBD$<iN9QC|EXkqW&;@IROAw>;jC7Z^D+0mtQdW#futMQ{n;A6iI!@r64YkhNs_vz2299xOHbxcGbWh?A}V!2a^gnxO2s+nh@zMq4PZ@~gRaHk%Nx^Ejv8Eig1Be;PcDC|=VJ=~U?;tNFl&a~$0z;2TB(>!27Li&$4RyJtUU6265@t70121Xq1+NLL`!uOt#cYaN;
w9*Ui^OLqsAk<6L*zde>w1fS(6l15+_Ie3MN}&n~kn&8}B^ewd*&u8Esq#xq)9w@#?$Flt__rfmJG@g5Dy!+Gh@B1Q=~{Lp)e-JO&MQ+KTfb@c&Qt7W^!65PL7+FjCp@bZOqL%m!XK`vBuL4;$2d$O1eRf8z(2dmxe$_%95^w{iwYbMq<xgMUvvI2TGi{k)^g6al#?WjP{G{}<G)a_Os_R93|=gg))eA+qE^r@!l&Z@G8_`3N(9W_C8PWY!bX~9i3G}Jy&imm@<elizM~!>^95xZWJtXe{TERyz<+6of|ub2K5Wx=zyKa{X`j~~1ob}!3jFJ}w}Gmu`Z%uqhjg&x+znx>JEO`m!?$YE;aA2*1=rqJ(~`AfiM*OC_=>=ZU*!IVwl(X8|58Y!$C;QdwsD0A5LQ2UGcj^(c&4CN6^^B-VnlB$-dz6Fx-$Co=ZYKT_BlRT{sKa!Kk_~FB3o3}uf$*GFR`6C>b_=tR1qOfgNVx%n{5{PHWA){`qs%W0i@)}#`^}Jd&CR5G3#3c!5umiMh5&KS!C1zVy_PVwKa3<O_jS?Gd|G_`xOYpf~{yx)c#+fNIh#!;Bmk{JJ=%chWovXAyfbgTEnW7Lv{Ew%K!bRMb10is$C4n-Kt!jEHE$DeEnrAGEXQ?v8|68-k0lq{B0fh1_ZmtzOJ;pZW$cqh~<3)WkwE`Kx@JRj)g9m)0v)q!?Pb4<IkKs4fSTj{?G*G
vI<Dxf}i_dY4q33MXHOJAH$YPy92>WDwvv0GwYuX-YuZM9HJfqP?4-g{?IrPmfczXB-3LhX3R3c;?L1<8nf4)E*>%kcLh(Ha1s~tQ`r$_7<se8H3@30op9#KB^{X=Ucw6wz3-Ur71`JTlXn=ry@Qzn7+SB*T7{7Fw+GbZ09}myzR7+=Rzk*D*l!>Ph)0I;-7gIHk}fe3=j+qPCX`z`=gF{JO7nD^%I`)W&5+2JAuhN@5C(^J(Wwe_5qX$_BxClr^~#V+ipS#j$r+w!k}h(z$xa-lg&BQbp!wbjNI1+e+?HaDqv9JXS?>_=Cf6BAX<$07k!wQ1QN><1kc=w~hSoRNTs6IAI`v|d?%ooaA2d?2gCwUw{|$rhefI(%^Am9+%Lp+%2!a+9T}&>)hU@gRe?;hJMVRA&0DX;eE&$~#p8r*5=stI^)&?}08Pw5gNasPhRzyI_esFrLyM6AX@7~lIzVV$;_^qhjDspKiWpI+qcg%sZv4{z+L!7qqyP;+wJ>!15a^P^FU=Fh_Si55niZE~)(@%Y&fzVerVwg%<c!22wVBZMnj|C`acp>}Q3?0@IVMy^S-tzKe=wm_N&{y&a+Gja1cd|Pn{RNnmood}bwABjD^m4{}g$bXwKb>c?Q^N9_j4kotUFx3+<d4#tvWYOW=b-?GyYO2fu>J-(mG=7I6?0iqwHv&n$8ezvL_Yz7(5$+ikB~<l(Xy($zSWQCMLuZh
RqF|nK$x!>-=~xKPg8Sdcm7}UAEMIU)FejoY5C;<fqID90BHQQn75G1Jf;*qJqV2vB7y;YQo}@z=6ufZU^LDd(5Yx=sJ!6EBVA|;+cM`I_}7DyesLtHet-Y!UJtFpQ}dv5j!@ptHc@ahm=31HPC(Ck59J{{!E|Eb>1t}4ac5t^ZId$39Fb!xGrmCVh}*_GmTj4zwKeJ+&?9K|l&H3L*C`Fcll9+(vcv!Gjd@b_V}{OWtukE>rWQRzr*zWcRPmjQksDricN*I!&ae2xQ41k3smS)s<gL*i9w_<L{pDl)YhY|h6$8`ou4JXKHubkPHRxMeARI(>bQy+16<g4EKas*0-(;{HtS3#aiYxtD`fi{=%Vx!_IZ>{KWN<iY6?h<j!AP};MZt6Dt3BTe{vYobDE&a&ReOid=Y_p4Z99V$L}ENBRqZT<0NSE+f^{{ecnRvtJO`9}0k;WWzQld>Df(p%^mJzKZOIV|sJF`eTtJvG9vp{YE4Olet0!PexfeE^q?S8tJxJgF0;X`-w|WCyG2ogSsM$Kyo4&a$=0=*@Z8ANgs%m9tDx{L{?Z;N`?!oj;|3Vpk<*i++kHfm%m9b)EE|ing;EKobcm}=SRs60+mDnJQ7~kga-r|(0sYt7?)l`kmSvxl8HqA|ooM2*q5#AW^mvcw*%OIpX{ue--o`|c91@v1dL$|DGplG2wCttzI9?_^yxq8Fiq*NIwRD#ZGB;(R*
)+<CZvzqJ|FNg?xfX|7D1)*nj1mkaOM_=)c)wuedF1TxrpWE{QcNogHY3IWL`4i*C!Ca%%<kwX*>D*|e6vYsv3IB$z#n4w0gZbq-bg_1)nrrnz7tYb1a%<v+mX{$?TdA&INCh5&*4X5)IWH~fu_}B&Yx$Y-x6!S&D_{Lohh4@<>I&_Eim@I<^E~-PN<PbG-2BiBheEaE7;50m)3SH);>h;5;jCMkiqcIf@S>dmcU3~KfKpLilHUL0tzWh}ZYdiw|5osti}XW22NbtF?|Yzpfrte8E<@0Siv6Utsn`;m7+vv6%1w|wFGJ#jc<-OiIbs3nCNNlNkTk?}E?_t}(8;KdOSE<=>UnAwp}v%Mn-OciE}e9^>A~3TSVVLfZYM$gnR;z&CIL0U2?<$|pnu*ZL+hliW%Jv@!5EsK*+^o_9LB0xh6wl=0@5p?H-WU&_hT?WaAkw9DdOXkjM!hbc#m>V|CJ9}eB_Sfc*fLWD8R*DknpK8<eh>7mfi-yN9y5`!*08#83R5w{;dLWh*6nJ-&OrMnC>wgC6tI<Y~7kguCOBG5T<=DL~8v?Rop8CZUd~HelVCka5KqJn~BhDy@S40=ds2Y=*r^Ff^Xb+s8*-}3YD&grrF=~ZZZzXie=$&JkOlr$j*w}vOx`QBN?Q>!F*~NRUyB^m&M^_pM#kZ@k7OVBX_QYt;x)GxLN0?J2SS$Pgg3E#yLv<Gf@EhV~AJ$e0q-+
r%wXnk{f0g7rRn*oR2O;Prv%wYQ%G9+;lciKKX)n{jXqoP@$csrzjMNj@InXBiqcJ#tqCV8|4L%G`&ZN-{k5X6l1gXCwJ4pMvh4bn{{9q&NJla&3?SqDlS0Xf*V&5U6?c;BnZwQz^_5dYR!i%En)cLL_Z_ZJX4Ot|E_uZmQ9;tNrb{K{WV$N>p~!Oz~8aKvVM$oGy>qj!;{Y~N7Xz2pUproJaRQN3!X6UGv-gqxuCngH<y>|vTfZ~sVHnirh50_0uf>A+ry-5&#4RCAhY|#E!Wt;pMjEbE1<Yx6=*)>c_cdjy3Z9I`J{{6#f@I9jWp7rMO)elwcDY)6b#Q}zmw~Gj>>$AM&)5X>?J83fXww`vEk3O`oi$D=?JGjV*ATm!7#l+m$Yc`)SL1kcE(x5$*zIIB5P%>(+WrELa<i9AkYRo6?&usL{p`y0mKuq)=1fr^M!U{%;4Q|EP%lJoqz&UPq<B}Kcn*{r?quYgun4^ghs)tyJ)Z{=pz1ku*`dE89wRZ#T*$hZK#$>%PDz(i|}xUZ*jdV*VOwK{IMdQocwi*G_Q}!!X-G4&zXsQ^*&6ENcEd@Us~fADb=W^dQTfTpF*WfyD{8!w7fNPLHuiu9|2?P1|at~jN%j6F5|Xn<wvm4WGW7OeEtiysK8r=y-t$N^C0ZQ02yZvyCY0Ux{|Ojg*c_w>6b30<BT95XbFv6wEQZPa1KvXCQA>ILY0=1V*&hk
o4y@K#0kO0Z#A>tb{&=xbNds)qfKJ%L`*f_K;fE2`~Mj`0f*ItpEiTX@U8!!h1RMFT{`_QWR1jlY{2k^m?)|&CLV^c^hoQ+wyMK6Lr<wi%@9c!$AdZp0mTxc5ots2iWVy)6K)6asq`$_sogyoTh4hq06wESlxw;Ki_@OB+r(b79h>~yG=~z^&_dzhcWKt9g#s;cTa@5?{WQ4aHhXYWRp*XgyWv~aTJfix-HK=FW@hcvm+}dr!EOjAWfJv17!<eM>I>rp1c*GqDDQa}A;J-y^{WoU3340!;(*>a<!Q)P5rkP?6__bmgK|*iRL>W4!#I4D)owzAw8$rPcm*O0BGf)sp5c!<gDn>f9;}X2^HitC*dKziAd<GG5@9h~@IXkr$jXBdRnsM#hHbX8MW~(;I#u~tSV6n$!@+8{aiE#-MS^(TpeODNc_U6V)P++GUkH>*0-G6JqqDE521wXCnBEPyWtU{a_IaY*dx@r5{CCYFYL-Bk;h>)8+3puF{@gpW(#L}SY64a03F$~T)vwr>?LLFgEYJ@fY5_6_zxJl;OmSaXS4|fWLQu56iMAG$K5a|n+#?-L%n0;^KQg_Y?7EY`YdZtJl@1j!=Yj?bSjO9UqpQL0F7n-?8iya_v2u|dXAdR)^7W7dKQ?14iu?3~&!G^j6gnv8lf#LkC1(~T+VlI&ow2v&P;qDMT@7LSo{OSO*&gO|GuYz@nquj_{dn4FgHJ1n
zAZlRm;$glqL583Ml;tEF?Md2k_~3@Et>;>wC77(x0YJAo*)puJ@YRqv%6Q5kpQw6`Vrw$V3f*V2@cUe{{uZh-bpKQ%Ho|x&@sTtPT=huWZg1!e*~@z<&RR2NHsiDpK7q)FP?@5{)S5COyPC9B?IBZx;rb?X}zc(q()wZp6X~bvO2Hfz|8^#bHdOP)>jfsn({*O)$)k7cG#(ZSPYI+R*OAwuYpH-hPwun2ns_8Fa=4UtQZk?f*}UXDBdi|wGkzke#OjkeXKauC?!sm+P1>*3G`=IKepf7x4x_4$mrCaxTZtJ1uqg$t1;Wrr{IQEU<W%}CV!LMga>CSjcj8A>3oc(scjRW<uBAZ{;c2FIV#Tc2^DDwC%mkC04q5QoZm3^?enM+b=V2f;34e+@I}@xG;qW8Fd&JZbV~jBewCd>Tfz{>MjhQ^i|-YN<*dhNJoeziU5f&mLn2@=j@^q}DpU|%i<F-{;K~}(90F<FhZ5<QdJ-BhdBYuD)ycOL;h`_DC#)VdkO_}v^U}e^%V|7SCy9a=Ap$IEVb}gC1(XMhJw`K`u|*lXV@|Hr6=s({2RmEFr;gY*4h{(9{aBiU!kG&Gm1=!s5fakd;;Fn2F1+3%rOuIXziq$L547e@ziZM@v+8NWye!yb+zT{Qlt?5tFIA&2#;smPkeiY;D}K-L4?U%bw5UHp+XO=ZVno49p`5#ig07~rh1<>HC*V53F23_n5K`tP
D?3C%0l01zdo**0jxmv1t<(8tcJEVC8ScU$iw9JC#!N6gB|Q5Bwny~^uTpe#kKj({a<{8<vxOlUcryKsW)}TlE<#Lma)P(j1gD1;^7#Q5`fn8nmx~`?Q|^EjUnm?SeM=Wv=nNm%>5p7Zlv3uXX(lD&a24DQ{dlX)Wx+Te*O3dgku3)sx)5(PlrP{>`1tPZchIIpA7QO8r|>0}8XR3-HycNdVM*N=M8s?&kTX?<vydswk1K>6gz06aL4o^C^`}a!tF+fMT;f-`bV>8U8?cwWo9=TH++_~V<NiRwlzYhKDicTLkJVT0f}tO~(Y5mCd-E}qM<abMTJrDye9CMLvHa{!iCl7DG6Xdp-eA5uNX03!T_ipQ?=~vn6SH*4teJ2_Xa}{6>jD*OQa)~P7viP`1<O~wUV)&gCU0207*EV9ThAIrW@bgp-IQ*rME$#t*1dDY!#A2k(!ky+;P57`H71=IpvwdLZdh_s+vK1Z2x;d;zA+kk^yX+8T!Pl$>jmcp9NR;ZlOXn+^j-^i>W-=j1r-4B4!e*$wPDRuy>m|GWDKWOY2%SRF_X;19MJyDq{bC)be4k|<ox3}(o~Qk040bT+ip|ID`v_#{t+{9QOL)J(4ZUhj%#zb_N^_s5z|B~n|r!tTP^b$R!GI8z51AUfnch}oO%;Z{0FE#Z+!ohNO4njK7mGer{gU9??uJ*w}w0%I*_gd=2F)?_~w$1uykz5C_G!I
Dy`ZL+dHd;rQ8bzItq6w)<>T=S0_UM<thd@qRZL>^n#s(WS5mB2d+9A(@X+C%~lzsqIp8+{~YpTS$>;IsGZEh20{gc9}v!lwT?Yg+t-br+_J<T0uX7AiC_D9S05o$=EnIZ1mxC(j1osOm`w8N7g#z*%?Sb2)EKA9*u>bt%^^1`@WGEti!xE>K(Dz7l1yNZ_}ek1GH{U%BUoB$v1|~0jOAemyH2N3{DV&&SE<2TsJ{OH%QCn?DY8xqryo1fg7js6p(B(0o-~7`28>`(LT*D#wbwfiRlCq(ze!8t0#fG^E3yYb!0H(?2_f*J1(m%@nhZnr`dJo#yyqIs*T(YJ_&uYyE<5L~v`vqxGA_QzW*!TBON{$SH{i1J4YJ!}=(?9Ydlpudv*gjf2XaVG_MgEV%@m%qXCLg^Ubzs_A|UA5wq|ph2(#UCYH*~Lpo={cgELIuca8Z8*wYiHHAMIyN2jc1bry1V8;;K2TM71hvdw=l&0qY8iAy4EWmJd|Z)s1wm*hEe8jD_sPfo5sH>T6~ACSh6dJH4^h2W~P=p|-o>Ri1DE+0T;4Uy!wtm@&|Dt@(;HH?|i(Ql5`Mv&k4tE=i<h09U9Xg{6QdoX~ZgtD>ms69ye3Q3sT;mziQ)Np!1@L1W3kZd=mny>Ko5-Umh0xIiv9yGNi;Do<SP2!psMxh&-L#154ZK@w(&{^f+s}a<~yRRr7)!(Mxwg+f#PhIID`wE=g
@n>-Lu}19eGetxRKvZ)`L%w<jPuyn?f7t!ChS8RN_fXR(CRt`>`eEs6^(NdcWeVyGu6n3Z&1fQCT;k>NzMN@9*?LW4q0EeMEW5u44naB-d)rpROj@T>=ColI4x&dZW{xrRvYy61F%kcZLR*OakLsPQf&2AUGtUR17)T_p-$~hGRe%wwT-Q}*r;te>h!CsSh#YM7^ownW<^rOj;|H|Q<t%<Q(2sMb@i1K-=3VU50pi>17XN*d8MJNU0<bEZ6KO%|N5w9fzGiGUBzaj;l24v0euU8|XX~qIx&nWBz+cq9ODYdRU`C&1wTlQ>1W_F9z)5C5?^ycqdpxg?eKlYAe1=COA`f_Bv$;RLm=CJ>VRvz(aqNu$KSMK|xo<OSkegPirr?5Y>7;q{f4F38!Vh$ns^${V6+}2`&MXSUm}#%n@d;Q=i>R6&MgjwL*SiZRbta(~%J--pG-R3D!uwEFojM?)v$yizGdC(2oqb3{jj~#^JP9m4zWV1>etBca0p)R#U}?rIJ}^Qat^YGWEjJdSryv1fS-BgoLKSa#d7_yNQt54HUXco8s#dUUy)jV7o^z&VfK?-6lXR-nJH&ZZYO8N;me$_<a*#-eX1o7)YO+mDnLMk*W0w1r?^8CG$l4)l<r_Xm%^7_EGX+ao)6%wD+5z4H|52#uVBS)`YlGrm8AvNA7F(865<i0-1!N`B3;_>MV76%ojwHhDhw+pxr<P^^u0D^g
4=xmmoQU6n$#l-s9A$98nCgAR&$ME>4h=x=l`Y$-<E<5Pi{!NotAMIbHVz93?xultB3p3Z!tHh4kGjI-qB5q-UiPfM3e~SdFS8Z|!uPn2d}!Y<C7Nbx1{m1LGTOey_`uxsDJdYQP_6bbnnMx9y9T{L@Mnkpz23%9&hMIOw%2<BSb-F4(gSR28Z)kj(A+P^?f9I%dFj(k_P|-}MMi5<-u;_%p?({WZ2EiYKvvltC<sT?CcQKBl@*Y83aU&-2*ar8wO`EKVsUOg&l&I>nz7@?u80(7iz@O~?rF{SLFnIaUwjF&l7BS#Vb!A~+*FBYKDk|7cNG?9g86~!xv4S9FP@Fprho?Cgma5b^$-M@?fwq~NCFjwLp*iY%HlI?1MX5Fj+KRFVx7-%T!FYWhHoGnM>5Tv)@_OJ^|Ka4=kM;#UudS*G~~YS6**7jgv}UcsVf@;+*&^u_w^I;;F2`)5}Ec2j-u|cc~&!{BgP>}3C4?Dtd~PA^{D_V-QApEUxZxfRb+KGj}3KTh;QurGszq8zg{7MlI&k-^L&x_mT&cLgv~Qk-b_$&u`|OeHH+@w*u0Q;<D=(*qZEi2y>R{k{Wwu#UnCq0)P2BXdp(x0!1?+413{TsIs`a~uD88OT6{@CO%zk{)1}YwHxmx-P4Re>g-DI#40Z`{c8b>VpG7ir<eap22o{eR`9fKP0zsz|kHHuI>Lu)^dw|np++nNFVs`u88T2zj
>z?%fnhgL@`gC3F8}eK(RO<`*QaqG19b9##Syj#1zD)*7zSlh^S@2auZh-W1oc(sZPdVtBWN}2@cPu(@;rvq5FHIdWwT%Z&cPpOW-Z`tRWNWOQ=UvFUYJqWDYuXKx$%C|Qw#A^3J7|z@lW~$-#fF7+V3hOEPJs0tY@4W>=T$lQqO8&$jD93=CUGd(Cv4X+&OjRzXy!g}8gAD6(5D&Jb81LZLOc)=`?aluioEJcm#Y(7d0STV%XdYZOzxjyDlBmNkr_XJ=>hJqLq<LAz~Y%NVrC6B9|Z4a)8evVlO!-}u>$LX^gC5FcuAU}Yy4Z1LU89G)Zf%m*VD4a->eJNVom<^eXV2DtG7b;d68Am;Q)bzleIaY+c_<BC5ZMLeCA?AjZv@K`fd<LqJ3pLgJVeB+R^-y4@#A8b72P@i^Aa?JrGXzY4)?gIZ6n{=D^t`51t2f#p5>%bW}<Cz%H6i(%7vLjGf!VdjrJ#jJ29n)bRTCbmQ)?cYKcte>gZD+7<#nQIl;F%O`xE%(02=EY8`Y<guqe5oouFZMoz}lpWw6myqYQ7`pZ2r^Nc7?4`VSU6*2Ic{`@CDzMR#m+KAD)gqk&un|#B4q0H<0N5F$<n6BIJpt2j%DC8W+~DFkMd2(86}}ae2k`>|j0KmPKpFt%)RRH{KzQz<2<X?v?_#$1o>RRWeLf&=qGI?psGVpt3nC51b1cz<=<Svesaoy297*P$_{BOt
VFmp%ZZ}}>xk<#XmrYZ{6op{p7?iP1myZz!uSL0LUlKXWya+-{>4N0z0u7z(7MeMVW&z|>1$BpE46ebx{#&3i`uV5e?4BFwP(2;k+l|H7FBmBAhp{|@Kw`x{QkY&7F)me>X<e$++{>{9X?z)jPxkmT-xLR2Z`=LRJ9=NMvwa2tcmccZC=;h<@k8&=l)bAQ<s#`hD9u;@6!%utLM$5jm*|_oTBYUyMEaFwQFRBd<#dw+rnk%OaoE0alLBih<z&3E(v`{n&-`V5O)ro$YEoN_#We%Id|ZmH%8~vHQrX*dTEGt83PeH?4RQv>l7%V6V;%&U8mS)VoyWlY)W#pkw!jTQrN%0Uuo=ouN*F^f(DwBMu6wE<sT2y`Ku3cw7T^0y2rOBwStXQ1j&{aU51rw4^J0cE7`__azy+H{dV-fb;m<&=yynm0AbQUWGh-qtyXTkic0ugqQBQmeTUHA}R*=jH=W%e}fc|&TxD`GDj--5EX+Ytw`8`Mt^?q)vZ`S|LQt%-BTXwE$v)#?ueXG7|MmBD@`mqDeZ+9_;eym}e!UHi$Kv_w}N7Y7FvXkj0VQCdFW0L;Gcc{zwRxWVkZrg)nM-dR!f$nMS7-shYK)&%e3<SL-4UZt8%MA@?NXY#uH}LVyNaLHyT@RH@a{u9v%$nkCbT5f=H~9n{43!1ZzIX9$+YmSQckZMrI%$J)!X1EvdU4|pc=ZNHGwQE@hwB6iBC{-t
;K(N#Rr+m3B`n7{UJJ)3)0}-mQzedl%__bxkW3g`0}lv1KZUf{HhRb7SnjQ@3Qa*?gpmAc)v;^!-8@r)c_Y`a17jNWsB(%pC`&-xLkQ4|Jisr-v^2;d^3hWbEzj8hBWH~7amhuukV6i792Qk<wCs>aH%d#To$bv-LChGD&Kn98HLVJz_PD+zqQO(U%}!Aoz9Dtv?N_H{ll{KR3L$5kp)=(3dUwIS|3Qnylj+x)ezkX8_q0)wDyomkPf*qZ8Ehwbq8lV~`8k1s4#p`DktVQR__wJ^e$Bl}4<o~;@9q1R+FL!RC>;W+uG(CH_6`^I{B;1HE&7pe#+>xekadT+L+n~|)er{IzvG0LPWWA@yOg=fc#3N+9p=uq{$hTt$(0WdgWj{@@}>8NTcw=S=ryIktRC>D{m7sBQ@kpY(I5YS)lUEdM$S($XR=Y*iA1TA=Bg#8BsnwXzo<e7sM@LUE4^J^4C$edCR!ToihU(WBmVYQm5$lfbFgn5x;95PX*Hu-KYM$WtV?i`h7*^3k;S6)K{nY_)@l)%`J|;C(U%+ohqvN%cbsg~T#ibhj!X810Hd~N7jPnHw*M&j?pqd6hTJm!M;q3bH?Px#o|#d$D1qWu)oN93R_!gxRLlNIRd+=msF1WSM`ULw2#muJMH$0mcMcK8q%p;L@`}|kK&@m?9af8}zw26`F5bN3g!~9ZR0(>DJ*S)K+Wr%r?V8-#tbD2$IsJ$M
-l5ye`2b&!X}uXnG+2)-rARHQVP@e{PBx)54Z<pWid;zz1*>YnH4xralrlDKlRC%#h8Bp)+JJ1<Gy0Dn$Vsx^!HS;d@-L`{n3~sj>QgcFN*5C*#N_(vkon-_<gglT_}j9(Bu)g-8K{TfMuULZJci<F?%H@f=2~G+((@H&9z3{x-HQQPoRy-E#>d`G4#OT^C0R)WH4ZkYHsjUs?u0(ZDLv2Uk-2vH1j(`FML-7dzwo8}I7-9z2v@`UHr$quMQHQ&;T;f4GLM)90{yKSrED`J1V_brr$SPM>R-ye=`J^%iGtr+5*!(>{i-PF&Q8DWh)Z2_o6^a@4F?Sl76Aw_f@o;Nh6}_!NWQ~(U35^(hP{JwsW@qiEctLwmz8!_PK1yUHVQxU4G&fz^6Eh`S@}KzA5oYeJ08+90>fRmk;+)S%R|M~Mn1I0keYja-nyhT+gpw?d`&~h?{udpug2#=@i&}gXV_=uw?d8@=g**t-F-*8i8;|^5<J6p3lzJ31<i!Q$^Rvna|DvfB}7fS7~9Z5PapYj3p)6YgF<pav&t*|7cZpYUyzk^9w9$|viT^irA+gvRYik2o?@5RXIXse_`6+zVi)iVbyDYA4teCQJ_5J3DM8r?HLzcEH}Vun)CELN!ut^>i<+(sZ^s#V5A}~S-<8G8GVo>oXc$cTI1&_PH@j*yVKXG+Z*X`xMd%_CMEdw0M3?DiFvt2Um3X~7s4~g%;E13_
j#sd-+z-2cr3ERabdA`5kG(IK7l*_?3urqKw+cO`SQrHmUY8J=4UXFYcKgeaHI31b($Zo3nDpyrcd`{tqT^cbiJ^Vl0-#rA8p-+JxVB60x8OA~kPshBrN}yu^3p}6!Fz8qF^qEj#hhXArce(aFaERM2KerBMSyZWKLBcB-@q5vH6{RRfYNXN03OS+dzcKyfYt|5Lt*oUl~YiI#l6O1MjCf!Si@3ntY-vzYNqX%gGg4@rAMo1n42E0H7dZmR+vmEW+Izm1(vgcNrIPE-@^qOYY%w8ja$jm6JXS^lI(7n@r7Qzt|}Z6{`Q-GaqaC(+is&q&6UQ^Gdsr=z|r-tQu4w2q-C~|T!T?R8G4Sw*NYt0UP!QRCBw|D%;!w@i%`MZT)2=qWWx`oB9;N#OqUy$#w@;$7gJl~FQL|7>Go)v5NvTy9q~eEe1B^Kb6Ru_dh@9~Nu5}rjz5Mb;)dH10wa^`)A+8@1(()Oe@eI_s%B9Icq{JUUn7~nqN51Oyti+V{SqyToVTPSKgQ?5b(hz1zf{T7oq(g(e}vomC<~^_3GQ+XR-y~ArG6a<bKInaz<Z>;b}Qte^?(F(m1P3=nxHi&l$%wMj`jcCzUi9Z+|*^8z%TqcX!r<SMtB2-7ESw%yKvu{pcHQK#qMk^0A^kzYodtEF?m8ZHY-@1T5@ZIz~(<pyqs*SQKQ^J%%GFsMhDP$NOF9C;MNspl0EDia#;h#t__!-
9RzVX8W#tNA)R^+X`D>kiwj=YaDfZ1qn~|^QUme#YMqZSBDE(D#)cdqK;T5Et@N2V!nP@$lq5ukn>^=BkPvT%C3)Sy17-DI4D5BQrN|b9vT$PejA6lZz<;&!Clcbpf3(~1<geYMR?Sqv=DU6T741%R?_iMU@f=1x<t#X0i#bio!j59#15Or!vkX;lb0MIKL+6zXUt<|gxHxW~IJ3b-%ZP`*3&+jh(~b<z{Y<_qjH$0lcpkX*NL61CRR};hj!4DU0Cc8kLTf-x8stwSc(sedt#9)q4Y73sCE&Fw^C!tgPzaR&B)uq=Z36ZNzyruLRvk?_GjTbp1@)~X?oqicrtsm!h<oMZiNeuAGGg$ur{dRkkF1JE13ld-HMB(7ZncJ}>0`%C3MP&vi++!1Vk|{<t3`eG1KE5D?!(dced6{3hx=<oZCR~7hLkFa^N@RMq`XGfjaw)NMWlZij2;(VP+&wB55qiSU4V9PVZJbV_Rt17NL^ecBifnPBBsl~{o!>juXRN{i{6vZdy}bj_k*5tD3_Ar#|agFaDlSAa^hTNom)fgyS@9$*>XaCB}X^(LWWUnOjW1k?ms$mEm4$R*y~z(ifRJUj$$tCJr@x3ukPTKsGWh1!+OF8qWK?oLDvKM1l*~uf~jsO7V{S!MoEf5aD&-degs^o#$Y!P*~?UF1XL0|V7+D?RadmKp6u>Q!5acd$cyFxgr=JPXiyqaYI(hG%#VMW
j$s=8l@4sRodI|jHxoKI>Y@czNW|!6XHsml`gyLuaByrWHIwzvjJ9J9bKW}COKWcZC#2FR>tn|47g!1sVgM*S@0lbxB@MRh%*4tnxXBEw66{@E^D7QN&OG@5*I1b&yO%ziQCWWa&Q6FZzRu}ft$MJ;2_Ab0CWZ>4@(+w@@$L{KAStVXm3WjlM<QpLiC_PeFJ&)}AU++`eAfsNybT*g?8@D+tO116!E|nr5P89YP*SwVn2zy-%1AwcUFQ68GMeRHkj34H1?_*t!4%VMztIlheZvpST7cC%p0rJ9r)QJ~P9e_%==;KskA~;a;eE$$3hz^c2F(qT$*qbSs0VhWaC9Uh+lrH}v<wBqe^jp$LO#}>coTCvXPi>y@tH7Ejx9@B(jjZX)=J}T5LX?F*!lt!Jrp42W>#D!EJNZ=`KdtaYOA5y*9r0z4N*2u289Lo7=nK=!7PZ4?`DCyJ9jE%mD4nGbLsf%q|+2x99^pD0^C)%^h1ZgNLH|H7FS{#^eF&`GDp3c3581T%<_v(dtj;5^}vh^km!$FNKopWGhI|hPO5$7VO~EKdnHu3tUxC1xGAG+h)K*QIu+f?AwoM8g_j7&4r^L9islV!y8AW@Z?#ibLMF;Ml^ED$wuA!rBmZlopVsc5e}~5-i9Shp9-naZl(JNXP$0)N->lVw>cQgZ&ji5$K*9A<nEi*on3t^&C#?Tm7TtN9-91Ml>&ZuaJ*RPc#mGw^
hWW?41gLWXm=>E0?RvwWQYuZg2NRJIO*!v~bXj<md2SEGOVKTVb2#%Xc*Gy-1BfJt{|LZ;Qtk&uK{8pG40eO*?(U#<75n1~MI!a4kE!KinAMl_z><O}XHyDiu!n*9!^Kqk|IEkLz5bkC<IQ&B0^RCnR7S5Yus7|b=y-}}^IEn?*bs-+!pb1?#8g1Qilo1X%lie3aT`!;`}Aow$Kr1?D%!+__H73I!$Ee_4KyY+P0jk9A{P-`eXrW5ncfr`vUp>aIOPu9rozs3q5ZV!q?ivnw%PGlSS3$hRd3!$Goh#d#%>0a=vY;&Cg9N6AFsrft(DdA`+JEmr&xeKy?Fw8Xs5IQI=Qt1Dl9z|QhT1#7KZO471F?HMFmH_k`a)v`(-nePwKe{>1K1_CE@&vo<)Y=SU_dRQ8;zg6Fahc8;*BNn^X!f;3A;-2h6D6Q3KVwvaYKakCJIMXJIv_;dJ4BSk6Wsf7LDC{%;{Y+I}3J@qCZ4*Vd@O(qow#<<p#_e4!Ty-?p%~6d9cE?s=pJ>KAF-`n`+}5h&?N-VcGA@tjH1Av^3T-*^N0HJ`u)#Hjv3Wg_6*a{JFvwPCdyML4Idg>93pMpVJ5m=UO|U~jRM49qoeBRtD21iDP@e^&>+^Aeo&HcircA!kA5FP>zN>$^YNL&(kluGSI^@^rsfSZ2KT(}}PCkSUbg<ZA8kwC4_uZfED(G}!GPQ&(M#<R^|n;(EoRhvR}L
ep>2Bu=^j8ub6r|^6|Cb_fP9K5RX0c!1QXUPsF7uV31+u);{iey%Z3N4VV6UMokGeAS0y30*@R890)*GL(%DXkiqk%`;Q}VplbiQP+@-y{>iL}9!e9fEwq42f18a=&cI^AJftH`53Y&wCiG%(AewOI;mg_({Jo-<LuBX_rYfE>jXjA|!Hd@g5x-$cjao)BK(aC<TgYy)zpU~?D}MHS99K}q8IUMcmR5f-O&C}7x+b&FE*fCj0Do<Ec@Pp|7dmH=u=Pc;d7>fZcnHd2GR89~7eBqQWAO#prGVfD$}5JBEH@u~6p!9~7#~5?%)N0Rh%-qc??z-Pa^9+eI4X~lpQ#x$erfNiJ)L?1=o=!r!z(TqUyaCx-_tl&fF5KrD#I?un-4JxhqM(07PE$cw+ewiZ?h2Fxbb|@#}hlk2;Oy%5|%*7;p~KSFjm|zNRdR6Hha0O#pYu!Bx`-J;{&vToUfU^wl9-31m)#Pm}EG4#Dn4$l;#*p{$mP^TpefLW>sPjto-LA!Q3}3gu60s+c39J-M4DWwZy8RmH=7)KFloBi>Y~VNr`6pB>o*{ih5-9E0#KQV5s!)9aH5e&-a|rzS9IMzu)t!g?w7@<SPu?y9u>+YK|*|O8XH#aqvse@!pg-HwRlu+%qXE86?ccEqGrsoLJL&h>;Nuvj($0QFnltC3<NxumR`3u}d2ZPtize(g0l+n`644m}rJb0TPbJGgAIXCv}B@
vU+Us2n^_r$jeQK%!e+l;We9Bl-UN?At!)I(MCPhwF)L4jfPw$r*F=SGGe@U?O_XGd_<ua>#FGE>9qnLUG*&04+=1=4W+WOXlY9aVC)%%Ib${yec*v<OY4V;n0iqj4O;#_Cd~)gJXp6s;a*NsG623po?u%We@=An7dkG)VAMGn+S6G)60goX_wvH~$5IIj_C69ynvs8;)r27^e2+wS9L^Tu8Wt^%D}C4OfgB71PHgIro&@ZDX#@Y+CcEEcdJCbTRHO;Wsi_7(;Kl$5e!Fpu^7KO5LdTG@!UjEri)WOOvK9E)L!F8-PU!*$XEh`wDs2i9M0AqNjbvBNAvTW{t}ClaFy=_{lR+(h;%n_;Xo~`KzZVqpV2}7}%5u94Ruo9F1gusB)Bh>KQr@kAwAhXvjZV)m^_IK<6kTIjnxs2dC_d1U3(sIh^8Yf<ROC7$Esxs~Suz6<#-6F`K<VCof_v}K_!;LFtz_?|1r1GwZE=LJS^xK|CFf^P);`x;T?0}uxiQdmwv%<*Tz$}$OutZp2<Jy?W<&y~yUbn%4sQH=kipX0yhFJvhQNo$7lrfr`G6m8&<a339dlZu6R$MDpmOW{jVTI-$i7O5CX%dDaTYdUZ~dEt+YZTsUxRJeKj=05M0ZKBC(Rm*)u(sY9U#jr)$l|X)m)J{%w)UD4-4;)7Py3NEqDt^5tQL4E6H&y97|)`Exj#vZ#Dll?&c`DAMgTFyY2fu
p2U^AmRZ!6eFanyAbnS&i#d=^&(msUeJw;yHB$Z{2>7CG=)cV6Xf<cz7t9EPlyb0SfNxb5-><v~N#aQk^&)8$`JwFnuI<dmcje%duAdYninFx16@+VIRIwde6vrSz#Eh<0=x^E7ChU*X?o12IK3DoHXIJJFgPS#K;}vHSN=tdq9nf6uoeV}F@U8gdY$nVOH)qcw1ybLd2S-&OxMtEdKS)^$Kh6Zta8hKW)%3tK=rGFEUJv7__*|kB6Wci9*s$veHxq{?E;|t~7)u5I;C|tKt~ElMTi=1*_TSQm5&-Of{w`a;!&bzC>)z%hgWP{98E*B4F`t0xT#GpXAEA7jfK^7=1I_@LH2xlV3NRlcDi#bH+UX@FNp7L<9z{@S(7YhE&^fywOS4+`ck^Iq(Mk?qSIYji#787yCB~<Q-*hAE5;-|feuy0LATn>c*PE>hh<Zg^YEe3=0tK*rj7$phY@E8?p$i@aT4EgPBx?yQBo|-Q?Uzi7lJk6PqCTWNG=8PWA*_di3~z5x&f;;ve4%I^^QU27U(qPT?8gxl5<VCGWFJ%7N=+b~&HgRB{tM03YN09@Xjpc}d3SYJ(BgV#4U{jv*kVqX1!v9w3GW}AG1!ch|MxuB#0rE0GDO2k^fzw<vqJ>-g<b0FgC5j`|5(hEN<;HN9L{Mf1Q{NRolqI$l-^_<Ce>*VT!71;HpiG8rLxv$4d+r>S<4+vzJ7cwNuu_U0dfL0
G>6@Wb6t1z)F#d_eewf~5TRy1dBZhBJFle719x%Vr3OJb3=m*SL}{6JUx@AknfOarbb5NCYRy`Z`NQ6$Sz=ZBe}pvax4CP47=b9<h%{SGM_JU>??AkHtRB@^G?)UrCtD*lwMrlZypxyPYr><rv8o)9!m*gzc+7PX)wlXc*;~h<QGxUuWb+H{ev#|V`qh$O**->R|FiG(@r{p+dF%7mi|NoSCl}q~vec1mg2+|B--g!94w?ltGAKHfO2&tRGP}{I6!*ygv_&3RJQU-~O1BzGxe_&DCoEgYi#kzR>kR3@5&-e>KVM=8J2h?A=Nt-lW7+5Fs@PYf7wF9&Xsd843zLR5<Z;#5wD;9^dr^g&S#;>%LUlDS%%uS~M=easmfbOXEG$OPFmx1B<6>@p5!#_#Og8EOZUXf=-pL`%p-H%6)%jlH7+-7(?f}(J+k90qd#7|$FxZ2&TJPJ0Ox6f>wAZwAMQ!{ZIMyzNOvouk{1>>V8dsm#LKYxp#mc2<Fny`k1QiAUHqcYy)FFXt9Gs*1xpKWoDrJCJaZJA9a;LybjTHtPAy^iyA<Y<ZVJxW`129xdncY6uM#uIKc)nRuU$(yJ1hcREviNw86+=u(ATJ#issd~oVBdQL6zX`#Q65FTvK)|I65x$`3+noiBf}Nl+3{v~;kk;9j+R-AmbL5Zxf#BaTM<2|bwt)D+NN2E+KW%<e;Q|@<TgvRLvvZ|NIFntH!Wl9
*3rSths=>})P9of>N)sy3q7{aWC>G4VLAc|Y7*pWm|d>+cflvP+y)A{p(GClqhM81W!oXmGyS}Yx5W0ai(~-VactOUD)-zJY@(MQ9TROyPt8kbeQH7F$TsG$DJW48*N$376fvj$FE>GI6)3{lY2Q9Zo;brr6S?}<G)_>arzQ%x?wpjeALpUibrHepS?#wS36|;A*F-T6|5$7)b{&jJEuh;_3Y8%kojrP<j_N?aUvpK4!R1c46RzRvJAuwmeckn!5iz<DbTusSolQ!<Y$}#7!J}}}?Gf_kHZ@#y4%gWBZ4m7<Y9GPbgkO?XmqRe1*1~%o^)CpyBke+DqoRvDWi~|JR#FNaqfX}(YP<qJ9~BR^Ua9ZbeRq)=3{BXrB7e<1*^juDRK8DHSyGU_yqm&t48T}%P_#`BVYjo!zt19?;s(VMMc_n4YlKJJ?9@p6!aZnl!|6`Dl_WAA(mAgkKh^R4JGYAfJRPG8vH(Niy}5UZ>2wP_oEgF9lg+1$1lV6qujHlO6=)~n&}L@hCY`J6;hANzU?eJ9rgfl@Y+3`55q+VDuScyIzEy9!JyFnNg!^ikO|cY-Q&2-aTt|Btp?(o=W4Q)?){k$yrm7c$V!sHMuZ6zHt9-80)$&MX%u$>$EyVZ3Czd(uY#Q9>k!Qz^Coo7mu^df2-fv8yiI<l@)-8C8nYv>kMF+}i3-rc(T;H@M!6aE(?Te7E8rP91jps;AeNi{h
W%vF+QZ_r5r+FbIJ4u9uzLX^v%5nTX=FnzNZF3WA{saXqsWkw*e8Rv?tPjTJ@l3tib~2%M%ajO!1-B|$MEYF8Dqq+N>Xd<PZ_87<)pR2E(^jHILdWCN&){l*%M~LnE7@Ttz(T+>GLSo6l?H6-7LKR`JBRQq)cg~+!@M(U`epX4n+P7<>%XBab0(2&)3tuDFj##f=2y4jngdvS@GtZ(=X0TYHUoB$Q->OuIn{SdK=Tu!VPy{7Z(A7gJEFRTK9nIUIn?yXlRIi8HR<X~0W9x0l7VlxmN<*X6dylCKqU5bgGo6Oy*K#cs<82u_4gu<9Y42j^hU8@xJpGHD{5#rX$Rn`o83us#gpshCb?TX0$flUcIH3YsDel#N8#B~;?zZ?^kuZjP}|b0*2zuiui5X@yL<Y4ql6#`Qkjo#9=F~q@1-b#1reb*sM%&C6exs70{yLFeQ_O>9d{5m+XN85RHd}2L#h_S^;;$DS9OLd(_2%hKxo-dim4HW%BClD`YRf`x78a2K^D`dI8R?eyZlx1iwORyg+3OaxiqWEeSZo|;|UfO$Aad*T}%T~uFa6MKWCCCKOq3PT&X0*m&Yjiy^m$t6WWBlWNgFETF*yCCA8476t{?sigIfI;CkTWn*%n4KFHt(i@mOO0P3_j9n1VZNuWNxz!9{Dh19;yN^}|93kyNP4tjonyfxvK@FTljmv9_EF5CG=Xuj|}U`1A06m$^^(L~j_
*Nx57!nz!0ub~LWo$j4M$-22NoJ$C07%)7D1#*4>fd!fJdK8R)$p0Y5nZUrVIi@$&pTn-e##K?3J9V6aPz#*>JoW-Ot;E2u-!RUdm9F70V+?oYs|0EL%C~m84L%k9w2PAsLI?jLBrg&v7Y3u1(X<Su6pfdg<GiC}4}=9GabB{-1v{Xi@vwHBv=>TojG!7GoEk@R?0_>-5r42soTHvCWD5>VI>vV-1ZKj@%slln^LEQ#w9it$5c}F)=pvl8sBKjMy(~Kb!!5Pbh_KlkyBZa2UMSWN*A|khfSl>H(r2~_2cEvm$We6$j`{Cy=IPl~WcmIwQo#7JXkqBuk8M-2NOt2Op+2U~-CmSCY8UUEJK03ro7ey;(@UTqKDj9Pooq7*%Co=*hCNKu5f7=qNbxD0<q{1aVcFXY?S1~uuA7wpmbL=*M6<m<9_E2k{K?3|F7HQ#@^j%ia{BKftB)CkmtW-)2*B1yL!)#p8l;tk?=On=v?bp!C7~SSE&k;6G^!F?+WU>puSI<CZ@>Cc9GlBLzFM3Fw(uv~2`KjZ>40C$9_JvYqqW>*yII~3O-zuvtKJI)wTEop+kUrnx+y*)?5J^Fk#&02vcoVB))-OO$m)Re<7lTiFU&LTz?A(Zp|rd@9jAK%b2=Iy1(NI*T#LcA_V%X=drOMAz+lmZ!$=jr?;X_%W1K$0uRccs=ExSifaNw@G}~3jrs7jE+#CV3oy7GxN&P=#
JuSJToV?-}QeLHv(BiblPT?aM4c^#R=C^fup@=RE$d-=8OZ{uP&)5CmW%M0fS}kU4p~s=3w(%eUQX&_#_x50XrVo+Uy*|W*PDy_2kzI{P1+@fLd|t}N<A_bE5R`zpB!Q!n-cADY?g{<tZbqYHWu@r|#p|O*MXMAcFxmNhKch4X$CHSq&dK!wWjIb$g^J@B4TaQ-G8n$wx1PU~Hv^rH(rbb-&)|tbwwj6F_zSWhN7^Na*HnspRkPBsS+1i4$s*h%@JF<_cJiz;YC3hX2vR*A^PL$j7qy7}LZUgJ(({=0se63Nl2>r^2YwtP>Cc88o!NO*+|aoYbTz#$TD`Wey~<x5psK1zL9#br1KD9vy3Jq8UG(kXkfwtlm-@o`WO@=7qmbX%^C>aGznCA8aG;o{>KvwN3siEeB^<BDA*odD`O6~Sp-GdbZ6iP6Q5*PJSOX(NU}Z#Eat@Tx90vUhq{4&E`0L)T51hI*21;>Grw<Ym1b3yb`h_~|z!@t~(I7NZ_qM$IS;V@P1`N8+K+_=+qsB7d13-N|Ai`bS)LxDt;_yTh_bL;8OXY<ERXqk5od`;a%-SRvu!3mRcNXa}TUIO56tZKiWCt^_Bmh(ZAP4(q&&7rRg#3j``KG8q0`1m6tGj9izec{J!7pE^(T)k7bCpA-Mm5QSJ5<0~MJ>OknGkO(;yyTOg`^JHz426d{tWRK+#$0(GBs<)O^B-NHrT?cr@i7F
0GaM5$(-wT(bj%d2L4D-PX)|BYcaceayHMw@=Q{HY}V0EI_=e{=wUp55wQ(-UkDmrQ`dQT%Ai>)i~K;dcP{m{{ka*y0c=yI5og#N&KXXPX9<pR16d7H<DhOTDyo)x>)0au*bSYY-hS7%d;waX<3`sebI8dx?m-ik><G{=YOo=C#-qf*aslFvoT(NE+jbjsr-*-R|LYJZ$h6WzD|`F#Hu(6@er4CFwOmpvjM=90N!Rp}>CYs#EI|RSi%vHTdh9(Xp|||j4OAQ%i+A?1%c%sOL`Uf@bcmuMnvboMmbx|-m#N#C>dx<F2(rVwHn)Ax(5t<13gU<GaeZm&-eHXDiFa{No#AGpUa?(eGRqiG$(s0a7NMmTRSCNS2~zzVn_KY22U=N8Al~kT)+9=D*{Vkz&9RG-F#Dswc~MlCYP6J478RW=d8qTLrhVuBo!lZCw6Ox~b#2Io=&@SmhJlR=hlFeG3QY7^!c2T(<2!RV$OWxJdWPB?6DAi?za3(Sh~<Zq?fz8Q2mjxiq;cHeZ)Cq7RLFTLw$Q~Hy%rR(BK+@e%0=LHY!KU-v+Oz!56OcO(;3gK@UW!?y;?9<!PEvyNP&n8OW!`JP+R;{vO3wFV`_5es9D+w9}I;FxCDkpcV`7RD*{#4q#6|G%-^FF3-ibfVf9I|tuB|+t+`{q(DTvs_T%X>A(P)Fmh+iVbm{>r_0#}nYq~qb4OmqttCm-+%vm1x)|jT4
)rbkQF_R+M|L2?g>Ma`stl;T>Il>fym}MCVI&Kp#5>bfoW&GkZUjFupA&de<!2sA|^sOhd=3}gc7B_jT$~YZIe+L|tLq(|+A1VVDL&C@>^qNS;oi&6V@nfmTKUjGm#mmk1#tPSV9j`oD-(_9j`$5>4Mb@G*m{)^zix^<wF5%Ov7UU$7GSl%BvT-|`c?USAM)^f9H|l{LamesDUolUKRpuMW^;p0SF5H&|t37zYnzKRA<Xn(^#C!#nModTWdV+H#W3!^K&7M#8X&SO@0m^MFs-}q@j0M*`xU%1BQ%v}QF@wL#A{?S=i3QuYbKSL9BgHy0|KC=CCHyUV!@_5P0$m!k^F5q{$5pdSNa>6B&^O}0zavan{cbh#dYdYKK%=h(wMv5=6kGt%)N*O%W{BaxbzF~Oscsi-HhDK8P|u5Ho+%FaIp{{3Pb=Q#dr_!IYbYk80u=Muo*egZZg8gQ*XB8IL<N`0790L+(Q$|<J?KfY9UsoD&T#bitTXPCq2Fx=?yr@qP#`G#Fl1Q)hXuERs-bh5O*Xxa@vY#$Mf~0Thc1X`sXjR#jq(lPMX8D<LzD(t!ahN23Q^xrZohnx)tptx{94e=eXq<w;52kKPp-$J)u1a}zf&}7t$gh&L(#a_c`w8{#uK$xJ#bF$rJpVS7Tv}LyU)*Z`R2T~BG>Be)aOMoET$@{_G4!<a1g9r{wX4{nt(`WzOicn)~&EZgkUUU9tRUz
k2g&#{H^2i@0w2VWCRa$Yx0{grmw&U+yW?72CM@9{3NDF=k~ICR_FBC<N;}ZJJmT6<~orph)tVXX(+@wQ-yj4ZS&7M=6;_es>v1oZh%J#5q?g_L5gQX;ytQ7nk`Kkn}m#lm##-*B+;cdMvI&I-W$z}G}zz`@=af61t9~?OVHYz-Fj!7RVeP?6uY}y$dgjheY0%v21V;Fm-P0r&ZmH?UTP-nHj_#z#th(JEB+~wj$Fv@5?^zq{*8<kb1jL-^>HN4^$5VbSR!5s^Da<|V4JAU+&0B)mmle{8dt|-C8ciJ4flsQG5c{T21Sp-Bm)Ara+WF;DF8_VPMi8G^Rpb^%jy37<4=zcO(;yp{M-_9#NKv7U!RsEKu}{26o=mvxZIiJIx@AQtR`zuV)IJsJuXt!`=yPlU@YXi;Rab3r=Kh|m0I^e6sHjXV(UrQ_*@d3?m5_u(g&q62s{ss&xjfZSf=Q#^#sT5r4l;HLx`8x8)LxWruX<fZ+Xw?V{=tvsAdJUQzfr!L2s=710x|5$@Sp25tH^_+<f5?TfTygZ{NE-PjePEvG1%2<x6?N5b{|Dg6=8qU*k`*)lv>-c^Xgp=enG9d+ceC?mG#{Z<Jr|NBKR>Pdr136a=h;Mg9!5mg_3B%OR<eC}e+MMMBdY`f0Ri#FZt;R*|ofr037Cr=F|jO<9@%gBebu%TR?g-BAXIeou9sJ!q*j+_{vJWT!b>c}vFYnjaQb
fw#*+X|=^?C(aZORex+ixXdL9f>E#TL^2}17Z)i_)|9K-mTPIq?McUMgMpGCQOLaqhJEUinbg_CE#!?2@k-;oHfA));QBK0BeYZ7ryk(Z-{>~Q@8_|}BQ*Ft12T5j)2aE-wa!`H_OUkF5r=;MHs=|?d$&lf`jsFx(zPCFnZ?Vtk$VWyL&n9kvKS95=YejFvR2a-y19mPvf6{$nW#^AG|sYv3(0RYl3v*{lP~tYxJb|Pw4Z%k!?b{k64PEwIIS;ahSD6aBVy!JnYyYPSWO?LR`Q7Z_a(cj-RtWZaOjAqxxhsy$exANd5uCPg%*7{QrgPjr5t2luuGgWA_wQ3bi0!J`?oR)BZJXI#LTWw@v|A6!K+#wfvPkPGNMh%Dmx)oq4u2%_lt68!YwdL6uyQo)_NmV6-+vXKliZWu0G}PI)vQ@Jf_W@KnN0G+SM3_dAeJem~(E?&#zv&6lX*jGX^oHcUWm|A%QQ9v1~oRDZAKjUpZ)g*#GvvUxshfR5N-%1q80`P0%5aT`mt#DtatWmxJL}E-O5BOK?yqc)-b-QZdn$+XYl8?f~Qc%}6szj(q=u{{u(`P2LJa{r8PD`G!rIza!mPjNp&*Tian6E$La_tilhkPHxzrXnJDV7-vXl93W{u@(ZTvR9k%*NNm24M~pU^Lsl5c#~2#tQT3YdszfVabx)hUsn6GW-58o$+doqkkf?UMVfPWu{h+bg(l|@eEu{^a
0-I|;)?BlF81rpe=dr3lu5X*9zwE4G2Q~Ih;i%l!C^3q?-a})bHNqeQdg8~V#LL`8|3#vYaZwh8;uPa#^h%44vm~m7et1dyokDmFCt0Qrcg<HBh78^5L7ImQlE{`hQ<@L}efy#UOvA|i*^Ea#D#=gRd~vF1`p(wx20;e>IswkYt9&A3pfJ1p0lS-|`##Qn&8v4b<j1&k*n4g7|Hb1ejH=pnz~slBZ`1V&&a`M~{C`97&Pp75?hqwF{3@PJEo$x*e>*fU4R75KMUh^;+vxz??CX<{NAeU%yO!i##tMP<>8i_uWzOZE3F-alLcK?M(28-jO=-Q0xzAS7je(zZtPR*&9|_)q_vUl%{HZH@Q5ODoF^qDzfH3w(PAAfZ9)IT3je%u<{M#2uJzuG%e8j=RY$-g{nb}X$C-(J>5;ASV=z!A*+dMW!bhxF}*PebYS$n82q-K?d=+bLwD_*^=o610+z`&7AeO{{^-YQ>}XX-ilRO86Yl@)(>yHTL{Ym%l2T`v0U6|Kx@A@m)Rf%mZHCvN~{)6H8mdgxgF!~S*e^OnE8{i1Hp?%z^+rv8teIg_H+5d9=zGv1bS7!3{Vv>gRJT15j0D`U$JI`$$5R*$FFE|E%kE`?$(sK&!;o5$%vHM`AQ>DaMHj2mBbnl1;fcS(2wHUH$C5q=s|n1v7mO;>Hp)>SQ*G!nJ(l=JP|2ezt`jL{>WFbv(d0cSZ6>_EBlhrF2w
A*2)%*?Sl06A)}VZ8D<E8RC>|Wme`A*H(R$vwVvyyuDHyOZK<DN+`nGX>_PKLRvI1#U{S3V73gI0!{Z>UlHq^_Z$Y%CkQIg!vL<~#NN&5v-Fd7&dN)+6dK#Uj4!|n)*ls^qPWLp>cNQ9AFwGi2v*p=tR=94DHQi~On1g86-Q(}JxXJeaUs;yK1bHDb>2WWG{^%D@%vI*Qn-jOo}s(jIuMHvBAfHzY-`Z_nEgYhgEbseT1>|Ph>T&4kxY$fDc3aqfU(?*!HjiZH!y>tcN^s0p!v2ffQo0u{%s!9qxDpx@m$M`ki-eH`$W;0Bgm@r+=ks=fj)j5pUf1MT4juA8Hle2yK(5>v@9t1+Ek4Lv7FTO6>H62`Bf;;Bh~7LXb`Ha7X}93VyCX$rkEu@8sy-VqDYnscepSbVc>3?XD=e&P*`^4pF(^b%tC+AUBk_!{}tUNicPe-ve}30*wHbjUa<R!MvuQ4)^%Fp>O(Usp=x}<oBlxH=I-Joorv<~0eB6=3Bvfd2%~zG)jyd;F5A2JrexkfjqDb94<s*JwB&2s+m9u+`U($5hy^;~m<ujGA6I10B;Y$JZ;eEs-SHIu^_j56Wd1ybV<HV{G#r{se=kOW2m<HChMMO62g(K1uE>r~*^H$7L<J@&oED#o)Ryfz$=N2352bgfz;WF2EZ?xjE5_Stbifjuf*ADo6SD#PZOSDYw`t=#)&dx?ypHs#(@-$xGgPj=
-Au|xTT9@4O+QcXU{XQlIO34%^#J^L!fPn@_j?$ppg{6JBXxkDa#XBqggD$xSN0$4_8a~O!2C>hYe|n8tX6-56jHu#KZSUwTgPG40-Fk(Wgq$emrDpbTYYMRiyfGWF&%RjGPV6cC_6bbp;wQhgDAMNNw~1>;#P~>9~A4W16Au#<K`G(NtBzdb4;#O(W&<7zLw+a4mR@j4{IQH!Dyy$0&wLPxBDx5G(KD7(OlY61*_8i*-i4;>Qc>lcn5+Qz3*cil)WT*U()?)<7H=fmX|&}B?%&!ljeTS{3I3NNw?wK#heinL|)&@@yb@sItmLgC`gGFt$*2=*sjM_50$9TuTFIZ3;;lBd?=|xA<<xKaThS1QLYANS^oAtw=3r;8EQTAjoOeyE`c*?>cWHCf~5^;me{{`#YP^?`WNm?r6@#xK}K1SaiA(t&e_P(zJR}ADk-!v3LC?Mnq9HU4sQN&@ApVt0Hyo`Dn-U01C~quuLN;8(|!83TU?%l&U&Ys0#`b^MQOGgsykV%xTYsj8~A7W6VJPwEkz<Bp$QobH^9IV)EM=n?)5>vk1C5HROp;F%1|#u_T3G+*BQT*5cKxr>`H3gu%59mFYy%S5HU@hZx|Vw2tH%Iooq25Z`YDDW->u-`R4uyL#kZlAY{ND3)v@WQKoRLL8w~VHMo5dkEfbOHHO}D^I7`3s2qu8uyvGG&|vV-X+0%kjkW)x!rdYZ&qp3d0Z<o2
Zz2Om<!R<h8)kIURfzLMi&sBoT^&%1SQ=@w_%4xWD$$60oGr;5xR^qpfe=Q^QNDkB?)d^ywgWdZU$ZUNG1BeZl!}-u&Q;D1y|8^M2cYHGn6$orXh1y~!g}+63L_@7xYb>y)XCc=JvMpumVqBNbs92ezM)_6%&Ww)j=jott1IvZ+J{&u{krW?CPXGB75oE(aX~2i);`<;x2yH$%yvN@sN%IRw?(0XD<A0O+X_{|hKqaK<n-)gW4Mic*sp)gj+f4m24)<%zCtR+wg=SA1n?HS7D-nD^7jZi*o{RlxbJ8GQyP`arH<7cQU%G*U2K05#-lnt^n49lJdmc|X(P1&AUD(OmVQqM3X;Yre_7yPy1kn-?+k8%TtcH}3Yf2ErVu^91!z@SJnQN;s5ye6`+fRc@EApakxT!Hwk9jUKGtgS5~6<?-g@#Yn}%n-p>BAMnxM!l3}K_L;tQ4A;31Q=8E|S5w$FpVD2@A}p3rTf+Wv*4X_zwHZ);ax!GYBu5B~<oqyFi`>yD413&A%3xGA0GD|nsJRU_C_>Xd1>iv4O%mASf_K+8{|p6qi&7z;(~2u|Y$Z>b-pZ;YrA`@S4Gw6VBb^1IBOzV~s-3`J0=w}k}?nfUe1q?i>q55*6AMy-1WW(JHC59>?l@i`}kV%Yeoom<0{;#?%uM>XF~Fgv4&X>j6{Q$_mLSNTk?mcwKoaE<WGaP}$CO_9b$RFWSNj!v78dvk`r
i8KKlVzvEZwZ{hf@pVYKLn+Fzoh3MS%N1#xG+Mgi)^U-bUVYf%HRYMw{YzfJARNp3kUy0tmeVp`YBtLf5-eMzG*?;Mj?hYF)jRZ}>D#Wc<s0J1`$aW6c%@N+;7xFG#t>X@^sZQk2t&V1x#nPHVx4yhCKYpoSA6Yjf**-LVFZvDp|D7I0FAmU=ASZ({g!2`)k?>aVUuKzz1}7rZr?mw)ep>lh&|PRGVzFAOx=c05O&;j{Kf{d04XZjomY{4kZx#X*ZP7DXi#T``vw7@in457`Q5k;=P9W75|6CFaxX~2A5^{7CZLm~VepBGC=}+^vK@fteN;b9ZXkz?^v_p(;f|_Qw4|-Wxh&z1Qgd0jDri{}0osBMHs~>Q>^-64kIO7&id6}7^(a-Euopk&h(-P4fs@M}k3szUH0V`L6cm4R8_QqnkGfv-Zh7oNAz`6{ON8WNMFr`)Ey9m|Ul9~^q}mHqrru!8%ei8Wmt00xMTq)f^>d&P;-C<xmWR;LAe(<0ITk9#Mvk;M+v!#xk&P2t{eF64eSkU>?>j6%9hR9G7;1<(mun*+(;EF}og10vi*jt>Dn{TFBsjxavFOw2i-gUtu9_PvOMD%U&WB&NDqe0;On1(Az6%<>UGE~cqUe^ix5)b_r?p6^9i(5*Pr$MjT9*OcHZeT_p&l0`395e}vh19!C&SDBn2`Rshlh9#gYSWF!4Q?j1?2ZsrSSRV;pOn_i$ajR
aP&J4PP&wj*+Xp>ud6lO7A*AG)ED%^)nepyFWYQ(os2o@Ukg>7^NRkI%%~;MGSVsZI)G}1>fOu54K~l1!=@i=-5%?DS_kCMC0T!mRb{_aw9H4A2bC)XWr_LBCi-Gg326#yh*ee}o+c_s=RyIsXI#_EeU|n=GS;LAEB0!oqV3Z+<+^uppN`g-?T-NNLRR8aik_BU5bONFlmt<XI7uWr+M^0o^}=s7JotJ!me2GQtHqiZ_zBJr6^6n0r-6oX9VE;P!!SpHpO|C@TG$s#{(NJecL)-=phjo7bJbmZrX`<?hD8~~^%>F57=RXjKd^dY3ShJhc{C+ppyz~u5VIZY!*<U-d#V1KiyBD^0tv$G6@#VYgg4jAa$L&u__+|`pi6ezIZuEVi(Hq{Sd^}NqZV1lZ1Gc@1-kM*CaK~B+&f(8mA6e8)gvW|{9m|TUwcm5Ag$+w)lRZi&0OTPn%;IwOmhmjWEQJ_wCw?dPTdugn%PgU9;K;(1{ijPJg&~I3~3_wCoLoEhZIxzRT)#5k8gIh1y_u|uS3b%=$d^+pUVGV_~YszKbk2rJ5|2uIS)~Wg+pv_=Yr}T`@?=r$x4s`jtSFDm>_=)AONu7T7B#X6;=~WfRa!>W|ETCP?Rh*GbEC|1z-K^fY%m&bO28`Im~D*PLKR3eXEWxQ-kmAu#jM=i#QXCc$oh(?j}=w`ochvslH49`BNSDz-W<^Nn2CPg_Yt~jk)c)
x0fg=ooo@AZDB80xg%mgb_+EB^s5?fWDgh#357?9#^d=&+g5uZtJQdHdx&1-8LM8M?5C;cOYGhFBy!wRNyS!U1WASo^v@a4dOIGCof?9X+K^cpfQvB<8(A=6(6LLM%kfzr{s)@^Osx;bPPccL`sH9-)elb;k&*Xl_zm(CN84rwe+7Magl?F`h%QYZraA|0lahjd9m;KYW+YCCZ;wa^@z4lg>FSMeo<I1#&KCANIS_?+W-r8965~l|Z_E5Le&*SZwF}_Eng=FQpoCjW<jc<{h}0*24IJUck=HG6V0P&z)g{?q@#-}re3cL(#!FiSF`rU;@K?(s$FaMF+ir1ttBF^x!}bE#X8s4=-#6uhz2ykhu?a3seP(#OY-0c7Kj7=LIFh+3$O3mPX<w!p0EbDPt93%Y;q~H%QuB^_nA0SAzkCZVK#B4J$3(yn$`^@UE|6Nye%iVjW|Ch3N7)wso=q<EAR>wSUodwE@?4fRSb&#U-#oWOjWw9)P!Cg`X~p<f3V-dtBfnu5_s14xf${HHurvp+^~k&+m+xjFE|ry&P&j}>+8X*r(1^L-GZr0qvbr%W#cT?Rp5uI%8(uTea2JYU{ZpUrRpLT@zBAV}o~QWkU%pIUeK#b$9voq&_br;HIX}|nbYzt|(}W$FVxc*5IQP!-#LZ}+!P=#DOss#+E<U@iNyTOf)HdNswF+DRQ5{vdH577*hu-ItYGTZUeCW9BhF+`g
JEM*t!9MLej}2hKx(6gCLiUq(y!+tnbGM=X|FM%q0)A-tl<o;BwV!r9;w$k{x~XmgAjPCr@p)kVwSceGi#K3E0rg^u%uy#&j}3%K0Ucb0?|DgUROz>3LPsa1YQB|kVBak?-VZF0-$GLf;R?@N`et9}webIFHNxJ6QSL`hzn0bjgs6BRG_4(`S}eNyMuq!t*6$Ms113`>$~T6|Fw0qOIS)C`G%UP^1g4QJLbY)Grmw;As}EzLC;LWiu?CF8QBZ;1yiM3uU7vVEnqgt)cQ)~TH#i3&!Pk%JCCMm;ZT?w=$xeW(M*|)G#A`fJ;PYa3WH5EXQKg=<;eR^6EvE9rv%tOvNe0M_SOqKN2Y^yseKcQGG>1OrI67}$-?93PsD>tEeuCJZdz%ub%z9z>*AfVD`(z0Ov4OYRSa&blY$*|uOR1Nb+fimZlOI{lQZ<O?d*-+t1(q~&D7)C9=Ba-S_5%o2SHfkhW|BfY0^)-B2F+`8-;H-&2}rJD4_Vwgz`ywVaufk43(B+ge!+rF&;=PX9$>#Hot;n4(H6-lkGIVz`7~{_gA84Lp2xpZRDifwqqNNI1V61jqG!bA%p97J$UA>n|5gjfjc9;B60o8WMpj65e&qBsBw`sek{2-)+dPbJ2Pur>TDrl7Czu7#m2J0Hd@_Zi(f5T8A>2yEixHEWw}BcJevib(UsCjmC<XI%?W^*TOx3;UH9aE4&adZB_%lb9lfPoD
|LL;vS29vI&buzCFvBZB<SNhY?;j|_VS+3-8ta(*x>VPDuZ&$X{;|%R?_jr!+*HNbx%_zO5hHtuF8p_)=W(Br4QqN?vx-yupkj<2j5R+e1Hvx{I9Uo@gp*R=+Zhw9;)jKQ;w{27*OR@fYbh}+a?*+V&~k-BwT5;?@0MGg%nqO=^|}!-n8bb6;xW4SQEL~~&$!8qm46F3!UFqcKp$>Z$>2`1s7OG;CSmK+CAOlN4W2;Nm5(OXSFCVP*TkxW;EM~C<ihSojw`-2dEJzNq)0v-L@5427@W$?R!*YG1qK1XXoF1^)22PQAnr?pEjqMtIKXZ6z-nLfy3QL;A;uH8%F^1UztZcE@?00fd0B7#u2~BmpE1MMq@PG>^&UTe%D6a3qo@z+wn&TqIp281MegtuAy;!0d~T3lf)UBLv$tN!YaXWobg}v^Z?8&E_A2Kv6bHFk-eSG`e!T(Aew#|^=O-S!txAJTL2K~7OY6zfSrZ-(96ChwmV|T0mc<~*Xklbum7^Wx4jcPEVO`2!eadFfvC<UYMXAunGmXJ|ZJWvG8<q`5TVKX7B)b@|S@jx{DvdUjX5NpxX*6NHEB8pl+~T-W!WswKW2aLa*V);9K=_Rdw-o>mF13hNpk^8+47tg*KP#Q<iF9ZI2^pd7XRI&`cvbcH!m`rTOoU&;?Yl+-&bZEFdwfSRMy4@yyD~@B|4Fw7)elGww)r&JwK)oLV<m70JLwIf
y<9$|xjP8E??-KEXzxzm)+(=PtN@I(VOm}bia=JsyB(+|dgC_0D4~+H!fYDkok^JyrfeEwc0YM?SF4k>y$=GRcVZV6SH;K-(4pq+jh>XrOU{`BCn9FJM;mRXeM_bW-p-I%77fHQQ9FrI!|sRitCn~h4-4UeI`1o>N!LM}Ed35Zb=Zho!V<PW(^U52Cn^t}aD{3R$ORondq{)KX(jd@9{`+Mw6r4Y<20@hRnsjt60k;U@X)vaMu?iELnB{?YO)g>#Pa70$j`l7?X)nmjt&eR@GyDz19PM1MHdUAAiBo?>)*Tgp&;u<dP;5-%8_qXwlC{Q)`h@LU0i~Qc<(RAXBYv~I<daSfuy|#qGYDRqrfRCo6jT>vPgoqA_0pzGqz3v#P`Fp%AEh``d6sG=o~{-Uqmd0%tI2*=lGAs<h>0+SO1HnU=LB`o@Z9j0sUZ;`ZGt@3Z2;1buyPgBi<Zpqm|cN^f#dO>JAs5o?=vqKo;MufFF9lDWuQzH^l{Ec2E%85IeKnl|lt&0jM2~nv5)hOM+%4#46-L*y?tuF+qFsZ(atjhgAX75~{ot+^GE(Q-_xmZ>K%CgM~ybddBxsIWbL`YKSy(thA|vfuTv1ISIZm7$-*CkNBt=KDc7?v>h(qm*lo9WP?S-a^rIAu5oUHxon$&8i)FoI|Ah(*xd?FJ-LUw#5ATT2dR3)?0veuOIB`}8dQ!MK8c`U_axlHwk6`{yfAO0
UzBsWs7U6qbk%rKoGs#uQ@!)8G)Ks3;U=--67e}bS7w4Nit2ie&aRBhub_IShg3fFo*ZYjX^iA6Ub;6n2n<1hu_EysmpY^?&zp&_*o`;UpQd*Ew%hGP*73i35Guf5x7Hc4mD|2kp_%zDXs_Ac=@!{&@!f+A37TJ%Dl#r%2M33!rOK_xA(pxF$4Z6eoz_|s#&b&~%Dp5n>*~vDSB6K7RD#*c`(#CF1s!(Yy|qT7@HG~!6uCOkIL1rPAi2{pzNIY)bSg+p5M=?~w~L7HWj3(M0HL@GanNst9>kBj@re<_fWXw!Y25M3MN7xdf({fIEVKiulP9mz*+e2j(}4$O+3yHb2SR+D8h_09xvf3CWmU3TVit*o{!bfGArB%eZ#@7<D{#zqu?I7lsTwE>i7CK6ReBXQHHXz$kY2Nzwa%I{x>%mXB*wT~C<CNeSpg6#{jY2~#AB{lkuGUWTupAA2afKo0|aaoN5qpv6Lo2X5-iZXPy_2)Q=pdpdzgWx<#V6SH8UsKvtGMy#H5pmS0Otfu@#^_=(v)!#|;lvl`AF_LNODSUH{w1EeU3(gxg*l9k6Rv`ICECfmP28l7v;)qNUk3kw5W=i8tl*B&|76s^F-Mt(Uu#tX*n5y|}5vAzV0mOACD*s*nb;#<;yL*rkTW&n<)Lzla3Fao@T~#GCC!&_<ehy2X2B8$CSecxS!Y!K@FT{xdADGX7CyTed!6M0D$+Ja~6^
y{@P!!wwp<De9sBF{CULe8$3>dS^4HD7UG<M8X?LEba&LjvjONZ?^N^A2rg5P}3D#okMo%{AMDuaAV0Yy4{$&AuWIjI}g@szc%W)KA0zXG;TF!@t>}pa@Q}zxBAh~*giuB{bNohL-h~&_DiBp-&&(8Tmya}=O-mG4xNCcoC71Bi&K(@f!N~|c||8e!{%Owwmj#Sgl;4RL!vPVy9kPJZjEh7^-?Wu=eD~JasWGKvt8W{s>#G|5KqthLKH)AnI7m2@Yp_KUu@w|bjv)6a&@&LVIiP9v=+*47m*y5v{ed{w#8H>92#<Yjjz(EuWj-e3aI}E?X~k5gV3Fqm9hE$tN|IJufumIfg_f)HX8`E_AUG=j2D~a)Er%|Ft_b-8j!okWhEiwdW7k;@cb>`nq)Gghe~meuymX?+`^hJy}VaGW4dIQ-WE-Ond-%ggjF)Bh)tjWFEhM{VPo`*0-sg<v4%8*mR*1>SOXP$!Pb_9W((n=uS|sld1JGU<fEoK1UOaREwJY6P`#8dHw|aElBi_@|542%VpcsG;{@T|)O>JmJ9e6KU?<trCgxmzG{JtM)1rp~mGCt}G*Qpvt}8iWUiZBwGJV~fq$OV(aGj3EOMux+ao*ya+p24r78HwDT}hr}PMRK8^APDtBGotSA(`h-;_$#5i3>>&^b42xzp|?O*F(Fyk-5DJON+23?mm8ezsqb|00ONdczFBRcP_8`y9nTP+`s@!
j*Q?<Al<(4){=)%F5n!FskfKbLAvFKc?BX{S9l9%d(p>o8$|T8fs?+nkHm6X->G!$xWA^y8V^VQYD39(nL0oD+t~?X2d~md8z$X-x;?~6X-=0U0MPbbg@wfYAV?@&aT%I^R&d3}0GHKYZBos2*Efn-rbimHYI2+7Iw8rcW_U%!Yqeq7@UCh4eG4`XWOCtTOfTO+0k6RzrccPJXn$kIk@Kw%bQXrA2Fr<_%_i8aYqfl&0?O)5&fYs?SDt8ernR08dF_&ZK4JrJRr}Gz;KwEnF1-d*A9t!XkY#3&Dl(RF@zN<%7!q>qdDhBHQ-L8R2`|Tb`Qn_@4&64xj(si}4=*TB%k6Wq#$&+GSv}phLu**QEmt}l0Gx+G$((=B=$lwHjrbVFUZtg+Uj6pSd;l5>_i(-O7?=Ciqb@pT7-G`aqdLYfTO9DS>WWq-_ZDAW1;_5rIPUHKboiYbfgVPLY9+!`#Jq@<_vUyWXOnA(&w%iA!l#Q_tG;HVM#;Qji*S7H40|c(?iy#LCox-;Z%C`3JEL_-gJr;BCe-u1%Rs^CT}l~cK-Vp#5(i^!dE>#1s8Ht+C@)yG<Bf4OF3ehd7vv<>qjt4mh5TD)a@6Z!DzB9gs!XAR0BsB%@K*fPJ;alcENSXmFh@A{7ei;A*aBJzGkg}vuIE!c)Xz*lEqirhl*q~q;IrCRQhs%_OuceP7P(zRc-=l*-)x*)4bnfJDbOF+imQrv
h5Z0&pl71qivA+HW#rJxW7R7(hs#vt09qhfuHx;6?tt^a9<g$%FwYAg%~TCUuFKS?B$VwmH65G~`fQbio%K%i&WD-wKS&Ap9?;gRT|aHwy5w@{w+ZP<`qN~+HXnw(<;g!Omf2NY`CO$bSSwZQElm2KR``v&zn*-((hyB{-mw*92z8LR6A6uPgm^qEfmtKm?)YK=36Aa4kWpKchu~E_+C5zR;JGubq`H>Qy#M_&!*YI^9G_Bz2Kd)Nb}Pw>TtpBWwDjWyk5l3=rLE%(W%9}H)sd^bya64<DQewL8VO;nuqf{FFUHCI@b~gqF5v^R;BLdvq<fBaRoo3Jleny7?5{%x(?gQa`F33euSyb^C0Ya%0Z>jIi}gc8)rCff34`(V;;ob1)q$Ody`-IF0Py>J{m3s5f*%`%DCs6YBEUdqHbuBtPOSJ!6RLl`m~lY^xE~&A0+cA1%aozuBnOrdeZkHSV8;^#R(+M5B~)Ca6NEL8;eOPR193JmC|!oK%Qk;?ZhX~CsoSBpogY>X%Al>#DS*u!RaRLv_%F*xdT^K*f-Wn7PRx<0EgIgJ)b=~C5Lj~eAIWY)rWMmD<eKOo-8RvoKiPtk4<qaS9*21YuDp;5+hdb$U&9G1f>tYJU#JA<Y`QjgBT0c4`p5duEM8Y3)i#_-PX|u`=0O4bt7V(G$NNJbQ3QFjXqcDtnhor><%(<FS!Y4XYr=_qfmskLKhs<dO(SoH
PoPxQ`FZo(DZw+Nx{k>}owzTRVS}eR2RGg$aWOAAMU{=``IC{{b~D-sK4nfYJJN(aYEp91>^cm})y&LAFuG8$axTK$)mRi`82{<-#F-6!?gc^hMHODrzT}}7Fk94T(de|HLC^<8i3y=;ry%`Vk=Q>5gQBfF&-TTPMD7H}Hq0zE(P0JI0d8)M+Z1I{6eMC6GR_`p8*M~^LM$i5=n|UcaiQS<2UGqTyPxM8b%PG9n?F*@t;>y^XWEzDhNX5}sU<F@R!_$sV*YLw4TaB`Wr7Ld>Qkz;5_qx7>;rLO3&7QOzM{bJ$2u-8scv2Zu6xQsVPNa)S4zg&1+^LH)I&yh-2jYomD*1Dljn$idNu6F+(L%7BX<6$Q#SL(GDEt&M=VJ$<9GVZuU-g3^fDR9)=X0)XofhfpfI`<2HGp?p&7}z#kL=*P+sJ7IkX|$$Z3eLr8)8lq182skXa}b7Z6-i9Iu;(^<66n7r?I2%Z%9)1=`P)yudhc`z(!x&j|=`1}s=)(q?*O@}JtcNB#_Ka&2{?5>$}TakBb=z;RlnP)sd?J-ZdqLk}D6Vzkrqt<)ir_P|<3P<hTBUh#>Bj2tzJIOl$(IUm#-fiT@K9s5dwr;q4q@SHjqgay>*)A?X~pG;-}gDC+zaX5Q}4@PK}U5X=Bu*g_Yc{o1;-rnV$FxM`?G2_YSaU}r><6E!XLzub4muQhiyGifZBN|nicfxW0@LozYh_Z}_
LQn_(FW*Fo2B7~IOiA<Wca>F&)mq?N+T}%W-XfUrFf|y>M31u_2i)K3qDS*sobX=N#9N&_q%YO%xUrDz1$$TL^JEIG6kwvjh7g-t_aM?Q_U84A686qV#fXi}cg*j#&IC6Rf2|xOi&~4@HAQbb2s9nMf%?-8l5Jwm$s*W?q?h|NEoVhfqg}>WaC?$awD%&wE_f{oqlkrSI&&R03!Nb1c|Q+0{3KcZAorK&52D;vK}7j%EXQk;5RC;x&Kx6VbC99MBJlAe0DLnJLxozFQL}=vDNwN$CsM3m3f0f_#_Yd!zbYGYYLQA}oqAGu^6}J(bLB6^o&-t0)3MZDtwEI7wn%Ca0*WV9*on??VH!c~T?;h866uvq%UScBzp7GTDM6q6@6~r@Fz>sVo}1hepFmEgZ!<$K50OQ363!!;)k5}iTojg|Tic`*?8wTNe&wC-{6!osDA`AkAojJ@@bAQeYQ*)LXt+{2KdV9vJ-pvYr3r$GTx=J-2_Jk`OB<Pjjm7A164#bUIlEG)`lFe5+g!zO(RINDF;5@S!&^%TRmanLe4dp%qxu~wf0}thetBQ3^l3My;I~WiSf!2Vv6=@K{c%h7l|$lx@;|!Y1D>n0N2^K0u^ELQDk8*jG$;-2BeBZrPVkP9A3#c7`=V8cM#W*W_PqjdXSrq~KL5`{3ApG?2O}NW<Odj%Csfh{x4`K|73QYX{io69R=)?>iF@g9GGCH1fx4zM
kRD7Jr{-+OZ&g{fhDhk-d~sFCp|WQsy0c7V+}g}ZK%-ikdjzMoXGbP#__o_#fDK1Va!Ig}BcX0*&=A`gudYXtShN)-aLX?M=Czd!{G4a3UQZ+%VJ;C6K;M7*E9?ww+_}rot$1uN5gO}z5fUXse0<cQsu|Tyq>>;$phiJE8mjICUj{?H>jsU^rdfZ$xEzqDJ(wQiX(KH|11weoW8Y~Re(qzv#EO}*IZ7IC12lb8IYv9_9>0;Of7p^5Yi}Yb&ls)>FQ~DdoU$+yGBv{XN41)62(E-z+y=(S)g1^b=|gldf~w_Q_1zakAg&%ZKAAl5P_h?;YJ(ww32=5(PoYfvJZzVw6n*d+S5tx^xUGI-;}gaxf2yfrbF2Xx!|*$a<ZBM+85)nK?{OIU^l>wJ%36&azh7?j@FMjVH$d+)EJIM?@U&E_$B54rwv>%MBW+!N%+*6Z5iBMqpuQ&s1#xT7yZnW$KA_*_Siev?)^9nt+b<9zf*~po^0yYw`sn>3C9VI=@Sfb8H6$W%aA8V<sYIO{$uh)(O%98Cj58Z%B#s5Rw+<arZ2A}1V2>c@hK>~f1R6dE0%&>MFaIwrtz$ZV=^2MXMB~NYKi*DXAe9<8%0#;(wXD{Hzqs=`i|Xz(Z`c+ed0YWB@C}V#LyQU4^)l1~MwhO*t>)*{nd2CCqDp7Yzfv!@@nZjT_GK8k8L<}bg_S!uzUJra)Bt3ZL0LB{zh8ep$YSGL
DUUoo1b`NG1C+W2kDmUVJU*$5SBVqeUq?2@<%R8KwAjVjM~v9`l$O&+Y%JQ~2Jfy4LV19(kd_%vJycFp;;<1%`QuM@>YKFfyWqzKKW9wr!Gxl0cd7}lbrs5WFmyC1@npKN&9?-Yj~RPy%W7HbSrN`{c%uYhk?nZCS52}H>v_i6AW@k7*v^cpiHCqjod}C0ry2cMpQdHiO4+3ih5O6#vU*NAf^8bV%x=~j3)p2-VyKUP;Tb>XpGT!m2}i%$LGO!{PZeO{E>oH4{4oFcMPf5>nI{v<PGGyc#nLDtt)cV9qT{8I=udgLK`7Ht2MsiSnIe#deh_!T&SMh+<Ks`+n21hS>m29X(a|hMxn2J~!M+8(z6~nJO_jgpm~)o}xoNE7w8p!X$I5CyR&{*M42OQccZM38UUtjWBHWfruLD~kCokZ+a+7dI83HgrH!D1-sfX2j3c4$hoC-|#2`yn?m<!fIR*>ZI`lI6;CH?9R@?koL-ELc2biD{CLJ=|J0gTn9B(xQzUp<63FP<N}sO-$}j;zB994Vmv(`zoV5+(*Kc7b)fg4KT0KB%OKAG)};BfOFui31@4&AM+<==Cki1Ub6^7d7euct}<cD-Yl@^`^5Ec+Bv9_opVW=05otbw1`>3A^<e<@lNO#HZj0ETr;6bAYqp7#J6b6-85pW+C-GeR)xY4nDr-%`<UcT0zO&kU3G3b=|rc+kp{~)1Y_Gf_1$BpyM^V
Kc0UEA>U;nN(lGfU*jB+t9K0L!#_#Q`?`jc)w-MdI;f=yXL1RJS^sfrLC*A}!zi_xRuF7^-zcOA#S^x^7?gw0=$>RUnS}^Ox87LQG_NJRLn#j|(VbH<{#f*WjFZC)O&4#thblpQ0+;!T7uV6w#67Gm*V6fKpnVGpPXDB0{<0n|ZHEkdsyLR>GYMBD*}D)`4G6va0(?W19Q7lPbo#8AtJ(RH$i-AsfMeUy^g>6H94t~^<oMRSIPuHcKxE%m5;%{XQPM5PQEVT&^AIh@CaRG4NY6s?bL>{rht~{BE)Ywr`g6X=GKLQ|bB(ORJNx;Oh)6R?ACn=)cjd&B-T%ozCcG>27u-C7!P*{IV&4A;Vva>|c7Y$df-I#EZ&mTcU63-X*f^7K<QSR66iZ$l+(tF1MszCq6@l6M;vOsy`Q$6@)-MCU^Xoa<+&G}d&HSH>5Vs}qOgM<9ThsM>_^iHiVkGl9>_AYnEAI9!e#N=-DX%@3cW!R@2oLHe&68r1UJa#0J4L>)=t0!BqJC>(&V;ozZo;_ea>!BYgR~#*zZ^KcJvoFB-5J=_sl<C|csoFOBsAhDiKFWI^bZz8%6UE_Gx3jMUPLgYN3|F3C|i6XNS`NjB>!Z~Bc-xC;WGX{P-86X!pFE{&|Od8)?&FxLFD^Y+P7eI;#d20QV<<qxNO&a`7;8fyCPrJ^c~Ui3m?1T4X;E@PY-qCVg45YrAgv@P;lvnp04jb
Q1k20M0%hZ#wHS1f${0mv2Bxd<Nj31{N}Tutmg@dtff`9(85w;wT+?pOo4d(<m{kSl12bX-aRYosm7SbZ{w5slwM1!3lQ^q!&$Gmm)|r3a8~IRqUJd0xtCwhwI_OWJ#jh|nlx{uKhI7i7T(?V;Pc$FGmcL`5aA~pS`}k=Hj9~NTX`gKc)619U|;&Ue>Xii@PVot&A&Vc1GGnF_U&N>MOqXda03B{9nnEfcaRZ1!dvbR^A4MzT?aQm9)sFB4RL#_nIc+S$uM;<Qc!zGq1;|G_MBEVGDQ0R@4{IKhTOa5={Sn+L@4#;X^{1~w40qTlR}ZV4e-*K<8gZIa%*4<d@Tc^rRmvl<{agbxCr#mujd`D{ZFI&*<OJ5Z)duEI0bpVqXqt21f_ta=-_?!uuU8X!H-p!8hoCop@k+qmE}6yfMgD{HziXj6U2ke4!kCj@di8FUr46TuR@Rj(UU%!Y;YR7Xf|!b<9-f)UjgkfMu3k=CFxwfz!9S?EhTN;amq!vg(P^9X!1*@03snc9(*ts5HFN%nVaT0)Ialnco5>wG2XS!>w`H|vjZoGih-jIKqhP@k6U&AGI0}`eT^+jN`+d+;h97u2jh?vDm>*SKNSR~U%insvKSL8f}IrT{#R7?&BWC<V;@k<2@f^GL5E7KDhnPfX<U!uz=%DD{NnIhs0XmhU0tSr+=3@8)}4mi3w+A|#iQ2Wy+C_2A%B^&A>=K7VxTJ4
g?A$3m;XFO;DxvS!U!xqP*z=6epYCIguktQ2tS}~z~XJSL(2xWaxBzA*v`{(5ds7OP#+yVnd!d^Q8OgNP#M<gCJ{3H9+FxUcyRk?-B5ShzVVZ?#YvWth`?-}SSr#@+eoedA=K$!J(%npI}PoGEriX`ZO!}~;%tt$(4W-bU&3j+K;OR#BANcAVm#gPpC6-!D2Ac2V$?Frm~1|aK<eAtV*HO3Pc#y8e(BVMZhnrN4ipptY(NT}_rAa+sx1jVuf0`ItFtIb788|E?&MLv9S6N4zj46mF$#u5oIDWSL2bfnlcIp>(^y@=GSfetr#=i~;t<^6NGT>wc8DXGcXENp>Sj>lc(;f0L<lDIY6ZmwY$K6L=N=^6Dlk(al`Kjv;=2tqpVaIz6~gpCktuv0VYipSP-GbaR^h^FE-49B%R8jx=j7Y;fTsiI^~9wFkx*y0A~>H02GIXt7sY3E4Bbgv2sRTj-bW$u{h$T&yBX411CudnZL;3v<CfuT+0_?&EmtA_KrZ5Dd2#c#g=rRsu3oPI$zuF>Bwo`=m3Pt6%izMzSxI2bmoMt&;Tgdr;F>4YNI;efI2=M!SQs>ejP8czU8LYw?J_&Xl$p9_(?e0u!&2`~jXI9ZY2y2_25t%GfvpLz20*`;0K?WpCSm9B<Cz8Ck}{zbhyR^IO%IX)^Dt(Kpb1qezlB)tO+`B)%J%JZ+!)};9Bn0x0{rP+@DTF#vO!$Z(Y`nJ
<})<q$CWu9W04x3p@{>g?cL3!@;C!ttcn4BzB(<a87ioU$-?~Zi|ooGG(|HM-Z4^;Z+q}1ym$kf_|<}+4`uxq;T@M)xUtx6o0iL^@;eJSR^YQ4Fut)tG0eQ1^nQ2@BRdDKY6)J5B(=-Qf-FjikkFlKS5g5}cdm2323sxk&8@anB@n%~VdKb(&YWEhM=S&db@1rqq^)$2eGDtjN8nXJT#xXWjNkc)wV2L6aPi8SLVl5uw7#0^`i8%Zw0wCr71n*=r8Wn;vJh6YR3|i|CaP#|n;1)LG>`c@+ySMffA%AJtn7?ET=9E0^I8I()#xp~=6rbmDMM!WbEy_jb(MZue%=pg-er&Q$Qm%!@d+%{FDohgo}?zS;iChIJrPAGS8CeML1W8w^`UZKs3dIiaMsROx+Zm<CSYI17=e*Z<dJROvwi$csA68K`3gJMR1YP8NE!Ddr_j%<_3E*csk?8way09;1@6|3y`VRDMz;53=Wl|PX8z3cs=q=hL?(GI^<KVeO3C41Qdkt`FB|TCaw{~Kq&-go^YDWOKjzMPXLUF;@*0oF*Hx=q?DN>;IKbfmlA}DV#%;H@wqFo!R!pCulL)E?xGB5s@QOOXBpe_!N5Nj7xSp8$5~gPqj><4aiJFB(nXd>q{1r(k0b-l5wGF`4F`0jAm@%c4!!$tqI9dl2O6+_8zu-*!ysX$kMW3MU?^uqC3Fm9iMbhCaP?n%33~7E8NC&tb
LF5u7-kLRV_#V!R;}s9FXelrOcD*E|k^}!d{ItQ*MybR1y~SLIORH{QgS|kG0Wyomz{`@d2oWwpKnpOoc&EII;ATWD<R7Sfn91I^zr9;Q%M+Xz#&kufVY66igR^8`S?k6DWDH+(^3xMyVl|my=F;{fv8t4c-bNpW!`=dhjFZcKbMXl+pE%MCH8QtNv<T;UwYK9fZ)sa{SD1z!<Q-zxK<zD9t$1UHmtRWp8xa%S#{C=bs^SI-xT%V{64^k;Gr-ISwg$js|K?;tRI;TSGpP07Z{dQPk3v{Z+_69b)7G{^6EADNZ#V*fBmxZ|KnrJVq7e&*)?lHjNj{Eq2n?2GvdACFQE1;(D0@8qB03bKMubXZLSc<$CQeJ4w;eifL)|h*V!_&830;p|++FnM5?qEEhDhPS5HB_k@DQnb83!=k<K97gaC}oM6QZKUr7R#c3OQkaMccT`kM0KBY1Fgfd(S(IdOyRhD|l}6x!D$sQ@TfKw6}zn#1ra%CKN>YtU`d071Zi5xPjT@KEjqS{lq`!y*H)2j+MM<R1D130$`7Zf#1NE(^aNKj@MA*v9N#qJluYt%{SKIA5RhYLsr76aArfL>V_Mm$(RDP!MQ<Y0x;PxpDCu_y>k!yxFyCSlqlJm=}fsJ1wFl7a>i8my%>AiHue=mfWVbMSUq-)>QI_ie$t6$;JgAL5#uG{CcS#N;g}W67EK_0pg3RaQHwE6;>owh#7wPL
o4oW*GavJFB4%}ZZ9qWs9DK^!@DwLINmXGbQvhXq{Nr8+r4(d#UBxG6aDSyIbB;EBe*rMcUm#_lX$_HLc%@GZiFkAwQjlDQe9W<?dR`ET<!;}Tc)i~)c40J;9s(3R?%uy@oVyy*XX$S3Px8T}sl)Q{9sW_`6?mDcskOqLpVTSU4GdE8sg9oYadzMcd7v#8ne^oWYPHGb<2Q(XuNSg08?zpE;dj0Gq&5x9%v@p(LFd*D$}yWbe{nwM^h58bR42&qMu#G&<}>du`L~WOHuU%bKO8L}R|w(k&qQ4+sc+lI{Qmul-q*n?-|R9iol(W81v*<+7s8LwH9D}1E9{Obt4qT{<j;-p9q>O&U5;1fs<BiEw{YJ!C8u9+H+78C`u0n6`gaop91|TxTy8zDyw3%48B@0}&T@W*MlvIF6O4QgqIna}fgJzcAS2~}UBiV7=<TSnhrytzg2}YAHgSOE!u&7uT%a0KJ70;k;eqZRPbt#?!|OiZz9b<jUspXh%1c#`r(LQ#z<-mh<q)20;;<lEcHttAX{~=f<`yz~3jO`!^YsbcsH8xz&LxnAM})CWpf$V2Q;9W+8<3g9Xv2y)k8W?&5$xOd9pp-~{(ZEt<Diw$t__b*9NPG@lr*1btO-|Tqq*wwf?Jxg&SS+pkyf5ZnqMN(;~UR-Bruq-xg-4~pUv{exKDQC1KFNsb&l*0d1WDxeo`0JKSWnL+Afc}%h{T~<zT7U
mI#PMuf_v+ub;D!y8Ty?3I?WF;zsXpoe`BzqrUz$J_Zs~S@JoZ)WK<O;ID+#209e4J;h>g%840O()IZgU6lOal;F-ySTi3VrUPArq`Jn!9OcmsWQlM3wXOm0v(hCP@jPV4Hm8aaoKSQNtTrm;ct1(%EN;tU5Y*b5H>5WdXs6snL|8t;36Mh17l9C*>XimZW;6K&1hb=Yrxg{Nt&N=IG+c%xO20VMB>xIiM=k0k@f;mvZQV&9?0Ad?<H*3<J7AlC2K>9BXaI-dk1EwP#8Yb7Ljw=#b0I9>zJ<x)&{D}SGdkd?daNuwyCx7vt3B&2B280z7vbA6apym1-|-uLlr%?_x@qSO=CPHTd{LB+->I9`-c?@f0TR*7qfMQL9|L=xl>AJ|zT_9t`@PKQ$iND^?oFGKlJz^#Msv8zA(vE!37!v)28e^Iqg;K)6>Vu7;h9Z~PBez)jEez{vqk##!@Bt05_qf6RqZi2cfKaLGrGl*4ZjGF<*t<Stv{p{>GSsjojw;L-xkC%m=~;O{KB_az+AK~f3Vm4F>j~uW+ojsn!x$#I&@ZN&-cl)Z7)XbW4sMaARE31ZF4$^I*)db{ki5+6fpxnfkk9TrG*HRl37ah%Rokk+ZzQYsEs2@BTS8abyyntgz!j)vwMb1Dn1JNpub;zWi0QPD*pv+`5SXyqjuRUof-9>1{qq*5d^%pW4Ksm-M{ylHOT1^s{p&BPOMsrj6=vF
4OBCMQm>uX5M-pLxIn2A#c=w2E?#CQa)7PM8g9}jy7{=mE<OzX{>txyVN;y|i{m9ZcHyRPz+tH;cjf0$sT2>_><4DS0mQe<io5i(QRaG&{2nBq#Quz7f-7Rf85o)TadMR=Dcf-<H3;H=X5G5!H1!l;^=Un*S=&6RRAqFzcicIknbPM_A_rI+dlO-&VvyGzr_q)}B{m{FyJ#2Vd+M~o+Va#VJ3U#k7L^%^nBa~=CkLqy8?4*}1I&{vKFz%(#BKM@J%g(LJsjvZel~t_R(T72Xc*p<uH8suh+&6Eqgh{LN+UgHG<l2*rL}6fc)c)QrGAQ45ipa8T??qx2@b6()!&|VMd-UsNz>kzrJ6YQBUr&tCfdU7Fv+Wwv@=IUQb+f!*dign|0#^pNbRb_a2~DhUl6Gjfozxk^vJE=r{kf;336U?Kj}lJ+OjZ`fG&vu3>|PG2sVQg`Y~z12w>FPhWXoqUq9BCFR$T9EVH5u07(^wMftMjvYzC<iz#n#Xa@VKk4cgq%v$!9S87usKo~qkX-qtZ6QFX3+m1kdK+4yRgJHEDQ0}t<M8ZtTGZ;xF)|JnlE7Z0uOmW@sZyYN00TEk9j<;ZY-pzW~mDy#)VS%w^jP(mDUmGpt^x$_z-y8!nuiyWwg8(~er|lMy!0_CW>Kr9L-5i!QoI57w9@uiKzr$l;MFmLDFufUb){rT=rf_d!9VS-yjd_>>ocnZH?xhf~iq9n7
`rb0-^0Kql2Rv0@8j8nFYVlCM4XD2gbXFHK#Qtz?;6U0086+=loG}?`SfP4C?4Pv#%*%TlI_H+CTVR_ExNM^eE;oK;VI@2e)^lAw%e)Fg*@noR2wyHKq>)78&A{>v!B8;fM1u$*XQP^TBqo&A!C?L`(Y0N;Io~6g0YG#z_IPjKoaUAxOI;-%WH$N0jP&L20=UuKW#>V?Y!fjWou!0l>pQZXc|Y+B%Vk%I+E7O(C4Tq(H?)XrtPEz8HXkvdTDW7-;FKv~el40qbo)x0#SKOk&$W}mo*hEpw%=CNpBlQzAQ&0@`@WUfAuBWP&ESoW7JuE_LQYjXE(6iqsA?UcgxF3{8I&@(HPkFz*EC>XDV$GlI9XmF#V<pp`>+!RuD5s*vCMwsSb|*-0wi!sS5}K^rEbI5n<BsI*k~{$uFEyQghoQC6+YF)e6K5loYLkvMfOj)Ne%hjV#ii1k5|(yNV}r{%O~fL9;pj|nyv%jihXK|x?u<7M|PUMNhtOW=~32t(`kyo>kg&xQ^zJA=+ehCQRqr9ZDo;%b;4jF5WX{RDKYr)tGxH|vN7G=4zggEjzVRdEm(RkEy0cyMJFK=CnnK|cR>Y8S!KY`Yl>tTTH+?a3p%Kuje`-H3@V~6VrP2GD?686?BD$)m9DfB(*%FM=fRQd#&K5S_y(v{WLmj>O4lv+U;#7C{^e#Ex9J4Q2>ZH_m!g&0;wTD&pn55lm<qpJiCcJY
cHB}|NSalkIE<RuKZ4P?dD4aup6Y}@bv5QwSiClr4*BQjOFMMZ%R)b@C<t{NwVeY`*ApuK5%1&G@~qXHg?c^2YLrl^UtJs}DSATS1e7Y0D7;x!kOmQJ{`V}!N+c5iEoktKZhx{m71Y%kk)H8s+&S{l0jo0^)9WS;FIa7zKHsS9aSJc_BcUiJ4i{{FVOwBecvMpme>{C`@xQPcPO`6-v^hYlp7T~$%4F{UD=N&?OD(GQk5brRWC!`@RtgiRudJIVjxbEsJ48?XLjLu<J7pZ*Zwyw$;I*&SsXK=q;2W3(r5pakopTdpw=-b>4|SS*syz{s`IZMAJo|_{wxSPZQTNMEuQG%p)gQ82I7NLMnyb2NmS$X~2*;o88w8G+rn(<)mSa}LmyDP=tF@mA(>cwtRGb>=%RA(ty)USm#0Z5|yvLK!QViEQ%^J6sO3jeTCQ)}Ubre$jy2?Jfi=#>OZ4a;0BM~`pi^-?jA8Z%^RYYp$hKTcL5q*Dx$Z4Gi71G-=*=`-BJA7jXEQl^=@6DUdf~XU<2-97BC$DUf>QT$~baJ7mox>|yib7AQx_^db^SL`=)|ze9`vvuz%+z*gA4dtuBEdi2gH+HgQXfB5f2B2y`C;8#4iCu}-a4#qp*h<W#6j+m(8|2o3{924><BbuW$6N*D(%3hP9er+LYRcTYXKM6kR3Bkr6FvhbMn5}7C>@`_<l`^v=YJ`-e2>{vp*BFu0RR&
V~%S39TV&M$vUWmR{0!boVA^_!5Z*a6y}0!q-IS#ITBmK@zKUG>}XM1-uunF09~+^kx17AE}55VDi6e1noD3X!gkq9_gd2LWy}O>7h~SI5(3Uoh%-Di>&s=vSrXmlB*_;BlqH(B8K$94Dnf4lTQID+htsItC}iTW66n2u@-qS95V(0hE7CX|R(<5h5{a#rBnV-nwXMQ0=OeP^?7Q>Yjw|S(F8aIsG4&Uq$taZjyy}fuDf)41C2sC&oA~VV0f)ppf!VYJ20*n6yj!)jnP@h#<{&EkYbHW&oCL5We~_A59lF!B&zSG@PPk^=HfGzQ|0T+aqNuzi*cgAw6a8P7!CHvdsb<ru*MRr%03R{GD%_!H;nXIquY4$1o>OCjL6nukA?dp#+Kv;L45DD!OxizCds3@FjZ!T7sf(Y-zzdc<@KzM_#2*1Fx8N)f%WB6H01>CP0qcDfT1HML;o2XX7q=-)%pZhDJZZ$B)Nz_R@$K0y$qBtbT>kfon2QgkwS>h$*Xf}=A`tkZJ3qQ~_pWO%vitI>8yQGhk_47JY7WX~t)-5*(o=Ux{*Y&O%3Y`dA`m2HRY160ITA3-%YMEDlY9+HpXc*Y)Yjm;DTDDz6D;zw2XCk51=XbZA!y|wJBzl(LYZ|unW|F$twC}?xzUh{a;senRN7Dm+={gPGsi(nM{CQys+W2Cn`9zgZ)CX09wJ?@u6^7gZsqA@V%oUk4(vW_;{dyN
D?H7MG38LcLI^7d=0)A&oXbAyb!X=2+3f4f8zvTJyh9D)!zei1E086t`bGB!h@U7m`)wvyg|3b|aR#U?AFZS!ioGJr)~;lAI*>Px+S5`c!FV`gHdN+&<%#g()vW+u3O{SR&oUKK`dK~nb+TH>!8M2lyQ7x`tOKl2BW5NiO?V^k8iRgYuUsrxhqyj3DF$t@HGkiA>_UI8jWvn$!>!03o>J(PQA9|qCz8!)@EyvDy8S_Up-IcexwLmk8Ag&XhF&q5u|zVF(T%BVvr^fq+V7{KG>3A6=vD#PHEuDx94Dew&s4{5z}H-3`o(dct_BK5lUpvsc*#sz&-pNB?633#!JP;G9xS@d_MKau%cyp+qEpxfq2(+1Z{Uv$H)&~L0zqvTr`A;25@A6!GHsI)y)+uIME<Vm;=}1?DR48<5t;lWKzYEterC!@NC*BdGGq0TTt2-zB?jia)W0D8#qPB*m@&U!0(FW%AT~l+=~QYlKV2{=*N~>nM!2aw7%BR~JitXwN#@XRAmkJ?@$$@7)9Lr`Myg6I%S4@<`v)*D1ES<qXL&NK6my>Np}Wef@ss2YMzwr~tSMVQG`C63e+~?R*XgU_FP~qus$ADabgXz$Lvh5{Exe{5Pi52h&PHv72}4@htdbh%U=jp2hG{-<urQ8Y3kfvb-<?Yq6M8|_agWY1+!aPtU=dW)rxzY6<uWs0ZHInBOHYd!o+H-o{Q`DKYqPZ2Tt*pm
=M>TXO5<y2@Ilu_na?*f#S97V8r2690)*3n9Qm!@Ru2XM&b@X?niMw(s!2Okk!Q$Ohj3du0Z#iwY~XQ+X=598j0*vBScW8V8H=JC)AKGb`!*-{-GggmmJ12<J${)mj8ufp3|EJhxUdtn;_Fg2r|rUze)!m|{e8*Pc>KnyULoildjz=uQX><@>MD@S4-b3?{+HM@N7HSY9BQ9n2_g2;>CRaJ0;fiZ*sgS@0xC|`;5^<k$x55n6ZFn^LOZNKpa^o`%e-ZaJ7{)wbhnmEznP;!tX)*m-0)9O7DIgQ_aJ8+NTsGt$h$OGyaw!<F8)YD>sI%sH7KuS?X51D+#0&EuS4Khf7uZ~UOM|kP+*$Lx)~ZM#c|tN1$upQ&2>q>U0-~lgz(s+nw=g3G5L}OdqrnoxBRU)JW&)|-2ojdn&+g^dy}fK_eJabw6JE?L0TJwsJ2kYj&h!`)(m!S0D}_VHD?Etpu`LOQ-05E02wS$lka}onfmJ`Tz2W@-dDXij?k}n$_Z*r9Poh(b0aUG351w+UJS<4&JD0+jAvjhiVj)hLi!IUosG-8BC%jE)gc6L>l~VY?NfXPBLs{!U(F_1g5>OPkf)#&d>;;c9PANI@4BtIVl9GOL@1!7cKCe8KwP4+@bf>YcI@MzMd5I)t|(4$R<Lz@i<GIfwNqO-hPJ8deTEJS;#YD{+$E`VD>8lJ`KD4s5H`2$XJ)|C#_FXWj8*0D(cH(T
_e=EP4iOXC2?byEWr*~5Xl`y5OgTVaZ9Z1%lTO+SP-6q?WyMF8!|jjF3Dgc7%aE7OGku&_DifSYPo<OJ%;}uD_C9F7y2lDOb#lK=6`LdC2!w$nN3iP^2|>s^Lw$EYrI5|@6)62%Yk@h(1#eg885XX+$N7RCooZ#o$M#CqAyJ*$L~Ew_>eOnSa^}_FmziBu72@!wV&;@Y4RL@l>c;GFeJgfV>S4t|iO`->Z@{+*5vJEfPUpgi*XkQck@18c;G+Ev%J*kuk?dOls=+wUO98XvPXH>FbaBpvM^5EW#+Vg6GAfguq1KeecHbNzh41Kd_V#Ww7>W`UC!L6*ZSHwQUbm{&50E<~C6p6<wZt`nXHIHV9m>O@U$c2s+LPejt5D~X<>xR<DO%&WiG1a+i@uOp`9<nou(}6b`Ge^i--NW_6W$fX^3V^>6nLTldW*Gu#4}mKJE~y~3_n7bIvbsy|DS}|*T}YQPg?!^D3*7J%bU%}4l8)f)aEU8;CA*|od`7_qagfH|5#@u|FB)WMcyDWEt+n5gi~58(KF|wB|A3?-bOO#m`;Z+HkLfWE|&{Sesa|m??_8T0^3zc#H-a_kmXxR3Y`1+eBc#ulm7fd$<TJv``E}U=~O@oaaY8(9SG{s`bQvMvxj04)V&tf?==z<0xuSXEfF_jPMoqo4Osrteoa2ivK-5geMk#z&a}JN@QTYXBQ~Q<b*{+Sd3Q=p5cjl1ra>0I
d+~FrF^o_wu=ugD(ydk-2#nYMkW!-Kw`61{O|{BiX^Wgy8SDDg%3^@N!s<C8c&j!@3=tpc1J{`c9&bA9Scv?vK25e~=CS*>uqq9S0_87z1-w7GfCp4+uGBx8=zs$Xpu1)9|IVwQza0^j9jaZnHosT92t3KQ3hJ>XH;)&(qjQQ@2*(A{MrazJONTOm5tq76P`kBFw>;MWz}@?ZUkc$t)UJA%HtNdb32kqk#ftYsnm7I*BcQr${S!ElPZO+2i07%sC8C%-jxXw|kkn7f>;GtMX9xim{MMN_FN5fGQ#Qs;>KMs5o3~iTtsxQv=pL9-GS(;r59Eb23q>HP(kGH7ulygjg)$XtBgmN<!!YfKva4o(j{#|HhU=;4KE$9xuuvHi>u1IJn0$4ISoh1@wy@rEPi{pt$#1ABeU4huqxGgC@<jg!rH>~dn`5vf@=7sX&}QHzNgOY+y1S-+mSVAbePVB>5tQ*5Y&=Pi%LFd}N<httec4rOj9KLSTZJYfq5IujrA2nbZm&syt&cXGQMDjy1diS#C;y#p)|{X2-w6J)UEw}&<tZK-hek34Fsj8a@;_4^=Ae)!`@v<RJJ>;Wj*HC!2^Jc9t|6rri`A{wK24(@sG&e0I)0}@1I56wI2+OVxp)(KunnR0kw5;Vsy^lzGW!V+W7)RRR0i`BffUkN(#XGX-wuiNY3S&TLI*bTvj~;Dg^i?Q9|_2I1*QAWxMeeFAq&rV
n_C3)2N|`!LhI^2v34pIoX7>QG|^i61_lIsn<keq)gVEb($slnJ(Le%lB#c)sEWQ6iJaR(MXbv0$%@~YSV<){Lh~7&V30Fir0CDcK5TSmV>7q#YbK`yTtZs%Hz${^MYT7`$h>j5HJ=_PAB{hZmh1d*7`-nj0WE0kj$sl#yD*x6Xx*z2Kl}0SNDo4(&Yep*M~o65aDxsI_hWetGxMwI0=o-KZ?+p&*SQ!d;tB9#ZdL{qitkxhDe7HT@=8F1Zk_rupmn8~Zhx>^jwP|G3XChgyjH+lM!HAX@~-1jTe3>E|JI=#mkEnH!l@kzBd0t}i1_8(703mSEJ8B(jk`2ZFLq=B$B}X5%yP6tIL!5<x(mUoK|5d0u#kl$R1@59a`IFv3jla`eWR<c^<YTR8^-=+A#ZP1f;8PCjPM3su5PX5)H(&W&7tJuXuyN7k4KEGBvl4}<N;E63r#=Xtl(P{NbvHpR9I0k?07vMcSvv;>vMwsksp6je-4#>hta8nt~7^E$gu(TbsD6kE<aq5@$h)MeD?jy$iOM@oTQlMbl}qGh{LAo!9>J3H;u_Zq?eX1WFNj$6#qdZDNRl9g)(-Het8=)gUINY$9Td)Y{ea&{;6{HT5BpTXk<;;th`?tt+8OmuiAH1-~d<N-{{s^!P~ITD5h#m#z!8brG~e8ayl-exwL(c;C~ZPImo~E6MnzJW4w-0dwT9Y;kgt~3H&OlCJi`dd`huK
f+E=K8bN?}aq_8icGf|3d$c=`F+elB?&v?TtM>l44F?1PzXwNj$SH!4tKjHaK(OEPcANqoIe%NlC<ej5yA^v@w0bx&b=#A8O`EM4#wJYxtqWLY@g_)9-2Ewg>bISd>NiMW*&f*tD(K!6PgKpYfA7pT2E4Jh8id8Y#1LMYUS;O_ac&|oVUi*IcHfwUvrYceD9dYn!2cVUm?&vw+nG8NjtsJN7Qz@MIn9549KHSjQJ&5}28vdrz^T7YNU|WMZ^-j)(0_8K?wc_WoB6eKq`#MSP}xiu5(zmxkpnN!aVYNL`rL(yZ@it<U;~nt%gETqx23;d<xO3#kv;UGSi%Mv)(no_l9ZD-3jcSG*?V{X-rfXClV>?{Pwvc%yjXAQQ$1r`=ElRd&ie`Wbqi<Q7Q>$JtC1u&@fx9Lb2_kM)sZI!54pbV)TV!|AUuF1>tx<$nfBk9h}g+u$i2=KHR!fK;J8;mb2aOx2|Z62L0sixfJi)CvsJqEkNdX7ZhmG@dgCLT32~YwZL1{o*On^ovLEG<hIX2hiOm7P_Q-9<KGJz<otM7x(S(L3;qu(3*yN77(&Op~feMPcbRT<C1BBSENDpwsYkvyc7x|6{eCF>Hy!O*MKyu2=0q)ZaTcOm<z}qj`1fEHJ3nE*?(TZa`)bCOr5j$#YV1J+07!RvVJ+S3C-;E)r{XR4Z5E?Q;!p614v>Ca3ew@JmFl4a(Gq@Dg*(hP}I!OXm
2bDM!!48g679?EDqlVH3UDj6?#>r>WG&;2~LZ5NwUNHqRz5R03Jw$t=9{Ol9uLWqA%;)kALQ#KgX80|`;pw|eCDx9U+zJZ%UR+Yx*i}5~EmURdbJnEsBedRM@amFXosw+>2WV=%a%`>rAfBlX{H%jIOs$Zo)%T!fXg|DSNACh5avH;qyrUY@19N5rn-LE3>*j3e#J#o4OyK7EI{f<Z37+~K#h@sI04w1e0n9zVw|=xL0~hL*?2*W}@=BefbsMGc`tRXhdo4P>dHb|j(F%uN`-+f3U`$=ZJ<qOdoEBAv1zIuSg*Q64;EeCb3$uNToBXs^ID0^06JU4x90}N@c}#|Q!T&#G@q^97we-!4@|$nEnF886cU#mX43*fdEQwljPRV$pH(6GShU_zi!S`GoR%vG@{J>y1#9RSaPP(5x-O?@@@uTAH-}K{xBAPM#&-EHq>#Man$V*pBd#QG~^ON%fs}%I8Jrcewj~FH;$YaA5{4A+3AIQil832BO<1rID4#$E&k3dDv`-EMHRdCY%Hk@(&0Z@8|cX(+Gp6=LqFcqYikKncxZ}fB`b!K};+d?$ECMSjNhc8GSJ;aJG<IdsN0W)pE5xYiz3bs*p1TI&RX$4PgB76d-XZj@Y=;;7bKLJN@z)hHN@jcwQW!428M>2j!?2$Uen?X=!YPZ$3<7`QX<lZ#){O+)07M?Ekyk$Mbt%c`BrhQQZ{OT7@{-e2q*|R@%
OX(1Gns--dc7gwsPUe!o7rOG^E-i<;%3%0RUCnf`Xe6ySLOA$BKgm-u6hO^Ab1ejBP%$cE2x8`H<<^TB$?_g@=iPJa)CX%}h>t8j=Z5LL=Z?nUHaR2Z3I5jXok~c{m(f3P-U3<+_el~#ENOpRdWEF`U|6ngn_VF@u)y)EmK~$$7Of!Zl@TBM+6U$opJJe18p2baI26c@X2fs<V@smYEoMOKnxm)$4`b;^2tycSk*0ZUS*ap<t9(S$FEG5PCWtaBbr=IP6Fo+?F8z}KN!j0>T6`ou+V44%D**C1LfPkqi>Ri-?nnxuH6CYZ{-U>lSaf;1O69B*AL~q+C-31VvDzXPI!pVaj)-ir0YN_2DSsiH@@y{xQJz>09NiTn>{}lYQHWU)w!6C~8Y>#ISvR|}MpSHVI6X0`mZy_!ARkGH=|x18(=hcDdjr&6J6=R5M_E9~3|^`z^O^_z_U=-_>si<5K|S`}DCcd#k6}J~8{Jl-NO*~(A3Dn9q;^CwX%Z4fD8vPDa&#shKGie~aD~hHKoC))W-Y^aq)4(<Jya5r&X=DmP3d8uu83|#^r;XR`J*H!kgPt(H`QeqKfJc{g=0hCHb-x=GqKU%u-d985T`6J$*re>)QPsxKD{7sc8}{Mvg6RDr?4I-&&dJNV7p~pPE&wo+O4=J9zdax1;84rNmevs2tjOVE444oa$uF}7*#VCp3S$5AoEWPIC3k!RT4m?(k_O2
m73q{WGGMpCMT9{fRlGIJlDG#%ww!Xc8A#{-z4+NNXo`^XC~Bp4nMB5X@zuBOD+ibdn>cY$=@j>aUe8D=f{K|ANVtaN8#I9@6v`o!H%`koV*9pd21uVP1_r9kV@@yvd|yq!03;1=?2TT0P$vFJN$*Sb*`sPHAclj)j5(Shgo6<)vl)s`(pn$V$p$-DqYgv<C+see8IZTh-lf6Vp*M7hiLJ(JGo*tG^qwiU=U)}O@rt2k*{dWTRS~f{h7o##;5)OEV(vFea)3woE*pSC}5gS)5#BkIldfhx?Qc)nk=Ot6PkYE4IYdAYxkB{WWTAre9Ny>@wvnH<D;$d?Ny8y9|x5nvs(5x>QCcer3)x8w@g%abv0W=1*kz8?#3CV<XKGQ`~Q|zo{9{>XYOs=#)Em>#{-_^QiM7+&&(RWQ#LlsPIoZX-KK{lc<W|&6@>-S4wj0J=ojsVCM7RMfWNd}*9M>W+o(Mu@7_Tjl{-T^^eNa2n_ex@x#~xNV-TeeZtt*u!-fcn^BIBSZIm3VzC{e1D6@bs#qV90);Ln6z9^42tT618v4)L=UgC*jGh6U4kRocv7ikv|h~{YoWiq>xfTmH0DD9&Q!jazJ7yQ$Wipoz&Fsg^a(9BGpO}C+!A}<8s4T9kr5gxKH<Kn-Qt)ITrpk}|wc9o{yyk+;#Vn~JOF-?MK2f+`dqvRseL(wPV+7b?SqyDI?5+vHNW~xUz_+c>H@Vx!`
m^kX2byG5A!jz*q=Oh-!bc0DL7E?#PzX=zjX!jaB=S|c5Wv;OTI~pYBZCNmrXGNQnzYAR=J2K9n%v&CMuh?b(O_ztf77ABw3u+hQ!H@_DBkXLRZCclX<J12z6q^pW(_f3AE$Mv8VE@=TvcuaH;3fXkq2iAi3-_I744<)5I*J-y1^{CLu9eBqofYmfO5Hq!_Ynb{bD&Uvlr;L_)aLZw9H{wAL7!X=9+V>#yvtQ2VS*G;wcojdB`t&-DxFCx!o;4bG4y|mF2ASaog$<ipyaQscx(aI{6bW4l{4cHV{qlFyvy<`&xXLYM)I~~Gu><@se>bQ+4+v{KZ6Lo9w(67XG|~HYTcuepn$~Dey;qA5OY*&VCt_m=U5$S;N*Dvt(cW%3UJ<I?J?bVoll1P@h%>LfgFMty$_;peBu~%YAHcr2a>SlXNDDGQW|U&WP{7$KNrz~3-x}dNbQas#fu~1d3i#{MQLY*jV>BO<-&-BTLb@_#xo&@lXjHoJ_dIl*_@r2T7Q2i1yLaA&C_;zf&BZ*K;RG#pO5MpECWEoOi0BkL6I38zaSE;SYyw?3Mhh3Rt|dS*FzrBNyv;#&_4CHrk1gzx{4J!E)%e>Xfm)vSyXldAJwr_c+eunBnB^~G@z8o&nUAI8d;lDk#~JS0z2bZ;pni#$HSqBXXR`|e2<G8o3ht+tg{YG<TNYQA69cvU>P2FE%LryPDkoFv1q35PHD`jtk0LM
_p^DBSe&T#r}MA92aTL>S^V*>c?Nab*>rkl#C6>On5t0Hk-wK{eyWUqL@&#iA>b$`LeC-^39WHMD$04}outst%{rCmr=4`F0N|Q3_HKV4h?zTz6DXAhVfL(oQnigv#h(c=$rOEn%(-l&HNre8G#(I985Y^<Am6KKd_KiYClw>#l|^}1ccNZkdXl_aeE{`F4NU01&hYZV0FyUa=}5z|)f2n^>}PFm*)8+=yS`bgIGtAGSSD%?Z6-fO>{Uy8-3KNGTXGrz=V;ml)LXmX$<e}LXU?*u)oU!O&lcV6k*UjfTs7&sYRvKLfabIVy{iAp!RCJ#ZBlspSzV)1M)w4|O-GM^S7F_CQytr4I^~-*0!)jG?loI9blE6ar%lA?x3Y*(cgdY&kg3S84}Nn`zBCMF`O>j@&R~P)LidbA4{35*dpIpBC`@0zm9vHnl71SK9JVc(6T{R=$zOh2q$N$Pg{%})>sIEmNKdC^Erk7_95QjpC8MJ%v(>4L>25Lgs|a?ywSn`zRepj!Rl0FajEb8Ql0JU>RgiO;Lfoquplp&mLg`JLmz$VPyHZp4Ym||eHXI54F|e1+o}-?XSVaOG>DJ^5!7|XOu@+`7(>PFVh3+*f?W13lH#@3k;M1Lc@r0A5Ay6g5&o4q?y;7%z80sD}zWBJ2j>yjRbiJq<ZbH?s%XR)!!JwI~@aT|?iTJt}<ts}iWb?r5u@Q6{8TLnIuRlR@B84tS
Dh}L^x(Mx^ke`EfwMstGL!u3NccK)T9<+wD;xIf2nykmD3-q5>qcoL?H!wabkB`H(9)m0}SL^+hIXi;B(lVWTc!foRE@|37NGO97egO|=b7mh_L$C=v)XhVxURE9yW+CJ2HDlVUdiyZgXIRWPXegi&q33GAkFvAH;ju_DX#gL9YNanDz^@O_gkW~op6^<OU9Up|-RcCmme%HHPlO>F!<JwAS4vGTf+j8Z(j~0k#4|^`yAJ**6?L7x4%O+b6P7$7Ur!M_K<O2rkxwOm*JJMo5u7NPh7O8q|M@((wt&J8p-uy#8>KF0DNxePm)Pm7xTRu}mo-xEjcpB>#7r=ag57VU@*PZ$TCWZCLyKrvzeE5tx56fnD20j4<Ba|~ZO^c3M>udu-&@-0Crj{IS7ZBDj2<Z6CTd6>LjhCu=^-AuKgv@K{9z@CTie>_N^Z^2l%D{a*Nv6jkKwR~hC^PLNz_TkJd3Rb;Y@6J%=fa%YFwXOP<Na2l-D!78)h?_Zujgq?P@+&V0(!hr~QD$@8MdDZqN(BagxC-1$ePVGuHzc%zY~U=ZX2J{vA9x=BCYg!+@bND(HD6aDB|HRGJ1JAi?zaD6tq}SMyy1e-HtJ_BfG|7DYaV%|?h1#c;vIw#w`wk+HkA+0Ep+$9d)D8UZS{!im%{^wzmfKoDx?YA}Iie^y6#nv<~nHo?E%8}5br6iRZnzVD7sNcVtu)@y#M0E2&<C<xON
H{Id<<Pk|fK6BTw>1{F2E1ta={F<D2lqbzG6;5}Z;miiVkAs8n0Lj{dN#3TWZwRG!@Xn$|tceN&o(em>N9h#Go6#)5x;q{e`7+nn?@OqHMj+In<3{Eza*x|#M;XV}wM6Y`)}IMc4mU6{CfiI85i{@ABb?RX5=NkK*0!()O`3;6(2HumKn+W;h76BR%{FuE!_uIqXX^TmbEJ9PfLm{1qNzwd-{lGMg0kvj5E4P)dIhQUitI{)_Wu_VBjtz<r>G#@qUs<Xe5rWUwq;kT@??VH(U?sXKlA~ffx=Ad8b>YB<%Y0g3l)=1avlrF`ET_sByQw~cn$27a1wYP?{<l;kB>o<Cj)zsKz#Ce3W8Yi-y>vXs73|C$#>f3s)&fYX?Ri!O}Y7F;|Gw_0DL8aliz4#^i+09#+?|jT{t-Kf#4#)V7XMjIg8n?#aHKwk$L}3I5S(!kWi?{hAa6>xzoHYH`CZE|26|=1?N$p_9$B=tNIKhbv>oKH}aa>fP@ZJb&ZfUEgtU)cORXgTxHPU(2aVG*!I$_%?mSsBvhvr#}MkDKP~lRBi#Cjhw}DdBG*b0aV1nR>S(^Su81$k?b074w><rz`l)M6EYM<C_zjy(-?42!>(^2?rB_%qV=~_k<0&e;(PW;92cO@Pyp`{Q7#(&;ejMR_;Ri=ww0hyng*s^mi;~P9&h_CiQMjj5bnf}9XbRS?S&%1G9X%1%MC!RluJ6=U7E3tQ
;K-`s5Zj{feB+fc{WW^yT_~q68e{1f>yr(#WU7Gl6@47}X(@6!pb?o;7~Y;QN`Y-iS(${%_xL1jcgc{}pD4`pWIHlv_7koFrG*J``-<$@E~2NHSO02*H)lUBs=#vvC!({Lo9f;4r;J*D_7>*hR1%Vk^x|T<?Z;8Mm@v#PIZnlD4laJVztM1Yfi*&ZiUAyAMSb-UpB>zQR0`M9`^4OZtGZSBRYUVEe5q|?b>1z=?_;Fmj8n{SB%ly#C$=P6zmQ+#Ej%PemreV=Mk;VIFc&~@A{u~@0LSIsu6e@yQs}`}yY(z{B{(onUOPao_eY%{gQ<>_9T`)cA(%G!!B2WLQ($eDc1qUz)<Bx(v2W8Pyho8}l}%Fsc3R8WmEj<WfQ7*7CpX{0Yfqr54nUY)M2o|W_@-~Ul7qNWjw71De-1Y5l`ul#m;GN?5#s|+k%G(m#j~netsg(YkW=wQnjRF-t0*bA^}>CEi#BD0V%#(ctOtY+F~HYcCV$GhoM0kNMmBNO8BAjx)?1UE9TlDbwNBSqV8Z~nz}mBY^Nsh|tN8r?fD=^fX!7_Djgi<X0Z${%BccB63d>ogdB098efQ=#v`KI)j|0{nj_S_`{J!?S<9mz@4Tw%G-U#;zWDuD|9(N5Qhy+hIhPzyE<R{Q_-Zi1FX`ZzD?dt-F1w^{C@mYZqEAd_C%OfZ?_^=!*w1T|&jnrKa$q;8PaW9A*8dd`eX3fFy7zL6W
ETILEdW()PtV(vkKz@)VKCa!9=NAl)_}~RdE4FvfDiBDhYRi)gqx{H$PgqxRj~D3r75d<Q8mlcGsT}d<ic;vn^7rO_w}MH9vxOZEF%$$N0G3+x$53zY495Dig$PHD71f9NU4#Oc>Ihj~kb&XUgPT*SX(uIu@Pcy^iFoQ+b9^nS6DK+8<(Ln04t-0!2U}%L^zQ1T2~qg%o2lHvRzb5BY<$<W8}3EHo1>btF$h%K2~v)**1ns1cl_)6rXhJ^+MdgTl>kIz9cV{zU+`{}i|<>oLib6MYfAwizi86-Eq0Yu0v|!~4Hc$L=yg7#S9XUH^_PR-t`54lKk>T+gzmHwlPy)xU9|v!;)SAyt`v!0KP|^j=dMP_b`5nH8yNv?Vc_x(pC<O{;WWKWZ?9^@V&W$#vvS%OI?X(`1!R0D??)a1UgEZT4}J3ig~1qbqsurdA3ZZU{JKOV2yVMKWJEFmxK-0I53iGh8w)$Q!|1QxT*MA>`e<nSO+;Bv{|z#31LAnhnkCwLlZk5WJ;3(%V}J6j4Zr{1s3s{exVlQ;GFgI#E>#gEC0A}Wj3X;$+H4Cs^8C)7@uftQvNm`-P(ozvxq=@iIl^!&JE%kKm&(Xw@+ERn*Z#z8<A9Vly7V|v=mlDO$EY<GBnI2^c_A_{nlz)5>3F%@Mj%d@nmzpKS#+^SZ%S?O(u`)?=r&)Q0ntQv<;;9YeQ%ILH}@Xr+$eWZ(@Vl``hUPu
{t5n*4uwR*RSH)QgD)(NB)Har7N+~9ffo<u*9=o~A+9>cXomlCYBpAANO^7k9#QD?wx>KVt_I%Usm?I4-oS#eI+Fe1Z4Z!&<~F=pWCkFDYbHWA%`wN+b!#5lBtw9lfFKn^y566G*c6Pr3QhqIl4#R+*B`g)m7+%B1I{MT`M1a3Vdw=NB_ajFO9to}zIKp;-PF+I-rBZ+Dc{n?lYfUQvrC{y`+~L%{@ULY@!NziPdpabNt(SDBym_@XCM)j-94(~)YfUVaU8|YwNB`{={Q#hdCEACW8D!VJ@E`d3(kzyLA^@#*ghHRVA+iemrm3Ep(|ehN6(J}xELBWZs?QhmW6^}g5QlY)lvn(@BQHZxEPs2jFiX&>0xZRh^jC?SCcOh+|ro8v=Otvi~F#jw68MZcVHR3DYqdiw1)96`w(IVu*npTkVtJ4j*<{}R`IF-$pB$N^icD)6Amyp1GI}zYJhZnCrJM;UZ12EI2T=b-4a~(9iEcmg86APJsNht$<6Y*@@iuT$;F;_Cqg?nD??l8yo!O)1^^p{<7??uhFd2LaHF+aWYqCj4SHTlrHdM<tP?{*d<s7lGf97DD%pFNtvLl*xREucRMVrM{_c?~oYP*`xv$7Y$u0-Q`KR25n7dZ)Tq;B~P%9tfV%-_ZHP7FStflhc1>u5wy>z<*magE3sBWr$UxG67!~{`Bwzem1T+jnse)|Zx=-W_f4g{P(Bx6;s6?-u*
q_0a}L&I=jAxa831R7y6mWAYPJ8rrri;3`?%L-N$%un1Oe8Y;t6*gCKomYse*tI`ErqEy7=haQdGNnC@v*+vRV&wc)j9V=$Fo$LZ<pO7Tc*qh@iTD6UWap_IAY!QwrcY>cT|C{eSJhNGkRPaA4~pV>-}>G*szi%=ooD&sBGzD*U{Z#Uo}h6SbN<2vO!xvbl9^48Z&@skO3U(^seBdm#-v3<ZUehVL=!*kW}@Tzykh(e@LY}%9Y-n?GjB_zQ{JPA4qUyciQS6W$VhvPRdhpT&Z3y?5IPSyU@-(xPhsfd$<5BVMf}9aJQo+XS8IDgkP`YTyx$ydaC+Z8EF>kP19N@AOf%=6@Wv#|+qkHVOu^tmc{^*EUXNXKH7bvnU~TfEWbIY>vp2<<c-dIJ!WA7$-FfHmr1X<4N7qWe61Y0bOt&W<a91;)U-q>WjWf`f#(|<~cvHyP=zjMb-lE2LK?YQT^LoMOSSLmGYW{(IaD?aDt_8z(NM<mbnI(I}tXzYf=YW7{?;aMR)v7SXhW$52S--ohX}vF}1F6$}udntzz^Uz_&JaWBj6AR0y@~H1+(hg9G(6f6aj0*E-j*k(0Rx#sPC*tZzyr@zkHOKocT2MZ_VCw5R>GmQ@8!1$e0N~qLH2Vb_Heq**fl(GXgWTLpJg^A&rgNj=W@i+%@r0if|1#xW=hKrj_WL!d7IV}CaoQQ#%*!NhWM$O-J!Z-j0b#*5bUS%
AB>fY%oLwgH$6r>=U3fh$Z){T*E;5tZan8I``4Nin>9rDxu44x7S3#5-XZa7QHhQv61mNQqOw=DGSMaUS76V-%_7QKXv`poJ5+|#o0eK8W&s6KxNT+~Fdmq9%i}ll;y%biKsx}oPW5=rm3uyGT$y-ZdNte+vEv$yLr4c)!E|K0J2jATmTY1DaA^PZhPnA$fL#nJ^9<7pLVkm*>CKaZjcNMd7%m-#{nZwv;R4y!i2@L!$EknE9PQ#}bCrb7$h+A1np#8InV7<vG$i!Jrdui#lLr~X#%a9D-%kKyCRBg)KK{6_fT8w0Q(m;4L-)s+z#8=6FCb~QH>T<^{uCp49BPx~2@dD3@_tXKN+%98yihf85N1M$?>x5OugA}ggz8r7q15v<>mn1><libYX!W$65ETG)e}~-QJ>J?OG8`bN7S$S63Bx`qZ`OPbwX8_wl$xH=to0K$U<CH!_wv74d%I17FF2#zI8|4l)9AoFss5hesRnHaW~3}ps$(oZC$fdX_R+9HuUxbHr4J2@t%}$|puE(9Dy}SO&$4)bhZ>L0e<JW(@L@*F$qOLcIxgZ6R!`j1Vn?HorM7IY6Xpt;4>F-Yzr1?H=>h@?0tp@JIhhHrHqa3Hel`azysi6XIm0cvnG+c8JB<S=EKo@l>IMSo54)(Je*$`dfEimF#45A55iUt6WvJdT0~ozS7(ZR)jL8b4c&++>1%(9aU%uP&a5aQJ+`mA)
HLm4QV~q}qYzpqxJ|^T&Tf2Vd{225wmTp9-qykF$<9H;*gNdu;PVt_o7<2_{1Ox^RtVU@b7fFi%$thz?&QcT;$8Du=)~F2|-|AR_1(RbAGc?+LL=>B3%GEd<34u?XI<6Ahq0{)HLw~B|&sjrEfG$z*4TLy6!pvCE0-Rz`ac>KP!li7HYzZ%UZW-SuC>~3H+=Bp<gNmZ}EZmGL#)yW(RIn~z6PVM<y3U)&|Gu^a((-#TPHVHF$N74;W0U&eZ0Z>5(T7G0l~Uh%BZJ2Ps4Dl`L~#Vd$5OSDiq(%kP{V|6jybp&QtMc*lF~y=*3*Z2GcNp*k`E7P!j}dnDPk7&V22J@(rIGdkXMv#h%2iKIvt4=QeiAJWtnI^4KaZjI-)ANHB0LrH>?0=J>Vn*zeHoeX3X13UH-r+iLi2uEVV8=(LYWwNyUcVEh%wA>OD*W&r`C0!bz<V5G8tH{d?Wc12=~a^aIJog6sZB4p+E;nM!m23M7xTF{R*k+JQ`!Vk7L>lVGa*pz#l7s$F|5;#6ZRd1RL=txOHp9zT2{JHBu$D~u6~?VBSBsI+MNnGD@L{BK*67it=2FWQ8cPu}>34#Rk}rDJYjT|%pJemiaRxFN~}7*3mbk}~pw!v*Hxq7*%h?bWw3w~L;)<Z_=7_XCpw0s*0X=w_iC-*@s-EG<7F)kF*B?}x~$p~0RT$`bg*Sf!acF(Xjj@Mzn)je>JHt6yXyxEZ1P
?-O(p>Oh+}Q?Q65tF$y37g9!?+d$0@jZfUh_JV0XCKv>n`{7OqBgljEZuPtj&L9XAKa5AfEMjD?s}kBhDZesD%7T6iu2L3eaC@cp;z@yNF?I$|tC3CYS2JOz>ukF!T8-nS1F0@kw+m>dnhX3N%7itWC93E3mc>)qB;VK0D7NFG@;UAg>iTs3N;%7tO&aU-BMa8;$mQ_Cwn^6)>JPs8nW;8JV2VprE5Dp}i3QkzUL0A1JE;6?1-Rg(Q9rbK!yW~7<vMHV#!~b`oU)!K9;L(Iby_;Ll(=eWuuzJ%Y`2cY?0V942qnGNd8C(+4`v6L9i>`H4HtHf1Z+*!<146b!&kY8XiHiAjP^)ZXyhM%Ek3*Ln%ODWV{5?(Z~$_&h&KSH;z$%RoC1?11_>g=pHff)Q;*ERpJYS6thh?%`r^^2T1iXp2f#vc1m@X8@v3U+82EB9sKU0kpo`$wN396x1e3~EqEa>~^U-q%YLvJrP^2G)#o{G@gE^@;WOTLRf%C^n`UPJlEOWQLXagJIH~l<Vkm03uEiabOO<3;ffO-Vua}M;o2TRew+f0SBkZ*Da<-r(=@tkb7cYBWoctsdI@(~Z!|0F3WXyL~nWfcOhApt)4I*JWU%pNfs!GFS<y<z?~>vcp*=hYzlVD#9=Q%R9NK@cXy^&pnkJzgJ(IVY5%0~WK8$b=nvQieHPn6#G-G^)hVYe2XVdl}}j%XH0n2+0(WXQ?O6
c)W;k$k^LmH=;+p)tD}45N%o>x!{LAvtfZflOw9<M5Y6klPm@eO_ActSuQ6VZ5I=Z!v7?vs+@ixj5f2%FVv4BjYSD2g^H`lrDIJj(O$TPR-t;U!h4}3gm<z7X+Y4r6n%*IJH_U}mE-xT>$}hCyKEzpjj`shiDVexjoZ!opEVzI_x9}<#611xm=J%}jidC^m@So)5mW*M+0sbK3jX`Aji2{Wq~B^oiRgw_mnO1NnoXi1*y1{M)4Dyzgr4|-N&L+*1Wul#8+q+9PmnN)Lz~JFIq;m7_|X^e6_}9Yo$H#5CA#tJx=P5f#LWj!X>RV<mfDOjha#?x0i8uI;us-3w3r_szEwR&km%5R52KOBJf7RmNy?t7e=k(F3dK-UQBEuVzB>)@TRYDDRV|j%Q6BRd`Mw8Q6ZH>+VgglCP;D7%ca3ro(SKAWYCcSh^)=sH;o~!j?u#)wF$I|F-iJNi)~Ov3B~e-L&*ORA^<N&ZOzU`Tm=;!~2>y_44?`tisWxPn^r<h1_{g-q)vPkgBuq*gM>@Pn4xdkm7r}N~rP#Zw<t?Wc1i407lcDQt_pYp7k(U~X&Z8n|T`%D{49+cG+*cu}I!RN6)LS(@9`m+&ja}>V_w_}@-I(k9iej3mSDy(0fRYk%V;QK#fjt*#Qdc{TrBS{B@K~X0;z1~FxImw?z7YL7XDdOLME7*^wi79dWo536iKodV_%$Sds31brDsvG@H(Q_C
cxjaTudCMLH_+ti=_Os9+#!T=C_{PY?<W#OV_+f%)%u?CUzs<Rk=BSP`2od|r?JuH2l8ZRj1mA#u#KR4;o2JO>QiJH>{9a4t)a!@OaE?vC4m93=X@jHsnMDZ=>R|kn-Gy#v_n-t8<_td?OjtcNmu8!g~u1BWrS^mohUdENhqbxtvH~-P19JKLZ>CjCn|*j)vuz8IP`qraxzJ9ro8tr;M`B{0`!Bfl>c<6Bzj89RObjs*gpBd@tT7&8ZNr<ZU)#D{Va=!JJ(pPFQ8}cr56I69IM>Y*yb39{0OR503s3d?@j{0y?qBS`th(4c_;<M#7?!`0e@JBAM#1+)qN-OF}8PTA@W|%2A8lFv%d<%l~`k-jp3M&1*mq>wP=BK4N?~9#f)&&nZ8zqs-gaPs)Sb2T6T6VqI$LchfaDwxMkQLEOrXQ^)lrbae7h(!n9A+KjhvMXdManSksIC+=rftNF-PExBgB@AsA=LO*_qqKr8ur^?HYsQ`JR$5*uJR2eOQY{@K5^UtMKoAZbl&9fj+O`;zuN!H_V~R+AB`XLQ6Vmq7CY?-NkQ{(0^b0!T^=$|FsESEQl)r=`7%<Uqi`AC_TSLmky=tS@nhrX$GudH3#3-;agK3D}+ZyMWOHlgxX?-=~g)WV`e*JGMnC7K5W&!|S4ko?SB!b;5$AvT8_eTFK;DZvN8aZD)l0sg^{N#d(!t>Q-MwJ`BgOx_|7)z+gFjjK56D
!F=S|HXffHSEg%Q>{h%fCFY&C%*XStTWiDm9X5=vZfbmsNwiJmejX78v&7t8C@4?YQ%EZmmTmA=#`Asz=-S%`bLknufhP>s&z7KtYeAfkZ|L)zzx1f2d&SZez47()mWsm%NctpOxN01X;<jB6t`lJY^#N1AXC)a5&38A4Dzd)8$;4#iJUE;{((Mx+l>-Z4&K<c>q0?did~?Y`%90v*`^8KaNn}Cc{rJj?z*MKxXB(N7{^!I2D3db;>Jd0HJc|swZNlyagEb*z9%)1|(83npWQ)R#Zw?24SN@5}`XYG~OR4{(pO^7%=~O7fDW;#p9rF}fn=KOh-49jwuujbsL0()opu$mDBQB4^qsr5hUsa-=f7~yAcY+yjX5a2|f}Xzvu**^tX&6hE;sqA}ft)QNXaqZ<ia)ZjR;6k<+`Qg0+4ye$>=cqvxf*vy6IfM+)BK?^fvOvQEzYuow7qt(z{;GS89jQ^a!W3IcH%cRK_=*!Ftuz=i70Op6|M+&7a0DJv*U*G%rL|~mMsZ68ESS?;DC-xG%WqRJyHNUY6$LO8SExSlaq$fZdQB-6QZVal)Z(uLWTR(0S)RMSWcIE_#)P&tE)6O<B^~t{BRq(8~w1VEV3)v(=9JFH!S**lfGZ)krSNO0^K~tM(l(G`*RzRQ6o`z-$3f(U3LMHVISI}4VK2E-y#wxRekhf`%IJnMW#^C5_!5!ut=hl!|@M}i6(`nR2P7e
@V2;HdbiVh-$f$TZldq!oOYa>2DNjeyg=C+EMaO_!{W=x3eQmk)aTb<|4-stAN=q!0T-#S)Jo)w@NgVtK3e)DYCL9ayu|^+VaN~L=DHQsrdhvH7t(gv!$H4Z8ts5!E&?o4vPq>BXv>1RM#n9mS5c7Js2aH`e>ksN9;ETzeR5jqx-H5hB1^>nKFYS(sBMDx+>^eJ_oE}XZ;*a)OAx0Snu6%cOH}V^JjtF1ZU<RI3r|NEILn7EU;xo5lF{#K*i0Rwg>!ZA0YLSfUT?x^xZnC;<^NGY1qA8FO{^QneT*$QmxK^xFY5D_@IiAfVF4F>Stu8PQEy&PymvZ%GWpzZjsp73YfiC4U`A+@$7C8~sYFDIgYc$aFF}-}48c;~Q_V}j<RvDuEuPvb8^ftXK|&~Y0hCxYYHV|gDl&eRG&>RwpE`Le&?BVLdyp_At&G?N08F`>ndPBFj1iYyS#qo;X6%9ip6h+aszMr4c8zWQf{lId)B$L$j*ICRMNlT}SZ@Kg?fpKY=ZKf&2@Jp#>8}<gZ?UFPX!nC#(Z{B5EuFhT?4EqF+{*j|Q!q}9q7Pzogg6mjq#zva2S)j%houj4Ej-+Z%(k7V+SJk_gxyLxyJrQ5vwDZ=u0Sh7ICx(hCeHfZkw{w8-HSNQItyUl#ARGB=04RrV08~Bh^Aa)CEzuy5O}lMKv2A`jKT}ESe3c)b!Ve;tY|WGm$<=gzV5f+6+$OWoa~_F
35GfmigF!ojJH_dGaSyi{<b8Ah?2A8iw{uZJ>R_dnG&1Y8j_iXON>ig9O0gD?Eft`1ACFBLf^|vXL59g%n;$Um6||>4UDGbtrB<8DW(ZncL+Y>Y%YMTYusCk;cGjux-80MDZK*&{_7viUyeB8?q96Ul-fj9H~_+4B@#j%zBSFOO`(TvCv*<i9myT$I8hh5+mPP`GSEkEHNA4?mHo*I=}#Q0RPX~Wc0NqjnH-Cyy2O<(OI0v=J)B?$;!nN?Xqc3VB@Xc#8R91S)#GobJ~+92G(pT`iO!S8^P~y(i7aRoJ{{rrJxaSKjkMLGy@ReUXKz(!Dd2K8hgt9c=KU63FfsSPmQ+!q8)r=ly!m11$4F3%f((RKAPh;Bj=f@BR^c;#6x3K=8&hSLaQ?fC)!Sf6!1ghK)b3zGNj&Jw5QO~bRAXZxHm)lvqAFCz999x6!EEkP8Yy$zsGDU*lyNqXbIF$>063iep>x5H)Hvp`QwCpXVI{{(WE@neY@V{<gWrpjsB{N!TAQRuuvbWi>=D9a+c+%f<5e!ZVs<^RSlQ5+{v#Ou+N+HBKV)L1`Z8UrSp{kO&+tRQp8NJ`bC5Sy7#B@DzsVtjJ)8y4f#nXPfR<$aQrxfW^9zJCDBF&8mDGF4PoHk7wh42w4WCc=7wVOP8)}P#JiG6?JM8x>CsW0dz(^e2GlMmEyjx9qWrgn<d4;H-A4DSCx|=@`2UwLm+Yt_P;jFs%
agzjIE8UzEE~M3x;j=*ihqVG(KFmBp1vNNRbt$1ZK$TRmQ&puhGNO16HI5dUBMPH6I4G6Hq2|5+H207dwZL3Z$!D_D3(Jc!BziH@o__7H3{trD1pPONk7P{&ZC3-u7f8ZByT>^Etm~p2nQdAa41kynGV5JNU@e@jK8sW36>t|mQTH8tX$5@4vR#~xJ?qtuA@Vzm($kLKz3C8fU%%zKc<$`Y@RzmjY4CKV4weX0rVIHZ!|Uins9xS9v7g(XOX@(1%cp}NqS!e8>27`gdZq7x>8{8gI@nn)vZ-D&aW(5noox}zFdr1N$6zJ)_iU3tH!vqqA59U&-`Kbl;AcWNOU~;80YHx!{lz<lHRy$YFMuPuTM&ZCQ@0TL9>e%-Ihrmp<lG06+aUOxV6r5}5ehxmE9P+zsL~Y}jOX?R>22=^^0@;(r&!1A%HCSt{<a7CbfgyL&xc3v>Pe-7>0_Ii*K)+BWkz@BUon~&y&IBqu&FZ~KWKbsC%@7$RLBI3hCbsl@s<yVEw;TH`k?ZV{%+yk-Y9BtB<?dy?{I>Lz<IDhnCr^&vFxCuq;t->oNmT1T7<u=v3CC|?hEsSGlMv_G_yTq3@s|iTS^xB*G^Ymgw>m#(Vd%J$*}d>VSMsB=b9LFaU&?rohxS#rb=B!To7*}Zo(`EwkOJO>*|jQ7d@Vy&?{>PNDTPs7?}yRcKNlq8y-24)Qp3v(^sN*FEjmSwC3(u*l6!^
G|tr+h#ZV#t#hq<0m!(?_xh8UJdba5KeqEJ$X()?28m9j<tR$jgiIJ<-k*iqmgoqqc)d7h@lH-yay|ty{Bx0BcLgewCKxAjqW{`mY9+90PKT3=Au%rV?M|mP;Yy588|V{G!E&;BEL$NAE>cJW_hO22-qJ;I-Lv)Xd@dgLN_JDP%U_)RsksbO;=MX^%@3fg-G30%w#m;`xuI3%1^hEJy&!7DY#u8(9155g6l`%C8erEvXC;tcS0oQv;;hwLm2y?X2kA<pA?83w2iddBy|6C1a?OJUY0DUI@a>$Q%YU_s*ixD`0&a3_t|nTU3EJH3Ir>rvzpij1QivB5$frBBjAg-Lo571Q)UG?{y9LmJ{vV@j3%&#YpTG?-C83Ra3Udmu+b&0%e9sl_FLNnmXubfsmw%{Is65CbHJ%DKb5pFZJ##CB{w}Ij)-|o_FW-2=mZUZ~P&5WToi8bv=(PuKLb7&KU<NG1Jkur4_Ku259iB1mp<dIZk5riaT=s65*vdX;TW4)na*TSru;^RR3l<u2Xo)#(uM!<kx(&K}U>w6Zt@qI(0+W-KH8}f9QK1UkRkC(T5STk0lCc@S6$t^5T<i*@QjG9({KiU=webP1uPRz>RK=K%fTBZ*%i|#cBj{wHBmZF*Km12?Iix*6(R=m1MUffX%`)XTKyK8v&7kQ@mFfTFi9UsfO5WBl$Ao*FT%w1iKQgVixj(X+Rq+D)v7EFC{YhJ<
83aW%ye67hxV$xI2aCn2QBc`bTEffMH6@3oweh~FvQ~uP4uWK4tg8p~&|2)qDgmK|-Zv!r$nvp)_SKo46Wi44mx;qRSAd2#)O^CKXfFKPyTr8yS`tnGo5!@$J;zL2tk&3#ze6eJF}NKMqgHn1dNoTGl9frIZ0B~v0X_#&<K&FFPh|u(7d=|!&u8_e>Z%?ouI>p*jc1iO8djb9SFHB$471qGlSG6{7Mn1lIs~R-<F$;5)p2(x0XEp7@?Lq-k0r}+wCrH#6ambqIzV-$Tl#`ysWs=_YJn3(@BRRkOWcWNKawDU&SmbR<B(3*ghuUv+wo2htTxU%pk*$I=bG@GXHvW@&$`5I9g1(0dJ>U5EEpxQ{@;EryK)Z<vsa4<5aaK9P$*bqHr&_low`g!@<JbuJx3g$sv-mRhYmld&YnQLbdm^Do#|!UaQz`vpUZqGwK6}JRHiut6!~NBK}w9`SiiUow+1G^V@GX!El|1!s|a_sCO8cMJzgzu#&HyRaPqa|-QjssH*UqYKJCSyixheXR*0^n(kpNVNkkNS41I0mcENdl*AwXxyjOCaWW6s7)1QcxYjv{L*EM?HtexghYN7E}a0NJYZ!Qz)U~B~%#nh#9EtCyp8jIGH_MKxj^F)4I9FRhV!cG%K);x0cm+!T)m6_jXSUoFNgq)((pL2v~Olf1N$qpsKkTwu5JYv;ED(X{{r*&jMnv6|GbF~Zt*kxH2vtegv
AmGNOTZlp26kL(toiQ+QF0y&V*zu-aKGp)B0>;t?2sym<DT-@RGpP#N=B6C)k0cxLOprN4_)1gZ+Z^6r=yB{(;F8{cF2@^TS-!z-r%BiV2Nho3IXvQ8SBAyky>bGj-<KM<{wLP=aH?NBwWG$BEQ2Z{GLv?7YBrO?zy(<{{<E&}lG35|)h@ejB(4$Ty!#EhylRpC-9l&S)Z?&6FufTSsiGu=nhY}<HB0)0yL(f{OhItV5(F%PZ$mAYwkX`iSFXNV)>Zr6dJR-i5h?>~OY7xyZL}ir>uJo3BnhEj*SOv-3xB&=ZAEHvfc!Fv{?b-$suf$5E7Ps9PRFeGE-*C!U*yD=ZFfyA2Bm>eg80#ubb4t_0l#)|AoRnvx#xCKDLHzD(mXj#B~wFdv!qoP$X3On9RFy^MGlyZy}cuVuFAmZMyiux{6!_mV`?1m9fyF1zyg!0u%HeFUb@aoYK9x<2F6P%)8Y7JVjO}8$g`MVA(Fftsx5G9!OYp-OcdW{%HyZARmRX^NNbQLZ(Mi_fy@;D7?6ztqlBo4aVVpuqSE#y)8uo+s;Jv<RZ#wx8ebKtY$_;hNA1kM<tI7$xBHdl{yN}exCe`k!X*Di{wb%o4^_3Z1EHD*PqOT`uI0UrkQVffI+;QD9-UQ#3*J0nwn!EU<_O{l?-Aw!$JOR*01*Pa1Fxh!OmWFn4Q%CzQ)Q%vfvJ$H6&rD^hbbKv0F&L)5_4;Z^km@C
3<ntaCOK6}>wI?lX1mxB8X9aDt&+VK<il>>%A6OZt7bm<uu^xE5?~v6(&8Ti&`Z>i8=B{Mpfq@_rQveBmZ2(@FLYI@F^kOxinGyF!m_E8Wa9oFr@lf`v_@V+VzqopV?bIxbO4w1#@c9oUn7Jm&JgArrylaVVuY=y8Q7AsbYyb4EUkgSN%-Sjp`mezT$#U>$2COCI+D?B&-;ZYK*6|DX%5kukV^5QpYWc*M7@sBY&q|XAO$ltZEHVySY?+VOuHH<{$&)hz`*}GwIUg@vt3#0SJD?k$E1Nr_$5|R!5R?PiGzM`Tb7d=uGFmHLdn-@S<>C1w2*Tw{~yU?jOm$|gI9#@<c%Legxhl|c!LJ&*m6Ns=C!?vz;^7DHiN$Y(CX1sF>kP+3r5fni*E{XeS5|T36H*xVN5mFK#=L`dKQ&U%<)n~VTTZ?X*JyMJ@~RaChUJat>4g?WxQ&<jMt>2yZx)${G$y}x7Q=uGh_)I4>OVA1m->ksoz=3&G~+^BNvE#Z?Xh4k`Nb}))|95VTO#8owOcc12r4;TCT#(2<tY6+5b6#)ab5IIe7lZpp|TNg*rYy91*O<l!NDX*mT6<o&*ixTUT{-ZKMV4C3ynYK6xOP3ktkc6A$l261J;?;-=S!Zv>@mgYV#m_@1x)CzrW%K}<8xB;CP1_~WKHUcg_YdV8O&f>CkGu#8aPYp&pugW)hI{}B<xwR-T?MgV7_JtX}~sftkQ
0qAkaVIZM8v|ArMEGw`v%^%t7<ce`4;=nyHKdtI2qa^KL9J4GRwWrjfln(O_o{ADt7?n++F!r;acVq1gC1d^70kmajE96`soT_X@rNaGes)ZtYj{C8jPM-`q5^;EiNEx4^MmAaPDu!;%<AIX*0b$(?_@~&C)WbcM&~Ezif3#$&%L(2T7Z8=TnX(TL_=XozBi1PFeM<d;pU$8*f<XghMe+CvW6uMx{x`YG7?AggKqL?}fT~L{Ub8#Dy8S4?d1W0XPK~z_n~Rd47$6X7yZlX+5(aE-2wYB5(q+@+eoi)KU!|UUJ>A=%gH;^6?b7t+%{dA}ZR+=z{QK5^U0hMdBL#Om`EDBP2X0{Z^Gz>iM(wZahaf&Fq*VMH0K8*<_Lm|MxEF201V%&o#|W1xd*%cNA-y~~ai4@ylga)+B#3Ec_CHey+y`*&<Li?>!SC?ef{M|Bt39>;HNvHC2JnV+waXRc-zQ1}{X%?gaj>bM(gRY9`Dur0P7obu%IBI!y}H<FMG~I<zX2n)OB(ZRBZvoiF`MzKg;F;2$dEHz@667q+^iIYF{5@%Vwy=~hO4B^83$|_GnZzhtn$^qTrjshKFwfE-z<MPT$(`O&Qq&ioBsnvCqGb%-V&cu-`Q*^B5RJ4gqFJcYkh%?G_i(gINJ85kT)%%n9)-J@M42Nza2NjW7Ua2e$bLBY@DQ$q|nBN5N4q~Zu121d08c2!)3ycve=jrm?S#`
sN2mco1)?P-mp9?i8;0-%g=j;Jl9<8d4<C~NK<<v_6}*HpM-omcY%SVTdwAPJbzV4R4XgVjozFn{KN=WO}R~!_`^tak}yzC+u!$>CqeDF(J7xgE5=^UgiDn#Gic5p7XO+jsgJ}~+_Xh&GP8yc7mNo+W3~KD!l$tVSYUkD&}|^m@y3>S_<ic3Rhn<Oj`jS@(U@eQ2C<w1RAIFaoyVZEhcJSdU?@DG6zk=PBc&@McH&5^3>E)BBUmE$Cwl9|Qa{*GFN#7iy4{NlZe9PZ47Bs&g3p$ndx<M?8;^eLLN&+D|8k#WC>}0raMCz}heO5uH!2{npM#?!MX8S6v}>89e+*NvTe1i|;tT6H>P9PEX1shE5+Q}}kdh37tz6v#YL<U|!-74`$=|REuwuuPqIT$s)JLY5-=CN$U+;8@dCBvkpsi83Hw}G$7sW`xmD28S^tN+qe~35B06M8#!E)<$Q9pexePY#eWpnjz8Lp|H<YAf-@1eXO{hkSng5(!?%8A<FWT1EAL%5Ov4Y;eK2B^$3sXs2%IU)sEor|<V;;Yt8oQeL}+)|A(ILn$e%u}BxpuT{KIaB1oV2LnZLga|%QH(y8=~wVuy~v`n<`E`8@7N<7ZG1=N3Oe~u0Q=#(2Z5EnA1o;gJOk=Iv}busR_-tf3cwhE1gUblO4U5s=TqZ$z5ZxYbbSC>T`q21wvKAC(|5rr6x@pF6{@Vt(6TSItpF#?&o*^M
_gwzp0_Pe3tMbH3F8m~D)!5N2uJ;J>mlWExVA}GJLKSa(g2;<5g?O$=qjBv_vn~Hs(d$|5wmvVXh>8l@^&<+ad~6pEiBg^)qWUx6a{p)i{dv^QQC5J+b*;(50xpbl#cjyrcm#ReYZ;a)>@#wPx=H=L!l&a@A>pNmC13OKj#z;<LKn9}VVB+ab9$$$MIKnI@Mx?q<+b9F&pgBrrG(3LZCviADd+D>P1+gY8_#Kd&WryfRZ)?l0$AxkRKU3u!(3g>us(sx-+^y!#kSqaA)6CYm*Du0PJPU7x+j4T>=4eq>2qEkNI$W?nisQWn>Rf0%t`>ykfuox{x!ax)_>oW;gix#-zI`Y*!kLvkcqB|f9FUxROT@88(>nJpXDa*pT>i0OsVWW=8v&U)mz7{Z$b%L0)!-nk}KM0F4RR}{7ziG%A5NpdvMmYU{ecx;UW-C+>=^WU&J$w(1TG-SjkDfGWaEiQ7;a99!`f-&Sx!iRg3u?`;t6`5UR!(1+;@Yr%El)niQXTm$cw!C<;*TC$Wd<{8@D2x~3(g(J+kC)!1kIxlXwtPIW>dF_M_o!u26F_d5R~*#x@VU<D{Nes(<8XvP?}q%}{%NvzsmLJE1c_vfOiwyhv(vH`>u1j{j(FE!j}1;@m+l?b|*Fn{oBNd{E&moq>-MhGnj-1Y$V)}gXP*9Mr~W$ai9ji)P@MUI$H7VSyj)3%<uI*;xsNs1{8&^3`XWYRj-
<C1_jhd?^1Wu<C6yw+zMD+$kLpspA+QOh<)qw$j~=)bD~iyKq3nGy2mlAMY{Zc~4ZRhXAGu>sr&uA+IVK3<9U*is^=AIA3B_Rr*Q8lYi=<E?T<hbYkHMaZE|5u<=F;2v9od`C#$WW1W8Bkv{5l6v)QZusibR-2f7NbrkW@(cs}%K+bzI^KDvIzmJR$Ss24agM|ud61XSEP_`rYumWX6_l8S7mg%qEa^;glrB3L2M)|j3GD{Ta74G$AH<?6lo>(0%v`Yk7nsLDNAYSYg>()ngzCm-iV*!Gi|S+pr(arRs(M<|1%0gUz-|$e%lVjSp2tJx8Gm10<Q@&WJ8pk^?XM1O`363urI8U#N;xF2Z;`zg7#^d%QYCg3n}NVG(05fN%R-5B6X}OtL4b8n&X5!9iW|v!^+*gr&L4#@y8DkZ$$vPJ2Mh%nw`4LveQUc#pJ-?HTSN3f@t{T~;xyYFvq;JAmq=IX987K2wuY+SljGwJHHs2%0v6la%2nC?H@FVC%ae}*MUSw9tvK*9h&p<yC~%HW?#gB-O|FEz{FAS&a`>%>hT?|BkBnT;*Av_9efcZ@@w^Q_=fgL2dVWZIy?j8)FA={k9(7-i^on?mbs2W;Tgo{IkaMT2r*L`<lb80zI@_r`kk5L3xElhu#aQK2E!RoTVW?;6euuqDLOe+)ZOIy-s2m)v?ka?5$^J@0=nnqfNt4yNa`P>T?$f@)1r$KV8f(=b
<JA!ALnkTAN(lwT|8}=va{sU5xJC7W<J(93@xU^nY8W<LlkqNsLT#T@nKn0@>Qu)kx=sTc-6S}ma?fL1*q&?S3CG&X>Lerm&8AV#9E!InBzJszxHMwc0wc!?;u=#E;u&7#n#y|={<<Mff>hagpSLiWfK!S@$gS~CN2Zj9*x?-`9hH}j^ni`(sE&(~CCKVPIop1uuxgDUAb66kmP)AY#L%87HbSkO#elwMkpCSP+4#?(!G{zH+D%d{?zK7`eDpCn1l$hfXWAfijdNN791gw|zvq(Zx@eaI7_j!P*S|v0MH9=0JPCHjWp(rs8{lbnRpl6asg`@Ljch|tx%@^4J!HThUGX|q!eNXPpB`2;oO3A_G2nH1Gv_Mjtk~_`<Ulp(YeYIQGD`kH?`s65ZY3FR<9=K3dxWCPf;q|N1oJHu+|HpU2aLEQ(4Dwt*U@}uSe(5E#J!gw=m1Zsq)C=y%aG9T?!cGZhQc={mAlEsqGfoWTSNyI+-g>2!pb-Ka(&dLq8^09XgP|G<b3?PZij6xYaY{N*oj4-H@>T;k#--}74#Td>eYF+1{`{DyZ_v9h)s~hVR;{AJ6ZN<(f_u7pCsCA!pK(JfeA|pjPskQi6*|(%5nn+K`ot@FDK#Kk1paQh4oUtQX)bJED1R1yt<7G5oTQ}uO05aboN=Jcpl}-^5;6}dhI2$L4G7~E<ecqJHIIM!mPAcHkYrZbBen|jzb5zB4@sJ
@r*D7gkI6(b9KjKVeNAywC9=~QOPqY2MD*-OC?mUjL3dtkR)HQCD+AK`p&{^qIheQ0TL^_Cj_-0W|r%<x8GbWEbA)Im_e!*ZqGhc!S`Gt08bpaB%(d@OdIz#3(=U<*)ZB{L8zXENN~zq=@;URJvr@2tn@R-Flmm(O&~4>*O0=V3uN{+mU@Jr;6{9P^HavJplQUiVd`*7{~f0aZ6J+>l=iobpIFJ*ivXO0x4v%t<boTb$aX93B)>*!^Mt$Acybq#RzEd5ZYu8bLz{1>!H{8fpLAvI2WTxRe&ULDGX0f1n}e1z7iIwl+i6>BBUfz_S|JeTQJ2Qg#T>miNj&hd^Q#ch3mIxVAMBIa-i!h!6PuG;gu$3TfA_&j7e*-LdT!=KW`h->UxR8Da{XvYM0Q`vQ-`fK%1yVSlX#UejU-1vvD8%34MGnBov2ZT^F1aVrpi@G6NqR%EnjF3J$O?yHxuN^sJWwSS0}G{#LY~t{}G#Li#?*D@gH30MY6rm7>b5~&6;YtrCVu-BpcZ?$ie|kPmupGsdX!M1OgR;4Q@94XZ<T;g&ju4GVqzRqmd3+HE5^#!L+c#<fi8aKg$F+<!013E%rr--$OsX2AaIn*OOl&y=3ceG8yj5RHAnn*gglYIB`Bk;(Wkb)jYad4bq>WXbB-&v#f_CSUf4<hQSqb(Odl>p65pmKflvSDVp-Ju+8^!O9eqPxm&mqaWbw}Du}A(6di%v
KqzA|Rn;CYpcCt$2R{)L-rdZj>#>uFsp?RQrrdqopOB4YBQDb|#P&M?^MB}EW|Q7(J)mrNbV8}qff6_-FqJr}#WF$9-9udP1VC7(D=WY_+$~x?4I0TC1zGCOpwXiqX*L6a#^<x*zc%yQRj8;)BosH$*U+}`8(X?fgZYincE9~CJi)@DTpc8>)iI;@NVa!BP|Wlnz=4xyl2E+ngEkrkp2Ljd4T?siIcn9WTfpn6)D+A7{ocw@v)1;9ytyVGJ33{YV?5C0nM_+Yf;RTU%6U2S+^2gmW;s9}SnP#^9}9q5e+m<ay8i7wgPLjJxF`jQ=8Pkcnq`E+)U$is$JGvEM<u7m{S=9tm~7;It6r#N{BM>A69*S#*1eJB6w-cpb1VLC9}>K;jDZ$HUd^K(^0Xoi1-3{gZj#0s#Z7gBPl%?zbw&&uyW(+w0wXS`A!M+<5BuE=VBHs7tuWYs63^tp{G{s9NteJSYQ+JJXgQ{i;^0~xo~_InFPBs>Ak@5+g&_uhHmVVZD~b0)Jn63<ImDky-W7adXDL7r9$f5%#6LHGKeflm{>;?-;$ql#N6KS|e%Ye{^i%uah@Tb%mPPT&tu22RR7!8T+i83J+WT485q<%aM?#c~?CO2MV?u7fO!k5xM7H5DP)OLz7-BLRl{3@Wc4%@@U!JuA>oKvQO+?t7uUYc5IZxV#znfG<;ZPMQmBxX9%yPd5{swZz-9h^Q*`y?(;DdR!
2=9Lq*@1=|P3m1CWOl2BCFV@2M!x;^B*Lm<zFSFKM3d;o2|)U!Yhs>zA}km1ex&uJ@gKR!$Tt9DJyV)bHj-H(cp}NYTeYuV*WhvZXucy%Tw#mzfv4rm<BXM87X9z1MYq@{L%=1040SS-u1ZlFtq%ZpfESlqAn^V0XT62#Gpsr6@F~?mvuXtb>;-@h-Ie=KRVKI+!WO|s?Cf5=)&uL{rIG%3=%gK`u?PaRL`f(M>f(qZUf9c>CT-fT0Kr*qxx6h1UZ@%;TmiBDcmI47XpJrL2v*Q$d@kR*;P%H2@#JBc&0Mk8wV$*Rfd?(|Vr^gB<b~eyNBGc3S?cN(4Enmuf~4NGhCx<-V6xEi^%I1_`sF@7MG~vB$hATLR1mAN`p24N%@mZuGZeJ{XhEebt^*nkxfDa%w$A6Ka89dq_7N{4$;1T98|Ei2;QYNKsuB;f>kGApuHZIjDFF%nDAX&1zB_{myD#q9hMdlg)mt%Au-fw90!ScmAkzCYL>>XkO$vK#UHwY^;TVXHw`)6K-(_;bYt4Y2#9aFE4`UaVUpTRmGh1_QpUy|lN(ME>9^PyJxpv3ND_-_mCt>Jp==jnS5CG}s;S|G8v>x-`t1T>ES$&HEH<=VEq}4GndDwQeiF(~9oMmR!f2?$l4-as^{~W%_BV>X4Lh&$R68;`Vj6fCkv43`H*ahoI@?sr~n6RiKs}I6q>-t%R(~aWRz0sq`VKtb5H4IAF
BxH_w7)*Z>c>_KJ-7<vlZV55fdM0fL=;Nq!a>lhPH5Ldy0h#KP@p89FXOoJ?Ux+aSMBrZJsOz)}C{W*;1}da1{FMca6>qQh6!B7mLh&6@!ZU@AC_D1t;wsc^qu{>=AYqXRW)*@noM07I`UE?PJn)AUwWf%VHOg?i*_=0Lkl7WgZ_zahfYM+N^jU*vdggI&K^MeEUxw;dV$&N{eUxn{GqhA<eR2T0CG=xdW-$uZbx%ztztfV*871O;=e(+7ytZ9Y(gb;@X=f?(et0R+Ohwby8?XJGe^+tB#(Bw|gYnWPG_~7b5UqF{BoS9uJT(xpjuj?`=@zx$Qj>d~n!QxU3vIp3Ml7kSQTA^%u*g$YqDCrj@xo-acif$j6?h08e9v_NynibTa|fkB(#!$4&3$*e|Dz{LTk{WMT4aWy1|??N(Tc4Jq+fh@fU=PDBk<Oqe!TF=3b<dh0^`Gv8AeXIlcLXg+5ya?(WPYB>UH4EBZIq$)sbiW>r1Vkpr2Ij-at{Q$Z)`R;;4t7cwMK-FUEPYyJ)^-n>ETRH<W&VLHsz#*IuoGG2AHk*lN33(S@@1x3N30xAqPMgu<*;rr<)pMR&!=T&gA?UechB(0b_~pN@+g%j`D*0ZAPNOpBzO$?G0?(q&S0jZRHef+N}(<gP`P@^_5!FmH&2h%w9?Mk~Z0mpyq}+^o`LVQ{C14a~+sV?3Mi-()U-$w{e>Laz}GCL{cFeH8;7
K`m=twW?kcDmg+T_YYJ2?WD-jM%k38Q?X2`Vcu8)UN%Lzi`p_#$Yr^<XW<u^XPXYJP0q{+EOBLqTd%<e1YWewqv07^^Wh>MLE7K-7CacAbjrL1nKOIc6%W(=D)mWJ1Hp3U0MwZqJZ7O?v?DcWTqm@dcl^@)5@~aC>^6>58glpb`s)_}o|HBM1THZYod2qyO9+zk*?>1Gm5e$qoU|zD;>`}Vbc`{|z~jHpo+Y)l5m@zi@Wel(>u$$ho3hSM``4l}j(lxNgE<gVGt50Xe6|~-2(|`Y=`seQ2vl9ti5NOl&=${R!XTSe8L}D6;$MdbGijWeT*Ag(sO77ZDj1GL8VrC3o=UwOo5hOtw|fc-r-Y50(<ven#@ulQVE_J!%EbtpQ2pCq*xQ8qpOV}f&051Anb9LkL|*^B9iaI`m|udXkl#$z;b>d(?!>4OL9f@Db3|Zv)ZS69c9q{7ht=J7*du{6)n%fX@1C)^TeV7a(;l1jsM4+3qH96pUPwTmspm@WuqeQ?NWG<aQ9(s!AR;>3RKUqQXqE&<g2h02Z@^Sj$hvTNK@j=u#y~rB2arDLj-)_(^ILr(lJebM_~p@Cq&Z@b;1UB@&n&6KX~@-L8Sw{QB0&HoG;DKYx&qeZylp{<bp9Px#&lk_wTiQayFqGdr8Sf2<(+$e-m61ba(xvs$2ozpuHb$0eMb{EZ{3@|4GXGNXKQRnseB`~-!7xNsjDr%A_#h(
rYb}}k44aQ4MgO--R1loPFg`4zyENqV<-%Q&{k<p)ewt3nghAH{KXR@%^WjZWIAMS1w+O?BAa8n#1(O8-_DpgOzz$mB`5MxS+3-TS-Tyf%JDtmbdL<~{Ye-xl_n?exau^@dXb#ZrdJ*dMlC9vrq$mKM|Yb1N^}Th9LD12v2mx6gAC*%NKi)<?p4|)dKyq=IiVeD_gLWP>tB~&$z4}@9Q*{K$P?1s0vl&kj0<v2nPrm}-jmxH)D9YsKk%3VPZ;M}b?jYrAbw!}8FvRTYXxgN_1m2U!Yk2Wv_&h|3$jd~3(GkX0lWO53lHXRb`X0|4V1gk>7#|HHRw+^aML$*U@TX@t_!dqd!#7*)PcYiq$f=tH>H)dQ6_6?@^uTi+kLAxn?juy$XdzyA4H>*7#w&zIA3TFe3L6nsz-JWJVq#5)mF0HTRUdFW^r;zj#g`GfwA)d3n0T$Jf_IR_t>#jlxal;@d|rId;peLAajs#I{#$7`{xby9AvgucPV%AK_ePmpvGG_TJ(rCj~7YhF$bye#kd>Pq-`-Y`l)d<Ya~pSe?epCGPv9VfjNgZEd2|v3(h0rIp+=1>;&P1WF0$AZ(_G(gqCk$(vq4C#8_Ga5EeOaG-fKi2s*Zt^c?L)8_rsapicdx-aEw+C45OL*q+s~%wz=D+gpI@Bzgc6VCDRj3|c}p%J}UHN^39G679#IVAcH8T=`YIRJSZQ=A}MMVJCABzMU<A
Sd_ui^`QzwD5G2wRpxiD`5wkdrE_taw1&Qq_ROZ*5gzuTEsKrA%13OZlJ(L+D}Lj3lW-{IJb!z80kc92j<<RuoHxiUbGv#3KHD`{+Ov1WnT>&MTy+zbC#l9fd#HLKegIB<=Eid9vJv>0{m>XXCPTYWB)S|uVB!mT<CBrzzqL?cPRTJc#+tWF)iupp<Ssvh5}HRZOG9>&`vbHS2~2w@zHoQ*(J?}2l5PT-2r@%L`Jp)E*ExD+B5YjIz^?wx-F1)nd^t6IvS;d^^~E)A10v)Sgtm(ZjfN6xGD(nEQ)#UBobQh>Vb8{(@NQW5OKl9GK*0D63(+oN#$#*Ybq*ov`Sc4*dg!ngwnOaz-#B%{x6{Gz2Famg)@m;`rM?LQuNu0rkfYQugQA%ZLI@yO{%qJ2iNjMdsolN~z(h%Cnp@OigPRp*7Q;g<p^qmR0iI_^;&_UDT}%|_dk{*KI1V7cs0Mp=nHKxbmYYr1{HT)_>_9-_b0Fx<{!8BL8TBEPxIxs^ct_{A8R7w0p2|@pM0R^|cX+#^9(4mXdD#)w>g)|H{SicsEhM(i;E&@6uo-oUWYS|x5Vm#TfkmtxZ!@jjAx%Q$_9z~Q{?uckKlRTVH5Ag7o&FWWjU>x%$-&Id{iOYRR*^Vsl>&V2?cmmI{_UAc{a6ovlvmPL?#T8pY=IjiUyMtSqX+0NhHb`Ku*u^CDb(NH_CAOLm^Q3m(%^Ul&=c{cpfJ1?
cM;?NSCEvr4GVez+keR=cIWN`lln)9u=+(zeZOh6enOW<f!5kGFv?TVFH^hcCOVCot9OEBY|Lg;yqjzkuH++Hu`)g;Lel(^gCjv4X9fHo&}TzVmFs(LB(AP{riYCDhN@uco#<OQc@7(rNflEa^1YtE*5phYvHDUWEV<Rf-s~b0iD@e3-D&#j<`@0fZa6W;M45WJ?V4Q{X?vuepKtJSO74Y-UM|Ku^4;cnf+r_>q$f5N{_Vm<w5(nY;swYt0df-{KT_!Kc|Eny+uz7RoC#b+ND~!;h;l7F*|VZgz&fcGWkom4WHBN1K5k(;0z79%lSg6Vy2@?M1nw&_;{gjb%+G{r$O2U8_b$P@P*P4eFGuwj5upw|N*R~Wlhv!Am~H)vGi~V$7}OURDD;b`9`VrDM2ypWd*f%-@es`KHh`VSYkbVvHY!;IZ$j$^lB!+tjJBkX4QOqA4EWLpeX2{GOoiaI>4zFW=DqNdj}6nHkvGAGZxH8S$Ga+S3oW1k6!D~C6$M<2*S7TI`$`sji)UR2IZzZza9!d$kPPTqy7l5l!xQEjXmJ<p<Fh;G9C8JCJCnMHbP5v|<6Bh>1t$*IBzJgjjKgK+UXPaVED-DWZ2{p7bRno+d>ep}Tu1BDJ%N6FY{0l!)gQq2<wWi8zLOX@&Qr|jf^I!NN?9#!O@Z%j4A*KZ(YH>35kt{H#P(s%{62l+vDDF79|-h=`)W^6^tXMXH56LY
Q}>ri1Sr&)f8U;dT`HS@-EH0FHBXCh#%#7VeKR{P-LCi=YIO1!8edvP28$&*G{@vNU;XS=rF`3f#8!2)H_V9)8aovKIweozWEb_suc52tb7?u=<@z$++lmh%z!Xs*-}EwSymfMU7jtrf^n-&f9muR9<<ymt6p0P7hB*dJ(-bXgZM_2yb*1YtDvTvI=svRGzPrIRm__?TaT9nsO`5!b|J3C*15UvA{ND8SxM)Hj3*(n!Vv;;DUbqcibUa}AhKBMr{pOlXETcW8=#ML@ni24}(wrwd%SXid42}CFsBKs0{Nd%m{bd*?Bqu8>_td1wBJpU02(1b}ysR5LPOge)NL6FxQ%50_=(Qt`irgyZUB-t9y3oOITtx-BOkP7~l$E+W>GzO2CUX`N`!?)(2OjQY`>^EWzjqi|nwd48#anyojTCa_^!?aCv+(?1u@-MVe=Sx(g>2ZTsfFW<QG;A&rCwIzY>Q#A26gq|F@V4y>&=Tl{>_VCBFpO<_*^zlDDHZyRLAP0luEiGfhPCF47cA?{Ot}-MK(cC`+WQXMLi7q$+9tvAaagB?_en^E(pW^=Be6Jfucn>0VF=JNbs)*rKPB<FF1XZxI3Ct40w}<(!)JbQ&_80N%knhEFB!Dq>7Pbf%p1C*-(suL<>NLu3hO>m@A~J*k&HGGXNF(B34PtcySgGmFahu3_#g}fWfhhh`EtIu!IQ_Vn+y2Q~vUhC{NP^TT0AV
&oPn&k4DmklEP20i<T{wpee8y7&*aayiT?IPv>ycWKs22#I9lsOnpQC!}dyBXIEp8<MH0zc9mI7U{tQ~Z}sa-q+W-f9IIi9*18I1q82{m8%r(jE+e>@>91C)zcYTlBquY%9u}HYk&0UGr0=jC6<s-zv4PcPy{rAVDkaCXIK$Hnu1-VOcOw1q{`RMM8SVhP<#&)%$0hfW52^d3r==$hG8faWW*7GP2};|H?B~U<e+wK;(K-O0EvZXKrIZng1z-9@{T{!Hb-tL)m0rZ8(VnN4;Zt*JbHOsg#Cjj>n8#KcOK(i?IR(g}6K=2->&7^zIS#v8)&Ix@6|)4@=0ZHs`KCy06Dd(RSIq<mw8)NImypbgxRTKr{~szIX2eG~p1{1g6vkeqSD?n~pV`icuHv_~F$jBUH5qvEU-9S4XDAJ;9qb!ip8MbSPTYI%K2I1WAk(C;MU9d!Kv4iMA9?VHBJ^Gr!S@A3aZaS?s^1rF@Cz>~f2kxzs1AC_)Y(ANb>Eh`@d8qwa@V=yv49}uW>HlA5Mh`;eNnJ_LuKnhbfqMjDdcm58mv|MYVt5BYt3xs#VS=LdVH`n3i$i7Y&OJb90}BFHtVnLg7x<wfvYtw(fdaw5DBoQ?IwtD|Fp>WDOh@p<^#ZUJS8yD!@d&Ai(&wE?AP;~SHYW#Yb}!be2doA)GhSx9&nG#?S`o=Bp8%Gu}6jt?_E(B1^>hcW>dmhE1)+^e)*+o
!K%~P6Hs099-?tt&VV5q_@7S+D6X#Yd)1f$!z(dQcpGu$;+?VUO9>CRmIm#!xIIwoGWgM8&>r_e{|9<|GN70C+7*;88Djip=4}1T7h`#dwCqp5uVgqo%Rs<dWOh22F4t7M*3aJF<Klr)lHxIHSGxabu^Mmd6sv=IKvh{GY&5fWU|=XvsFgTvs)K0UL;O4FRii?_Mdhc62(QOTx#n`CQH{9Z{VANcPW`QlVUprs#^U~aeYn63jdSkNZAd3#o&M$J;S}gLiauU#j>qj{Y-boC*)Rq6tykd;hHYClx7U`yTCV0_h(5kc6PCev!N}Lk0)~d5$|aJ8mc@te!;ieqLQJ@*<qVrK^0O<(DR@y?(GywpvH8ywA~9?OwrQR_H89e>f-%^TYb#C=KtH>*Ix|?Maovymll3mT#kNqUG`{{;c~RJu_U5rZ7bvTAaue8Y&`ON-nsG~ji_-w=a5P3A*(yuvL^%)M*(&3rC?|`2(<h&Ip<^y39I4J!wnyy%;wkAHBklD!h{3iic!h`$Jv{6#It&AwbB%@cu!~p>QPDf?<!NEUSP!Hbq4B5#Z`WOW8<JFLq3%d@4^WN5=vF$6$l%e6Z+uNXdx2|$gMcX^A5;{?B}rMsomM(0w-1#k&r`iMIh$U>$3p(88dQ=2$*8gmnvlCTZi-1;9>qNWawzn>zp_3L<!s=Q`)fO(Nv8Rq7?91@OeDG>#4zZ#Yb==js3~?A+v1>!
d@gYj_YGtv;buiYrh7)NOuodHEjOzejO<b)q!JD2pJZzWre8IeQ};l5he!2W39%iT&aFcWS*D31+9{u92o>NG?qjZ>3#KAI9-TM5Y%5}%T(e0uChHJ}3^)AGFE4wTTdNU+3Pj=ZX<xMZl5JGGLD>1mDRx4QW;ZDRvLhzEidHLsF+D73+<6(kxa46c936*9m~nkVr^|-Nn}qFQsExPQjXj<Ut68VG7bSJ*aG%k%7!6siS6%<61q$Nrj)WU(@&F;FEtDXZ{<*NeQTA%70XM;vM^j(f|JQrwl00ph9^@89dS=eD94Cl77b;1c`EUQN1F=;4w-0f`$achScK%AFs!IEiffT9wKtR<C-Tw+a9erK(Y^gi_<)sVf=+K)hev#KGlEkI}M~ITaQS3ed3vaNs1xnKW3vjqn4tH-O*-Yc|ND&XJJbRP({$BDiJFYYglbZ8LQu}C4zdjtc>Vb;I61ezO@w4o|6sK9EWiP5X0@E_px*_*^C$Dj%!rh>|l%Z6~jJajnb^&N`^*7OLudv9=8$$+8+n_OHQT)wK=v9G18ivkUSSsyDGT|`@Ryi5Z*wJWO_oZvsa^+0QK|WCL9VWWwpGgG-1B=+}v=zl?<;>u3O)4SY9BrvY<$2pO4g!u!bT_B6Tla|*aqJj>8Hz>xcP#|eK%(%+)o?ZMCjkx<y57zDy&cAY&`&X(ufm&93VCO8Yvcd?8doW<gX0eQP0oia#v6!^
54nnmlPN<#PzR{AhNBosM~~fG8I?|QXA9I}bhr(Mwj{l2hI&PA+*sUnU?PZ*rJ6iJ?(DdUJ%sfs0+;Co{lDZGa>KZ+ePee)4g4hFZws+`>J<lgEtlj)KLi}2<n2FHG1}&~1K^rr(l%_>(1Qn0G<TIfwcgSL0$SqQ6HVlu^eD1^9ZrZVTkVd?xw_X23T~<|NuqG~0z{q29rO5H7I=C~Abl28Qh+z3+(jMQ*;Ta?SA{kKw{PZ%I7r2~ke<odWMD>(QC=G<Yk5bS;**JA5>2#eH0yr3nG+$7kaO3|IO*EQ2HNF+d)$rriZ4Yg^)(yIX#Xi{1~2SHeE?+CN8INhmdQpvms#lXctl$AllQ4WDZqo6%EoBRu$Y6})5RiA$+``hR#WlMavttf@>z{Dx%H;E$S1qaHfzA%=GSQA`rt)bw$loRzu({0v0>0-DvIeX;n&kKq-7jLfcJItV-02D3m3cA3mTph)3ZMCR$@;JF<0{(En)}j3izeZ!|Gb1QDQ~7J<+!I5~0S?NF$69Q<33yt^I}NwmdN8L@lzb@RK|oL8U$s-Er(NOP9uH2($NTqh%gS@cy{1%`Gn}F)!J5aC4r3VmRz@4n3)D;6#yps+;@H&i>UG!*KnPgu?4EIi1=}d?}0Dxy-rePBQjmOry!Hoja^yTFNwNMbF>p4%7EF_x3>`Hf>aL85(0`g)$+;FNef8aZl*=7=!Y6`fM2##}^)NfOb!m
QSG`J(!I}DSQw7_fA9_m7eZzm8d8hgy9bOtWxAsVo)F$#<EAF#L(&H#Ml+}`5@kNx@nHk%k-|77-o5a)`#4`dw&1$f%`3ACU#rH0i;f-Z6Sadrp1R#IgvwJK6~{P|k=e&QWS*Y$nM66f3xLWZXgg$L`z3h=t8=A1q~k>5nO$=y+pcHGJKF=ygFr*%5>)IMVk?`@;Z|k@N#7cT>PT-VgUo}p<fAt2<x3_WsZiwATi<-#d|ch^Os$Z({Y5i)^hxiy_Hjp_2nUq_#q;Sv3r8P|<x`FWG~z9kw7KSDGlw10IdG((#q-A%<pIv}4_cD;vN;>7=1}QNrXRjEee&P*BaocfabUd*-2<(ul^yT$b(a+A?iz4&j$FKAMO<FC!Q+^XZT6{olp7o{Y##9cV_fJ{!7Ot#ICHSGD<VdC<%1n)^@#_x<&e*KE=CaWMrR|p3R*3NX2cCKKyGm<gtCp-&dzz@=gO`TC=t^TDM&0Rf|nb`dlIi`v#tTy?g1YPKgd_wQE@<AD;>+7{=qax$}1JLX}*_^IjkJpES~*>`|8>!_;YAsss8Dd3+i<rN7aId5*DUob&v5TJZ=Yyfo3)V5V`2VSI$QzZS$9bX#Uaf<Rrwv_V<&(!Q*0}FWNH_6;k#fTdU~=W+>R*6!HnwJp;H9;cqymU#HDSZNZ4Jy%doZN3A_8z+sLP&H*;n6-$gXBv=ZV^N#@%Q@zrHQwwy}xV^<QOZ{}?
b}uA-G%@FdB}glE0|Qxg&|}--g9euTaauismSF^iT?P7?(w{C<iCq9IYv;uibwdW2Bej9ua+7gZ8Jx8D(BqnYePL_Q=IkRcAX)41)A7q&b~Ln>SG%Y?Csw-`GE|3-k!21gHuG6_Qhd%`*)GcC#urLkY=Rbb1zw#KP&GCY$e*ZQ+QxRvr?M0IfZ!7;Qm8(cc-EaVb{HXH`WV!G-|Jo#Ct@D|)Z2X-8nVcf(OQWNw|^_*Ua*QNvTo;*;)Z@K#oN7Flh?<z5N6V#5>(IZVJ~e`PO)GLu~=G+np@`YzUTsGe;%5;w*kf}U#R|z-@m=LxGz1EE&N9H0o?H)3Ci+)oqL+$#%g4qV<yM0s^&E)xy^rRkU|nsJkJ0OvU@rlfTww9Z_m}@FHnv|sFFP)=v($|M;P+0#d(3>p6-l`R2(^hCBCaeBFA5d_tTlfXQ+W_hv-O7y7r3ha>t<Jq^J|bLt#F6+PwjMSu#q}g+MuzBQn20A?#x(6%ww~1&;?tQGXnV5UU}PZbqj%&CC(%0+J?#`SfvTO5_3G-9Bj;1X;#Un)SuIL<b)O#NA99Fo<)go4i&X{Rlo(u)RzyJvTqJ(yk>7q0|bhiQd6M3Zb3XcwC(9_(lp`zy$&qp&^n#>GprS5wt_;WJO{t*ZMeWeLl~`Gk!0xIU_kLrd|bM<o7eQCaXQOE4z%WqX&J<n(%mlFg)|Y$thLmr@W-`teQNsxSSuMCbJqQ
Y@L8|s#A-(;n+J&sCu17!^>pacK0+BGDe<GoW)6wF<%B9*WNocJZm!w(t7qUL-DI<y)NmX@V#4~#vMR+{s*Bvr{_hTyMTfSQC%@IH_t@$Oha_7oiah(3sW(WNYd|u^8D(pmjj~j0M|h(@<5|-IC@oPd!k{mk~iQJpj#50an&%-PQ}&9Exq<LSv?c52Ku23OMavvO1xiuZ$UqY5xZuM2LM?)PCyG(1GDad(}LLlQ0%T_Gd4|3ypx!LC|V*w69)0AxHX{+bIKV0Ht|BQb`}nH=!&7|BJ{~b7R*{`fzX~sM;z9%r+J^eCcR!g^|*n8?3)hej4B`LKMT}DM!brd$I<qZ+$fjSi_~-Zw8Qui1iel+)a~^8n}~Vs@A7I4g&8~%QIlhTT@^tID+0{Ihti^A??T6>ufY&yypU2@kV%f%m&q;x4bEcu&WDYyn3TK(<!akoVq4<Pw5`A@;_RGedt~2;(alEGgka<UrhzBmA#c<ul!k?KO^&;R(dC}=Y@H!$#d(!@sJ0`s?W_QGm4E3E;yh+Ce@O;tkhv>iy4NkFKs|!VaNA;_znhGnpe4lrx~Frvb>m+d2xHW+T#mldi*@8b;v+!HV&Qa0d}1RQh1pizelrMpCqeA_Z|rP|bY58lmLoIGd_0`8X7T2s4+Ack_D{FoCU|c8I_d*WdA)-w*PVGoi;x~KpnF&VNN1{hYlGIy5%*fNR(KPN4jId%Iuap&K@u}{
C;F_SUn2=R4Nmhp#8G36;h~*QJJDpvI-!L0tYD?aFI{JeM7wqK9uD90(>!5Cj5^$2Va-X=z_s2`1bB<sC8nW^+#ZP?VVjeY*_D^b=(ut~|8ex%=`eBB@aKjs&PIrVi9sU}<fc3ktlDvbX-4`@BczG+8p5_uDB9%*zN1JMY6)5zUDy~kNuU7grl<(}`RKw%veDz%((b8e-lb}K#%e9MPG;O>SGaSKb>BK(2u2jE&od-D`+Z)_z7+OQ6&z3=>ysYJQ}bzKF9bq;^%{X<TSF#MX2pS3<tXZ<Ilb~Flc6!Ruu12!nmmni^-&^LMnH<81RPAF?&6WB3kuMeEn1R-W=h_-%5N&_&A=38<0seQP|rpsOU+pxNVb_NWQ}Qj`TU))BTGA9KPHn8F)i4k#{=M=GMm@hKsP_oI8?uKY-aQxzD0&il6k3WfXR&#nDwJzFy0z?^_x#H*yJPQ#m1k8*J3IYeK>}Y&UvXH=sY7r)&mZcc$K8a@VHzpQS1HXuig^GZ;Fa=q3|p2=HAyTFYCT=xj~<9{MO@(qnRlmFt{a6XA1+89Sq*Snn>06TSAbp!z<}E^%W#KF3)PVG_leVL97g+sbzQ-k`UBFta5A^pBmn;K(d|+w}PRUlDn!yGc}*H-mel(>eu*^3|`u6rd%zib2)@vs0ZtbROr423)qqN<n`E%jPg_qrGbrgkY8{w6IBk$w!0$C@~F{tbjAxO<^ZIGmXIcK
U1tF}&`Cf#Rv>W>AU>cCoG*ZTLIQj!b3PgljG$f0bXFQD<D1^77uxQE)BA+H6UiC&qC@b<PpBvYG{hA-bq@HO>7&uKu9$w-x7RXh)wzG-LH6NP_&!AMvVk%l5!Am{a@L}K48ZKZ!h>C;A{Gx7umfP5;dF%C<b^l&(J>pboT^K~W_S^TMTwC=fq|xvW{*d74hS8W04MpU{AUbsg{M1k>Ng&*xgZqrig}gzdK2WB1!=!810#X5^)Ipl(sQq3$Q{K15!=zvhYs{l_EIG!Jp|n@-L62;II)%Nktvd0Y3X~7jUa;LJa5PfDPrf?k=z|&hBqiG1mbn;`bAh-byGe=Agjg|l~7K1WVo$P%tebOd_vS9*D3#YrO*m2r=X>W!l=D^h9i<Eq*G}%VjDwg@!mkh0uvp&I|#^4+1aOhc9{r}nzhkK|H7y?^1Q?#Nfj=BUkt7QWf@CU$kgm2CSD~lCTp>a-7QRFc&rZJF265<te?7;Q)}csUK|T8k2oRQeqPH}%J1b9HDc>fwxe%-XOTz5{~YRgA!b*-wR|I>G2}y!MLQ}QXnIopgTEQSz_-hnzdAsEsQ-Kh43w#qg}qoR<OoW{phvQGGsy=oY&>po@#4YaE~aujmV9d}Pw;Ni75%Sg+dU@r(K&k8f|O<$a!)0MH-zw>=;QC#*I(+8f^;T6EbBMsbC+gQLWsPxD?D^Ciu39rPcX6aYZF)0x|vEwjB3Gowp<Ee
jQGkyJxM0H)@<AzOLipL6}4FpB%Rr)R7SJMgthw-X?U-~kpGs;b=KUYdMhLehgUFF)k+1CG4J7%EQ;})g*5&z4m+JGprJOzkz6F$x}TYe5B)z3EnXX&2W41P=u!&K-{iR<@0l+{e)97f)eAI=Le7j!i5UX`bxe^9{YtQ4L!GTCt6<nS+Cm&C!xc8`#OkjKYnNIgprIqCysA9Lg>P3mI?CNF^|=C)PQpP<(`2aie7~+#hYIn>C@PaGquzi=fvJ?N3Z6SO1a_V<3TqQpEJ;CxJjnphRtOD2vrJeWNT6*OB_#FllXTsmFg4YAj))*0E^hL^`s?IB{oE!dLhk?kU*fxxjM=!IC8fUE;vn~`?!VXu)&auP%@t)o{vG=r=yZl0)4s%y?uqW=+GQ+lYzD5nEA^WOdjhM8H4>FBt}CGzBkrS;vrhq21i)g>!DZvVi12Ag<i-cm>xkq@Ihm?9rlt|MU%lD9pw=D`mEQ2~d)Fv4#+6dyRnq^KXjl3QFJzpQVo-bD<kNmi5p}XjI$pp4l-=uI>36!I@-`bg^Y|>D*&*j<RIQ9EiWOqK(1<uv0STDZQv-}~IPnW7ER?jmu#qy>P@_%Z5}u?h`@?w10SK9Tz1_Xi(Ple`Va%Ok)spn3z=M(9t<o4WLR0{dD*b<#$r7hv5stfOh^(r@lzNtmwcksH$uM)!o43@J6P7zrMGDTVfC_%#1?6fyfHAuTm&lz;ZQXS;
rPSu1KjlqO7lw78tGZ-ZZshrMEVX2>t@C3Bl|IiA58e+^4(kFU*HfX}68qUGEb}x+>=SGFBR$X?9`kmL5C2tC1KyWwjQw1GSb7n5U{6Z0=G&uZ(2HC170Dx9%F@aU314D*fkm3{O4v?OJ}DUkcw!M)W0wZ))NOYRZIRpl!fA~0361mE&UJ0A{Y>@)Ff+&w0jXqcCNrCR!wN$)RO*T3+zA3^zYL>gBNsNsa`qJc<!EVmNgy)%YPgE-p;M3mlE>Csv+=`UpHAXi_g(rZlRduSA3rZ*E|aiyjtA>&f<<g=L02l-PRZFPG-l5m;=;0fl8|Hv$uMbw)2pJ7+EnlQ4azHG|0oHs4PB!dbt<^PqCb<hgveaiPqeqJn6u;ESauUM?nVB{B(CPOJJtS&0fAJCYGsD_P;7pBbWq~(y1ruP)4YneWCIvOB0X30bGgx&NhR|S{7ciWTkp8w@Aw(3J%Bck4?Q#>J*0Uxq*dgOgr#=P4&e+(G9{`b{BTvILDhOU|AEpHN+H-{e@yNQ1k?2ay-jso6jG;xm(P4T*{&;04!|}vQxC7}!-w!fX)xHrL#si)LM<qyv~PqNWs=#3y`^*4CG(fK3d-8M*iLMJU#jE_Tqi}VQ&5qGI3Pj=KZS88gla83$v=!V;=^e=1ndukR-Haak*1zODpDv$DSn_QjEIoc2WRd3zfi$WB~QwpCyVQo3$ZIo+8}19wP_lX@F!q?(`unV
(e^iE_4~Xv+puShz>yJ+2+5!=J8nu$_`tj3ia6)~r-?-kzurA20@-o|<wF<@uIAKKpW$954CC!wTDG3ij>gZ{hNipxC(IMqK`WDj`?}WYV21&yj?h81ltyxRT#ZwknXr@qAn%+S@X0~RvL7B0I|klrjL91jxb(zdBA<eK*KBwDw&nQ(1zpXGMl!yB9aRhP-kMs4ZOrQc*Sw#_AU$#7T!~|(fcef4UoybV)zE(@FRHhsx<KnCZQBdYCx%Dsp!ijk1L;^|1OD4Mw7cCE9rpf2NK~I8+MTPg=g(rU=@pcr)dFOSOeXH~8;hmzRvsE1T%!xtein}DY(BN%)0jDB27-i-(A8sqmJWFPUzTGeeT1Lg*Dq?7gs2$e7&5uhNgUy)Hy?`6zgy4<n(S_Hx-$=F+WHJCna%s~H61=~jgjSph+YMVQed`KX3hov3D{6dM8o{prXnPi16k99qyq^{F*WKT{?fZyK1UbD?vI0P=`}=x9z5vkj7b;~fOc~S;^`iK2o6|ev%J={FOW`W?*Ud-!tj9(GvKypax-%VetTx{3(vL9e>2_1OJw)0U+|ZK@PdERd}6#nD4KryyTJ~r&jd)XhUHb%;_zAJIGI6edcBxzu+3!&?Qs+vgs`E@P+tTee5uu|(uMD{NzH01n>UO2YQrN);y3>4BE6xgJVGv&j#d)5{U4c6|7BhRM}tU>IwJQ?)k~iitn;<Eytc{xK9LviB*@3;
`Cuup!y7v4c9~pUv^pnTH)*VIa-LE`60Uh}A!?u@nd2SMWhw{bOth<~`D&q^rVP1lcy>b)0>%n4YRenCXd{YbmYc~gb{LAua>sGN<&HAjPW{JQh){PSWm%<WJ*71RNYu$ImoGiSP7)83bnDt2qps|i-ZT%0=HvypZbwX_(uxNfkq$5FoWX*bcYW{IeoEH%+=f^6T>IzvfRM|3z=io(eL#?syo~nT12fUMWq!p!@a1zj1F+jsqex~8m0zrnvspG0b2suQsMtNz(s0=%UwfCkNC5ud{Vq_B;EYBNbH#%wdCuuW=#U8n{wil7HnkBa`?Le=8=z@<x`bMA0}d8#a2j}F>TQT|wiLZ^w-Xiz8H@-0dKzU5g>!~Mtyd}K-*UE@;7%?==#nf$%F9|pXNCp)W7p=a&_@^jn1on%sv8<s2uQtSiz!cW3@tGJj!dZO<o2G5@;rV|*?_!@jUZg<UBtIr*o-I;$K<7_m}PH-R%sfJ*{g6L@n4bkf+Dg*65?zS#G=AnhWoQiese59YYy}Cq4+AMp`n%H?M;Z?LP$I>mt$ihNxBdPGmpP`o*o^Wdu*l7vt{B!{!CIu2E-YBmj+n;_Cfn2Mc97pssQp@-eMs*1S`uh9H-WW^I)B{O?D*BqFM37JoRrxH^j>aMR*~45RYN03M8{p*!Dgi>{Y%*je7=<9TFGo(=q|IlEL4+eQw|1r^~N&46>fDC{8TQcYhN0C}zRO
Iv*@<QZ0577y!wTqIC8AAhuh9+RAO)tO9e6wyR*Bc-vtL=#wl0<BQancqy1AL<&$FXjxXpEPvel164m9#tu6%2e!3j0nz}H7vGO{V106l!<!e~v>y-G`<h;DmtB|{6g79lFuo6{(BQPHdyfaK8b^{~venQ1=j8Ugp7JDGy4u|9j67bR?J2UmN<&PiJ`9D+eEBS%WNd{qLI{#TpyGDOiP35Pe)R8w5l#*GxXWq&Ama`kdf(ev`Rl(ff`4L_eo-Jnf>Va<h;fCa;5C|-lnIBKczL@gfyL{_wdKGengXLPiqU0}Y3hN;;EO5=TFFnDsAmt)#@=(U<CFR=yaT51%XF#9cN*10fOuS_)0bIouPteNptdJ^>$$#?1K~|HN5@E`HP^p1iuN^_Yx$rh$Vx0VM(X?y;GMSX-4v@#A0l_sa#Fg^xDg15Ero|u3-k+03jq=qQDpoUG{ebYRXv8=FV0moKs5gNW<-HF>%dm@3nHz#M=9$$RF&HViujk82jPifWiWNq=DUs+>|y#e8;VvOCq4s)K>Uljv~+U)XPR2IIo=Kh&FBQZrL7h>*#<<qay}+E_wLo2{_a|D_7m|w_l`cj&|YGbW~dkzOKzMl*qKXT4+15JWmnCjN1PI<|DiM{>22dygs-onBC}cL0Mi}FNa&^GUwPu)mN)q98`r6{hC!9vPsBbkW<H;xGmimuH|JGEv6yjDdgHiB6h<2Ir4ukVLj8(u
s1eAxp5-uB+*i^JeWAvAV+fTP+G=vPr>?ctis%6YR*ejwhdV;Eq|3+mZo76329|6N%4g7#Q|Q^<*o}jZSjb*Ac-$=PW?((0vx3%YmS~IN3@@&W^v_K8E+Mf_zB5KgMK3M-W9L!7P6kHvRC5~(9Tzf)iq-l8amJ)p-jBl|t*Wf8#%ZOk`c!X)X3uKgeRvfm+pd9;6YZS7=K=RmmKT^!PztvfozZoux5<+z`l>xI0W!f6lOu#Io6<nG9VypT@T1ZjWSQA@;af23c34zrD8CV*TGm|cv+|W6t8+*rghadoBA3g#o|(_!%GR0}?d~j_iok_h?Qahu>^z>gwbW0Nj1sfU&~I)2pVr1tH;Dco3w`b;^cT(FhIhw$O8d~O)8cl2cu8*>8nasgKC*qUY9dKV`D(ME(@EyD3a}^FBf2<mA9=8})1b>-r50WWlecSNiK^YS+M-V_n@z8IPIGyEVKwysX!udst8?IC;>yF&a$^vy#;g{mU_21-`;3kM5S!J~)=L`kVVw4GD;?q~89Dt$;P4&FwR?5Oj7XT(7n*<q?iKv+@|!kmYL|j*Z!H2f3(d53JS{abIF}m8#UR`8+m(nK6gW?;zR8D4Q}FN*Ww$f!Imf>^mtXoU*(dK)AQxnpGFRFcV$4*G769h7jaU*(HR012q^N?I%JdVv2ulkxB;Y;SgaQwMCr^#f>Hlk_S5EtsD}_^cIn_pno?LeTmiY;+|9G$H
@ReBx3`E9eHM14^qgY|s=0UNS+4H(SFNA>9hA>3q5)+$!7Xk(_3!Sl9k7;AwXIMJMy4?GwMHKrL(h)4cFe;Ue7LL{`>Q9Op;1(4u$V)p?W-%4nQI`P4pdZ9qv!VnXMQQVNZk$jw)F|i~VrQErijH-VbR1fP{++Y!DQ4h8t8(tf%M$W|74m*;0)@k-b3*8*V8ddFTS56v@f(zNnxhJb1S}pkEcRVYeHcKYz#7s~`foWi?76W)W^}G!Jx3nEfqGr$ohBmAJhY7DM<et?*9w>>WG=zD`QrT7JyIUu+h`l-K4wP-ATMtc?hJ|GNd&)im7Owhrf#E}Bwh7K7HWEw5v#baF0ML{E%oz&LbaCk?fFV%@kU-CbC4%#U|XG~mA&Byt}}1GK6^?r$(_>&zmTF!MfiaLOdqnd(1S6~hGaLkp>!dDXA9XFjH;$v>vEV54<W97p`h2>?5rf-DQn@5PXK2$X>ua(`-^!~ej~<CG_LMDA4u3BBUfqiF-a}}yU;PrqLX?EZ%%(Pf9-7Z8(=O4nqd!O_7Ff(43`U9Dt`puK#u=*(_Ne;xyau<wNe?R+)bD8g7@Xk{;)ZFb9-9I!{`2*ifU?a-vpOEE#x0%+~{eam-+unyBF1uSjJMyWbJV#gzd`}lDwjgJGD+at0UItw0e-@p*1Qr&W^xDnSjjf1Zq}83Q!XN+569M>bHze*x@E*kB5w+HxdKkZv(JD3?RrjVM0$8
3c_IY+LC#YG}cq=60-L0|6mHMMBD86x<db7+y^}vZ=n;yNO6&~yy?l7_u45gdbSRcori2XZEywRIi3g3#W4{fto2jf-Kgw@<4Aei+i!~#U1F;1JV9Lq;j+<GWRtTeUGR{(UW^57|7EFSKY%1?N;*5ayBs2{Bn1wC1pm`m)d)jGblChO3LOivRx@gS1p@|?^l2cWa8*@g57D;T2nI0WBu_v3P2xuN7);DbBx*2>s&Bz#<R<AJ#&-;~!a4|AI_=y<jshanuxdnVyMHLLy``Lj($PaNLw$=iCh(vBb!jOGGuQdlEDl+qGTbDzL4Ig>AQ%zeXw#2%x;7(BLOKistXu!m9V3knRB4!F6JW%FZNs78ZIjL_aGSk&ER=mtWPbfOnQ!F5DPrs}fIi1(#Q)@{+N}y={{&O%y{bKxvscM8a*D3`Ul(z|(i(fJaV7&AG_P9yfo3`xrk9;5)AF7El9_OD>IV;JihXqvjg0uH!gYN9t=G)ul-CDE-gbjThB7HV?ay)ALf)A!Dng@2+uxhU51omyzptoz$G~>60qHXZOYl|i>MppmQ`lIoDy38R$iHaJTjp5hzlI9pCrCf8XZ@NA6f~2VOG#^^^Dk9zYZauyMH*C6*&EJV`(_F9+kuMP!x^k6$^MgZ%VslD=!FvVk^%g7%XQRZJK!>c<gFR9HL6e0tqbBgIY|ro@(RGqXGVD(oG*)rhbnaTXA;et6s0OAIVb`+
OjD_`s%-$+6FnIC1<ZPN>C|NR=`7XEH4&ZuLeB9SC~LGWS{e`D%NGUtv7Bh(J)G7A|F4wJvNb{iiO>yHZ=Pl_@e;p+qM16N9BCW@WnIV!_5)!AoN{tU_8X-X#tdHG*}pJs6qn!**_`t7ZCXCHxoZp2nef)rE-ifvUZBMt=`j;@5=7v^j2W`!$sWy*BTk+a35L+`QsN(B>vs!io}G$ML?0+mO9*yPzN+z^z$w;IEhXu#`p!u-mM*aG0~LQG({fJU3Z)v*r*t9<z$O5g9NX6zm9J)|9$7CcEoujSki@gBT5Ck*pCWwn@RQ*63ySS$=Ej|5&=MFio{XBco~I~F@0|-)a^vE>B4fnNJq>c~4ccOEoCtNQ85OPm)j)o;9bpbv9t(!90H@O>V2U>vrSa3*(as5Anq3WD2K%61s2vir7o?q>p4cr_5hQ|Or<RQ6ysxP>Ko`9AsN@vl8RMXbFHxGI{LAWsEq@J2JaHmc^hbN6<l+24Cyv%<aRtmufxZNf%mQ8U2R!Y@G}nPj>EWSKy83!4O8F4a7e)m~Q57f9TryVE$EAL5b&&aVN00jB{dm=x65;VQ*06vXa3?0ee2LerV4n3!9!XdgoXjeUkv6FPbi&x<(H=m)*tLxpKoyPD0nAtoA@3}e2u@^Nm;f#P(^y3GRH30_$^!kdVJiV?zb|@YZdl!F1$5G0jZZ9oJ6qf8G4<_Jl^#>7zF(#!sRzI&4*r`F
`nCiBUc&pnzgL!SLQ=4;%YxmzpGTm>c)-)520rTsC$;|4|A8Pcn@yen(7xJCXdK{n52e?Ned<JH+A&1UWILoZ-aEoVj(!-DIakR(i_7dYJo8l+0{xZM5KB5$moSXArjKhAGSiPYuzy+p>bljcqM#7sU`@8PYq*h9Q`@iG1iIh0CBvx-@$C&^w0Jpgbu#At&r5FLnYc19!5lmAf<y@|)j>Z&4nKNZBTb+;SgTsDS&>3)OhfsldC^qSMnUgf?9|4BX$kd+p;M8@hp<kAp%nSr)aA^8ErzGDLn1ITooS{1LQu^z9-rvPS2r#_X<R*I!2vjm+8XrL^2tH8>`)dtWIj|*0!iU4+jjK4TPiXTx8*lGpmn7GM60M-xL^?kc7g~hmjqFcrMn6%KnBPjv26=oTdP>S*#;k<GuKg|(zNnBR$!u*t*uY#7ao3eCurpa(lWG2FV8fIy&UDC(@-G<;hZ4KwEeh3Dbkoc_`w4(Gd<~q%XbYiP8>;28RzVJ9M%Aj9P<yi?*It)G~lpy%u|)vL>J`-v%dE>*yVN(*InY%5L;(P%acJ|(Jp|g!JhE*4+eBmete_j?zF354o0{ILjp8-3hXihPE%%zd#3k2R6XR{hbMKKd15Y(=1)<9g{u5ikAISn+<hMYASV@yH$}DfG0%7j>|N)AOecw*>U~w+cs&-6uU};G-FqJ(>c=B{<r|LyUD93?K>9`lMX*vumB!iLnSqn4
$z6J+l+#ubRw>886fRFA7RFg43r7Cb;*E48E5O?o_E~>Ty;4Ln?fTF@XSw*uokMkdiw<t?m21YoWY)8pN9&^<K;P*oz?5bAXXg{xa*)sr6$X0Emr2|_$>br20vFMF*h4yBWpWAc)KVC$B;05zU<N{SAZex`-e9Vsq0<R|Pbqup3?q1)MpYf*;;#(pB1ti)BPXK~%6-$84Qs!6&hCi3ND}{cr;NCel?#S7{tg{bfwMAkfrKR-uCy)Yl$*qwpk;%iycTl=en4c$faMUUSI|Ua?{&SE%aIUfBUV@EM$!x0N<HkQWF#Q_Z9VB8cg%8JgiP>wJcy(b8fw&3Ec>k(2@s@zpGv~`Et48HO;_KsO^xo|L;M6_l|#DlEg&JoM4Kcsr75Wc{R6!5-Xe0+%f#~NM}Jiss!6Yz{39>d7bleF96c<cdcUowlKw@Fl<I&(IMIAr`z<NXwE(<)xU!!qU{WN$CEFW|cF07{fHMo4o&Q^VfI4A1_Lp8qz(7gN!c1MFoz=cVTM<5q)|vnE<fEa^x4R6QpnfUw2P^So1JTqDtb+>|r`Oh(@m6-R4pqZo@}I$d>@hc(EKl20gd(ugL^9^bvd;MNBX=**vW@z8CrJw-YcS)&9f59iE9)rX1}UcfP@%XA?b}*FDD}VCYcB{N?vjA^8@Ov20Q45_vyQN(RtDg}ya~7cV$eJKPH9!EcS-D*RWPMVA9BZk{LzFVa_gPVyFQM$
<aRnoMAnA$qKz<V#Gn{B$o{`5M{c)+*gWB$1D42&4V~licNI*Y2L@<&dQ7yuai#OMV73wRAY2fd8sF~Fj&oNq0|;`1yv26o*C&GTCBR-^1gR;KX~#JD;YW909kZ{O9VD`@`g4Uieth>=3MUOHf_*t*Z^ei`u72rc_NGm&g|l{aSoYFTNW##LWDUsFsN;UM*h*on7L!F;@ujllh%l?ssclq-H)5jmr>UI9j@%tqX`&z=6_TJFOL#5T=L=3FH4Sx<u)a1t9<nd-Jix3>`L2~lJ2JXL7>f8>42nMA>M24mslBg1mjMswNK#OQU-zT^4ChLHu{~FiOLT)0ml?TWaoDB^;FcK97pH>9*`FN)G!z3ylnBH+KEki!9j~B=z3p>2-jm!zZ+Zwz!7pZHyw4nC7e3+UMg%%8;`4Vv<`N0`VNM%wO!cO%;W(r>&Ip6>8Y+x4nqe=3y&XyOog^MrLS+djSIF$Ug_$8=0s1}uMyfEHQvVC+%6T}x<q|Pt({A;cbQ9jEYK@N_7zKGSzbSky^dCV_*^|V8AyB0$;mDfwyB1*}VCA%?GH?E31E1?qt=1@+c~zrpFRrM4fM}J~qH_8U&7li5B-%`G3?x*<QdIIHd*Y4?-!C?<s5<cM3M>f?guZZNEEnqTLCZtU^`X+Ru3NtCBfok_lkLWn59zVfWWSdLw!WTkZY?8s|H19F$Z9L*16Sc&lu(cL0a5$e_w1+7%e`&I
_K7+1ziq6;I~4xoh-n;~YQOh~6-;g@Hmt>5MN>r<bd5Pt9?d4Gv-?JO)g9wpg|s}o!_nKoUy^v{V4)e!46jRO(dFwzu>?BOYDie5dbwe_<7AU-z-nWZVQBp-PIcXlDw%Q}vP5k`K1WW}WDNL&4^;32ZH(c3SR<;4ZAHAP+k<9-p<DyqUv3YoSiX+ycIppz4>a9byX5(<TSMT-owoV;Q<hB<&}#Dixl6noOs&v!idsGeZ55~Vg5q;-jlFUdf(_0y^7~8Gy4oe#$!N(pRf-Fc3q_k9d3W{`&Z-Rvl9FhH3&}VF8|Zo2T_dkg13D)8_4Ax4w$t?b{RU~v#M{wd3|vkmp#WPwch*i1!!GVPe`2QvMnzFut_}Jh$4xLut+46B&`a}b{xS;)7h;(1Uo2FR=q`>~^VN{38s%daW_I09NcU!}Oa8Uu)>zaER!pT-untu~dJ3)3O~u=6y3E0S%mRT~kApRl%uusa)M$BPXB8AN3~_)@gaKQ`G(ix<N2stYq0=Q<U?F;7QO*Em-N|AY8zAgK+Kp^B^31#Z<<R%+H14n(0;jDnapcsQ5B2Et*82tW=XgP$lklF&7MIAKiczqa0SzRg@d0T=khM6tE?N(078$r*3MA0VevWIkZ)GlPXbb)!{sPO!;`hBzii_ng@!>7@eeM7o5}BGeSiwD<YcwxWUJiDE50xT(xa%2c!RfCQT}@viv|{Am-7DOxvYS|h%5n&O
<6)Pup<-4%j6XwS6Z?9b>$$bW>EY5<%pNn({M-FfS+g*AZh9WzC3{@n60-}jm7!r)sI=jlL?9pB!7Xo)kv}bSo`DPRH6pc*A+!nyy7fQu7V)AlON-#wQqR20Nfz}&j`;rzj+BT?Eri=VY;vMaFaM#*rO7^di+n=DH{%|I_<w;d0QHjg@gRBgQfF-Qvuxu6Drsm(og_J*R2(c%D42IK@TL(=gR-DRMM_Bc9FdorTk=w?@yvXd*sR`N+D3ree9ES;=i{ru@hl`9F;Jq>UyWF+M=w8uUn?Ml?>IIc7o`p3Io?w$JP4VN(sO-TVBQ*_r^YQ82L64{!L(69cjY@PeMrDRVuj9A&u>;%`n?<T<I_53kBo1d626CB1bdHMj5W5N@=hrDcK6@juD7!2<-AHNDYMR|!29eg7!@CakO!kkYU&$>TU5K0AgC-KV<mv5_enp)kN%Zw5=XW|Brs31dcH-8U$mdd6OD{}^2;Q#mOtD69Rp!LcM`iMyF`lGyTa31-PzK2=`_eBRFe2;j8&^#l`(`0-8rK>$z^<PXYX4!|L#Q@VV@4P_2r8lW1in0!$_NMYae%Exu(W0{Dgo=dxX%gxoZa9f@$?b$%YiFvtQR|Ujed3pz%FPT3bey5&mCpm;^O+7PG@5q&&Dbs@Hkfi~6R{v0NyHj4<{ZyFj#G{MwmzjS#KCe}<zee(aKrk(Iogzf@{iEkJIUg~jXhk~O*IPZ2I(
nbAGk%!mYe3ruAJ_^qx-TLE0Rt-_OtWXzlniEGG<U>w9|G=P(9E(s-cRN|ZV)Uh5>ZNhu(V2!pR3X(3eWcZk;4FWjp6^MbxSv*@Va2M}>@ab?~3qmA5;Sxu!`tEpR!#3==Rn4)Gjy#dVc|t17hB!S$=)NBEmLo{f2oNJm@mn-;Gw>XVFD`}alfTO_`r7)||HSG1e_^zRP;~Emh$0f2q379%)uGwkUJG<bx87T2rlW#{7VZucF?Q5Khh100RFHz?6SMs$x{Ytia>T84Uj_d8@`fKg;U%`+$-q`Kp%J?J(0=r4xRq}vLX?Pl&c3h?Bbjph!(Qs>)_BK_J%0C8njTGNm9aTr=0$azI-SnQSFd}f^rfAr)i2Pz%AYvHFY%KJKB6-$H+N#Z4zj1^y^%|OxI^&i8kJtvpRR+Xk5Yg6yUfGgOhn>OchCCFzRTwtIc=>cPtK}{`!)h-W>runidn!Evc@7zr(hb<E(}aKQp`XfiIhafLIjdW;#%PHasiZL^$98J(uAk>2uoKDPM|Iv@bjfMk4hQK5}h}1vi}bZh`F8t=Ol19M^JyD9yOqa*&F2CULBEH4Y<*RqtVYvWRVW_Dl?dXcznfRUDGYzXI(dr=#uI4>jCiIBRF;f?fg8+11~|B4{MCB0Id!EQ&7vr34A|dr#YK7d1<~m=}a@R7Cx2RP}*{gHl?`xy-%?-YVn{p=}T_C5jB<@K#EHLr?9V?o|e;Z
p43?kusegro5RLh-46?k!}c1hO0LsS!WoWhuXbt5DLq^v#x($-^C-*^RPl^P8MPir_;CIQ9n%z0ydla2*{d$(MHWWZ;fD_ixBNp$!ToAM2zsaRTd_e{93MeyI={(G8;*SwTnAC4SPo;?;iWX-D%x-?_Ul3TIe!$_H_lt+?&s^|DD)2~HAUt(z!(Z}FmH<{q&llXSE_`-*<ZF`V?<5_B+!Z5uL3Ur?lKkum0^)bs)3u_IF^E^epn}UOL`3te5YzH(%%BLCE(<W>6tyop)AnUPJflL6sx@=C>cQ1dZMPMZRpn1i`YRTY6ZH0$QizfJrwu;mU()Rr^sRbAI~>J!Xhh*<Kf6h+{;GP<Xp3O`b66C`SjK|wVX=Shc?R~1i@SVvm84>#B<m;a29Zi1GW<7u+yCANruM?7)g?{0B46<V(*o^4cIxSQu>hGV*n*LL}Fn@K>uHsEia9vzI_0t%b<{ryL(?x`wgsYhy}d)?pv7GI+s)_IeQKCA-bA}QO|em*(+(g7U+-}V7?VH_k@oorrosb0*1DT9~y+D?2FE&#R`|e&)gtM;v|C9k`Dg=jPLgsvRWYlFI^)h0NP8Inmcc2TXOYT+F`B$Lw9@ij3(Gl3Cyn~+N-XTm<sjIDiG5K$7f@Fy@R`u%6mVd(8F1pxbc?%CC025H=R%phX|pBmX1yGZ+4)la4Jj~fgH&!8BQ~`_(v!S3^kO4yOOC;;mheC=A=Do
#k*Ri=~!CW(LK)GgGr9a@b{%=px@12TbmdpsQq`Cm`-8rN|F0h1zj{|uNzSfSus|eJjsKzg$Hxp=X{-Cu_Bloo~mpxSu)GHYzH6DlJNA!8aHEpv#O;}I1mrjbsQA^swpQXZGEoN0NkzFjs@W5aWGpgDN6l~x^Oiled2F{+2>k>PZEj=s75N;eH1M@tsczcg)F-^!vd7wtN7+3w4DGe*9|axQ^$s?p6R0ifNV)<d&q$fVp^tig`cR<3CR&nmx_r24OukG*_I#f<b(}(L};PS;?<m%TXhPg14g=4$>I0_3ezk;6p$QB_=7fP2<_kt7_r?tM&mHb#a^v~1G%g|K20sr1p#7EAg&@vWW_=GYixUXoDXmGHkWiPK&tuqB%e6Z{)DXoYR+|)WdEPQ`gEh!#=Y$g2f{H|AU(M$-nJ}6d%Q7Kl8oLxr2Bg@YTNU8Pqee+{zzprf2-4^5J6gg+(wwg#+zoDpB1Z_X1V_DIjV-|y9kJ;s!(eL>ij6oVG1+rv=$TPXnFpH7hAEw2Uq46AYLx`sU)qv`+4u6D@KHA5YmQ!Q-QFv`MaBpgrsqd+CpB$nYLXv-8N3buo9c4nW(o(&3Ak$_Ks9{|DMmYoiV6_fgNzbW~L1NP%hIs!*^1;KXZ>A`*bC)-|Lun*5GoPHH>D6<u{v_&}pG2K?j}88J~ukHGYt2V1l)6a`+^xR~?Aa(klvBPZvg;+@_F3_+B>FIA>L}
m$_03h&n#`tnBOd`*&_d3k=yv#9@Oso`f$y7VGkxu_OR#cw?IbDfhTQ{pM44sp_eYQ>ye%dAEt)tzDgwCoXifK0@}<bVVs+B1%xNpve1`tJpy|BON=7pLDudVF38`>Wr^FD}ayaQOV_bw58t3>b75hTrL!0EN13*qu{8R0Mpx>N)`Gcl0k>DdztCUHeF`{K+LdV7LomcA{=hPE+`WUYbP}rmyR1pGmTtiBX(7=sYO$O>l6_ot9ROlquCC}gWdrR9$Jjf)-rqkvw)evIYDsLXqYbU7hUJSDv?dLh!}L3=B~w4g`M2ZF=8qmRYF$LC4i#arW%lu(pjMsp3KmJQ$2K(MzFWOKw})2mWP*029ZEs|3NTc6(chBxS~pY_j)+cZ3C22jB!6~=i<!Av$oD};XwG0U>g=O58-48^|HE`mp|co$wsHT3?!rnAzE)LP*iNYQ9I)tn-qELQwEo*J1pk06y3qUP(~d-A<%oP#zicF{%V&62+-ob8oy2E4tVCh>2n?2$+qYdo97+v>r|)lEyx8jP+5ylNo}22oQZWCrPFB7Q&5)rf4I7EYRqc)ccjmvI?NyYc_PR~c!%RpWR5FBmpG5yTF|zXqM;jm>$)TM-xmOAaayqV_JQo{2tsCESA`Z4sIw6#P^I3zBJpeDNB<?ZF(>F4y0D2I$U?sMA~0;xM7*0qG+R+R<OYS%zDe>a6(qJ9z(c^SU4`zYo#`W@++Iws
T2)Y*ID=%;l`-l55|a;S@q8dPuj*JVpt|Z881CN%*lwCW^8i|=MaQt@_s*-L1Nc+1mgm9P(Eq=5skqTp;_n#6`W(6~=Ry1M#`>~u5Z5u|fXRq*V{(wJtUE>ThGI$JQ5A^LN~{ZWXTCUqB<8)B8gbW_X1b25?Hhk3bX0%6vFcU-5ou?!*8i@516$8tX4wwdefpH&)k6i?Cba2O=pFJ_)(M+K^t=E}V;opAb1bCm?<@%rvNw~15z1<vhufd$4A+jh+gxCB3tUA+m>3#wfyZ~qpF>3A-WH?!+??3X9?&J5-zxv^35cLzYi>gsq}1PDmDQVT9FIiaxal?>;b~yYI+Jfa44W@P$C`O@c%BhH9A=hwYNUka>_$Y{8ge2z?a=m8&~w+VGyhVYB;vt1420#esr}8!w1+n0VjCMtHMj*wD^R;SAT$^`MiWRv7cR{c(vA9+4EPca)px}2l`_eJlDmqPt+6sbH??0i!Y<csl>8ZYBYR^IpFbiehN8iHAzc6P$>%d4UqH}G16eHn+(ql(UqyGj2Vl0d5*WsK3P~5Mxuxq)C@gL8G4(GARipL2P{IHW@96(hk~Xf|LQj61!=pTYWIgjtA!oKdYLf%bb}-gyP%CT{7(qIVk7P!#WHNt&ro-A-4NWF}Z(O$ztnCzZVgr?haR;?dqo6J{==p$~;>Z%@=Pa6M4PB~yOFX2gUk!{s9amz_CqX8gEik><j_PR;+pd56
RR_9lMKY3o^Ytok?YtBvDbp&C)c=&GtMPL&*!Vs{u0IAPQ11$o+Rq3<pVd4KF7>dTOrssP{PM~^HVhorV`&k*awf{><tte9k2ES`dkZWDtS#r(hFi;J4Ie|G8>#wdfzMLzd<$r12N57FO()(HB0&^OBQqGHMC)~9*j5K1m2UMqZN4(66)AWzp}GT_2hm&gN48TW_a6=>A?36XK?ET?b#uWCueflpSnHKu6M532L}IQHEdsJn^ru>uU2L|CzKq%&!8D}(u1*(hXpr|K^x-es25D}2fG2>f=_8>6F`pqE`o-W!CH17q#29z7l!!jDwdXPV?r7LlsA}0Q<BWS4kCbR?-tY@A9dduU@QdogURXSQyRv&twFQM-;$@^MKvczUtMsNFf@wj}=;E1eEi|^cj3XZi+XYxSz?~oP#PM|uRcKpl%}r_+Qyo=1=(k)8e=uz=UGP62Ac)O^V}C_QTbn^#JQF-~D(Cem;KXRKW_3Fv&V&da!2+Z>TkRBpCjyTQ;zd5KV0@!BVQfjoOWjK?6Xo5cQrj`+2-6+`t{jYU22MuqLTev<nIy_0g2T#?Eoljm_dfv|xWepZmPcK34(%fb{t#mRDJfwpKG<BNdzkIJtAOVw$?NI%EGFHE#rPLhD?dD3Z#nzbvTUi^Gf_DgXUJG&J2HzP%n|tX_>d&;=s#DyQLzP%W5>rq+9K0e?x#tMXBh1NVPahp4swSV&4x@yFes*I
0}{r8^DY0wnCX(jUf&R4k~W>o9e`ovi1!Z3we|mUz(p@662myon|k|r!HQV<(IwF?Bx+<$sgYTWKEmhz@;+6t;4d$FPm+RN1?0kIyoz`!lt%R6Kxl)77?W>F^Ppr6q%%AAZYba%vm+L6*~GL?Uld4o=RcX?a;)rL9eY~qpi89hq_*5*3VMURXaCn5s2ob4tyzh+60%7u7=0OP&_FiMUPTsCiQ?AsoR**{OamIA(u`AN9ZC@!gVmswPU{s(7Kg&g<V5(BAi&TGRo%|`15=G>*>^6`eZx?nk!@aS=h~LE69!YT;=RGa^Whvu{~;_}QHE{l8Zd-I$K?!`%D}n?98M>nhQw)Xjzh@Mhef@lvIJ3BOPXC2UeE)iH9nWDXtBXE6Ds}DMw{nTB>o-O@u)p~vD~1vcs~K>Tc)?qY&SqVhhR3-M6qw`jT&zz&hX3X@#`z5ftVLUV+3ZBLShS8<-a}O$}gLC@1-+6`K5`^VMG@3EFcmPX>Y9nCxuxb&LUOo1;ZTr5e*GWQ?{!NQI>{6`>rF))9v8HZ4DjE$aad0`mZqpD%9iS7m<4zH={jayQ$5bmmg{A3pfv*5v)H_9?E^ii)Cp{1#ck|pe2VfG6fVw#p0TCeSUob(!=26nG;&Cl=;t!W995QB`5wpvh1i2x&FF+#YQp$7cCIXNsd0>us+w@dVdAynefe9JgTNA2g!V@s0Zv@52MzimeU#b)C5q8aU%-R
(Q&Hu^`Pp4qet_qofDIq<d0WsLT7)Cx-s?OrhE70;j`n)p3hK&!<PInH)>Xtb{BR}-jcV{q2^kdpIuJMFUE_S*c;sK*Q~aTyz9<+*+1rIxFiQ%K|qi?!+r-T(Zrz^9{fT}O<~r*BViLGHrdJt;-Z0@AjkFJ>2%IA*!Du|NVA%pibr-%rH?U;>zLNn(o3B-BP?TJj#kq6T{D3IbfNkxRR>&5$Y$TUE4otMs2hzzp??wyXP^e(<#xRR6=gZ%fuf9TBlk6U)RUHNG!`bwM-Nl*TMknQFjdt_vctq!?vtll`K;vA0g0hHM4BPpFymRf+<j_%TNj6p*{&XlhqGFs@FW3CDCf;<gv*d12i>9#XF2O{e2ln8!S<wJm;)b&KjISBfz&>NEc57&cv3~M4aeZSPE`RvneLq)pmfW~L-VFq-J!U+Cdq;&QJ1vpufuA?0#Lo(++Py5zKf)CZPnujORj`qBdzK)xRqL^KIms*ve~OT-z^ZB$t<m104Vq=aRp1|MT|naru&gv--tcfu%Y(FnKfi@ar9Zjsx;)W;{)rq_R|urvwa!g8cvMM|BDdPQs?WnC5ae~fS#gXk1sD;rTQ!zs+&YX=~(5-;XHDzvoK`V3-<zn9ea=n++zZqxy)fa0qfZA4wDip1LF{rL-91Qm7VI!=v1Fecu1=H5#$8U=S@&;CNl4vtR3F`A}^>1RQX6_{&?pio6Qj(`mB!`DD!Xq!C%?$
wE;}v8vHCKnV?oxqxhGz@FIg*B~0DJ&IlP0WU!K;XgefL`5mZ1ZV1ScY@|2*JL0MOdAfRA%|U5UT8fThNg2!qBvz%i5iW3x#EtJEcaW@gs!TZd*>}~t&=SuReA@_qyULZ=bT_!dn*WuO;B17+cM^yduS6cJhMSmZ(=1Ro-R*^wTRWL&{j6#ONE83(OEN-9A01HL3`%bB_w?;S_Q!;i6|8-3g$>eqk>K9W1v$tJv>Eh*1`&#KNLp~wenSpc5!yx2_RFLNY{B;<rB^+CM&IA#Y190}y>2FHl5@-}CjgUJ#vGrgh0b{3-1MzUqoSOW^#5@i+&z9u4F;Gs?;lOtlAQvB+qo6~m8s2DtTPXc)ZLyTRkxOa^5`+}RYdzTP}j%jsq`QmyVx;NPisPwP4_YP&3`LBdaPSGI(QlZA@je#1M@2<eAVA_Ek$~ziStZy{0bw4t}3jjW^<O&#xo`PT=)9fAUMcadURsl&zPJypAzdb6q2Q(&O|!|(SW_i^SI5pgOxsKl?CIqy}r2*C+PtX%l=GK2$7C5DmcV5&lm%XtZeMg^K3%LkvvXsl}Ph%7WSP;kDgh%0vBfb*Zo0mI@)vwOlt4Vob&&=sF`x{K~>*!rLztP-q9(t=?87xJ=;tK#tc}EL&<%DM)75UI(Q$#A@>sN6MFedNZL4Eh}7k;sp#Cq8Bma*tPXGmw}x>9aaNOI7kb<-UPhr+C75wUsp|~1jmuQM
Os$*Ec-<ZLroWRlGI~OEir-XP7sQ$hds~toBE)?L-QkCpe?TCx)BYfiQGT)^vqNWLNN(9FQC<300PJQk#hxpQmn(>NEV|kr4zvX-`_5JczwW8hqpbOWQk>d{foqWK1y|zof9VeB9G@TuCqYzQ(?-AF(j`8pqp9nhX$vxI{0xEi5uo}&Me<Xsyc=z=@xv?3RUS0m7u(EaOk!%XVG*rH1`^RMo_$Q0(2%5O@*M$!*-xBy2&Y{R6b#Q#_X_~EF6Kj>5oNOsmjcZl7_r9ghKwnr75cE~`vx5)>C1FwDy(cdxC~Vwl38r^e2+iw+*7Y0>Dq^Ud$-D?Vr$>If}C3lXh|+ma_|+vwEO(<%c|aGqU5<a;7atSz69?69u1-42kw+Sam|aB%GD*?jxJE9Xr*wvG0I{IY-90{y^4HHjM$Uaq;vmAvPXcy#uqj|)c=O($S;}CknrTkl01&1;6cp<Z}j;sxo9pG&Ir>vLOW@SLnaFp*xrtXZI)zME`1Olz;+vpZ`w|bYH~v<>jcvW>cXR5trUJA2bJAjV6YPml_q|bo!mHx017B1gp!fbX`M}t#PaaS$<Ik#R-#%%w)t;-(j#@@rdb0}Q|NWNC!+7u0Hd^Qy^Nf={aS-xXr|n-SI<@FUALT}2U5dAm?Vd7f@iJ6wxkswb&2J@vc`qFerhLw0%B27os=T3wN8J<94^xW@8UyGB{!>9Oob0Lm%fVa$)9()#fi~)
sdwO(tcs?8LEq;*4CY~<kzK^{*1zK;tI-rLGJ9o6^Mj5w6FT_?&Z8c%jLF@(XZ6w%>*+(2<(=iQ@awqxKN7GMXRi)ufmt7YGl%TSH?`|FG@>h0{d;IfSKjXNXq|G@`}8W~yjNkIJ$CNzGkyia3{_k`M4D9G>tAs+-Bn$-|F3G`v5vxHC+70Zj=WwtRQVJT8N}BsB9I%p#qO`C&pfhUyFt^eKL=rwPGHdxV{rt+Z?$PX0a8EjrA`^-HmykRK6EWJ&>;Q8h=w`I%a@;^wzBnw2Q?m=rc6TavYWp|gKIpNWmd~Ch0rJF;B)-Y?S`g2t^{h^Sk4L4s#6_WBPx?TU*PMP;qRoMRSzPf;Y~ClIb*U-8~Y~!cS|)vcYEe{5{!G~*YAMRhvOy66=Lmb2C<?F*ujWc7=B&Mnx&f7vbT#c{?3xW>^P_D#M$EtRANpU#kcIHAp_WEF=5E23=;4Th7Kn7`Dd*LP(26Eoq7Z(4j%TS@eeu@tp=<4wKgfRRZ6FH%YB5UKeYoFRKqJGk&`n>Gw?XVGasE~vQM{yfEojux}OlA<S~Pfo)U3Zue;*|G&sHVbVGm(f#snVS#&F4FQeI7f^*RY42&H2U&n$5w0cxiigUMsZo^NQW+i^WSxhGt9CAwE9dgG5&rVOqRmBCdfJMWlFqRiWH1`~V3cKqx%YU|3mw_G3XL&f`ks{CI&~R!7LG*n_?;+_{DOw_8(RSn-DJ0z*
0NINL%}535RVyL~#g#Pb?1(|c;gsv>yKPJiY#z(}RSJ==f>bpaS~&5(<+|moajGS;n2-H{l(s4Wqs|5VfZ0~(!3|@uWNENbT>lUB<mn2M0?mfppyqsn8tDSE4_<N9Zo?^VldNh$fZBFo^flI51jam!-5d(ZBc(asQ<rGVOxqFS?*hmQOWTWkB~4ALhdw23p%L3lRY^ykkRt22oqJ5)aPeKDWD@-mk$Eh});d}(N=yrk%_ja5oX$QJqzaURYJS&8@}Ir~zsTCI#CLlU?Rn-XuvHF(2GBuHv8J{GSvFtm{wx{LPWQMcHcs(KV-PmP&HKVf#1-l0i(DN;N{blH`p2jObe<LZ02hLMIst$RInxeFta`_3@=-B>-e_MBi%7&&L(03dxsu**IoPYa&ygon<hR0P69{c3W7+(Ii%+uKHZQtLNVRdqzM|23D7yrkSVf>{fezXt@|)ITKDd_f0s~Ns8T@-y?m}GGeA)<UdLbggFMoKRWV(*vvCVR`czxQ{p1NT{UK;^-ap3$uO0Rk&mrXCr<B%GkE#p_U!7<#jAj52q#XoTh=$C{ANU`2Qk&u4y4HSA_BjUPXN)jGH8OnrRz3yo(lzCs@SZi?_r>Ma<nu}9w&D#@kR%u&gRH)xJqSVP+`-@Rh>2<1&TjvR#ik6i)zd4-Bl$60k!R(s>s~~JHV=!i^<p>%_)PEqb{Rg<vo7~p9(Qj&pxsF{tZ7qF?@us?h
D#}N!zBk4?en(zXKT+NeT47{KA`nBW;TYv>6OPA5W&Nw~JV{i*b?<<ZCcM{|w7&NFyY0I%ONw=K#C<2DZ2a8R1(*F@IE@4(Ox4{j&#!v2y^d_WCK_$?j{)-bGyX<)JsGzkVGG$&8F4j>9vgEYs`D;q-iol|oZ&v?w4T(CDU5m4x~|1hj~^%+FILq`^CuS?OR$W$KY1cUn^QkLyMiDzeyR402a2>6oZl#El@dXtIjC7bM+!!<y$t2mUu(7{cs82#s|wyAYl>WqUSpUno@pnq4qLZJ(f)=^(d5-EfN%x+KfUHm)ASM5iQ>k4zKy!@yt*@13jelLsX}UuY6Bng?Mnj<ulD~-3pj`n(%Gv2!7~e`l0du^G5zHogyMXV(V~k#NOfXc&SHYYxO*HkFg5GLJid}8)9I*UeM}zufdhW&Df+jADZ)LX_XD>)^STqECjJt3pN}Z4ro%!FT6>py+r5$&;;M|#U9iDcfHDVBOaRxf<(ib78YGa?Q5a&Tc(-r=hvR125lLzo_mS}~`srEscg0Wl%*`H{Mu@^s^whW;lj2~=B2B3Njp!gn5$$gXOt@U8kp7B#l}t*MalTqObyo!6XD2a(ZNX0_6cwtSW`_hc5|V7-E9X~zU}iQIg@9x6KNrrC^kg`!=qD^cy`hFzV^TbSlUS)B8b?E;YF);uXKFV+i&;B+jjG0({Y9A+o;#P%)v|#Tc3iz6OB}G^pWgw7ONae%
FLe4D3$&d>7{hU~(vgelNT4R33HTFLcI+@%#VGQfpQ4p`$ifgEkKHWE&vGNzg)%{7F`laFt)GaJ2i0<XqvdO)VFF<c_Uw8?zylk^^%Tn{*Z{Q4!)gGoU!^q7*~Shz6Vdh}@|v#H32zow=r?l7QyoKVS{YH%88Mp_4xgW=Cb_-1*FQ@H=H4p<l1%>JNP<a-|Kubo2|kGuJz8K_oA?0p;CjEG>hb%@OYXk1MH}ddtQ6$=s#`!B+ur<T3gvy~`EytbhXrBRbVUxy;kMQo3f`|ptf>_wnLbF#B1(a!=4)F5!#oD6)Q@5!y>EB{hc7e}r$qT89T%X2^{(k{%~rARr+Jd;GNJ~qD}?t7RM|X7{Bqk~rZpIV{_&3Oja#}uKO;Bz-l^h8bN{LL^6Bc#$2pBhC&G;|!+@+HTA^7{UZc>}wlH?|48%f0mJ?+01zI+PjNSq~Q2gl3pQkN>BaKA8w-Zq0yxx^bM?MYR4ChY{E*Ah9SoPXM6aS|hKIFtG-$Cwh$XPUx=~MuBw3e`GOv@|m+2S)}2zc9FGYb39q(}o)Tej$-gsYNEY+k5{yE>49!b=DQOTdooC7cWQ;_^g+6H#bZqmR&l;Hpx{0i+Z|T~VvJsqj(YiO+A-7`&!`==yXi8OR&QtOyP`a@$j=HgW+!6i#9-V}Gi@K_90b!5WFHug)^ekil?gkL77keiIq(h!mR@9hjBA+kBPs?9v}v%6Dzd%vUo;
VL6U9F$kh7*!5G#-_=LZzmuKyPr9aI+9u(Np)Ny@U&rP@sF3DlhRR8%6en<Uni(92*qI;pBkQVh^}Af%@wc%cOy}BHga>s&Db9KXAC}m<7cG(irKVm_z&hr~5qjvg25-86994XUX8fS-wiO;(JsXLfA<a98<WNa3B9XMk{^J&@@5p6}w^uRk#tjo4C>9jfVFRV;iKgtR3Lt_0$=t<FM#2FBCew%Tck?%N=>FgwqqtLFaDYrQ?qt5RY8Zgyo?u_{X6VeGULj0ayq!``ICr)pXeN>KsBM{*I4mP(sG<@>gu}Bc&)4`Od_=+`I=c9Gi6N?3&W)jxPOqpYDhd4&%2dQ006n-E7A-Y?^7=Bsc$oi;jPum#7LXZJ5e4dwHrbK$oF=?@HU=Eore1``2(mQD)d?92-z1Ps-E2h+JO8#1Ox$2hy4&iOuT;80`3ln;VfFTnu}b@Vqj8rMJPOuDVhn%DlEtc|`?WpJm=YHGfnYfPT{8-+vsx#>#y9_x20-2h%ezLfh7Z%_&@LeTzwiWQc*Fihb*ULA_K9$ADUq#!4yA#?%fDxG?vHz%-U}O!k_DV!0jgixh@mGhgZ)@MHug4de$wONq+DhDB~IW+a+m-SRw*>^*qSkdB0;q>j*2et(_*?o&2Dw>!y}1DPv}5&C0-CoUq7BUbns|Ah4fC$N(e76No789-(y*E&qkl2gm9sQoC985O0>WVTzmul=~YEHYv9|t
1v>)RnE(33sn<=sBU>*0<A*PNbRTYzNf7dAsfSroU^OT}C-ThlA<7sgQg6a9Ds7H$%B@!lnKxXaxr%twq~r?`BH>}P^d~RNwr4f+S>B2`ot2OHUwnp8+R|9fL!<gkEX1hn>8ZctSX!$Y3R_-D!g5G&HZ*ql#K3Qb-PoBUDz%sMIWj9Jr{-fOc5+3N0BSdOWcK|nS8N>;`Vb^eFu$>J=gVHm#~6mccNl9wG=G(<Ic_I-V{DoQ2+=$LZ5^q57PNE*;%FNX1$CX+Lp5F1Ei8i7=D(U<6oVYD7|E=xKw-@w^QuO?A0bRCEjz2=cqFiA!o5QI8%Z(hi;+PjK6GjG^EC?+ylR7^7;U0-Hy*lps5yl+AAuH>AZF=s((gVjl>BDYr17Mz-iN;Uzu1u2%-94+^zE#Pli;HvBHY~Aj7NvYi|+p50IMz-5;2vSmt63vi_2E3z^3ghCQ-Sw_N=qF7!Hm*&yGamG~%u3oFRna!`AmVeg2iD+YTR;UWpP{pek7|H`d1>e-3AWUQF-ss&7`33V%s6xcMC-(5PEUS?ULd@X8++NA!N~yA2-uC<GukyI0C>zHPY~Hd;@TLy+^NWA~FWAatQ2!MV_lKegUR;P?JyEgaJJOAlzCpKLwiw3PK3oB_@3?wD~N5L+ceZ<(5U{EzUiN>jHHSDGnPC9j}FXD<BrD3oZ!OIhvNJpDgbq#q)bV8{rzQ`QkHkj9nDvQsy(FhH1$
Z<~Ypo)*837>|t&fM6+@lkr-xk_YJCVae}%nzX>qG<gi?mzr&1b$&&3#<U9n#X70DW7KTNlT75(UE#@v%g+)QNBdB9kdY9gEfix=l6i=^Ak~3~Vu288kkzv5nD*jezhW6s<Nh~_=>Y5U2tGfjdi{ZN);p0d3Y&nD4qJg2SqjUBv@7Gz&<HHLI0o%6^A8XSd%1Y=R7!ol=}9@ZOm(okLZJ=(L?mLjY{4L0yovNRy97Y=x{mpcrS`iikV_~UpB{d7Bp-lXGOAnuyIu3HdP5LVqNK}Wlr{LR>;0~6xZ>HX7QwUahBNf`anQ%hi%SV!mhm|S)e4qnz)b&IA$DkL@uenZPNIBRsE}omI3Z^Kzyr?8f|nFnxd76*NkZX@2=!7R;MuU^vn-avgt%T8iIj*;vBq7fkzY~)T(30QahVP{eT#%In3_}y*FHw|J=JIfC$Qk-f5gGdx=ZJ2Z+t?n5clP`mEpL56q|4JI3V{WK5w?GUjQKk^xsnrL|pQd>Sj+CqNP8WAM56x#l64L$Q_2DXtkJNS$`s`XGZ>SQ0cg5!SajOxbr7`n6m-KT3@TO|L8_Uu4e%nAO^kS4fsP|W#VK$xxN0o;5+OK81aj$PO<k@UeV(MC65r9S)Rk_1g~TNfghW}1QSo2#X;hWG-?{A^kwVV+?V+VYec>EMpng2LC!aje6DEjPPSSV_?(e7yx<^Tszc@qJD6%Ex&KJq<EGtNlUvMP
2u=WKUF8VktZvaCZBFxNI`(En5FojGX*3*0lVL)sah<pHbcmgCNwwQvR;Jxf#tn2x{+p1wO)>*OrTy+8mjO}<A}(A3l<H)eCTs47^dDJ76zur=U%E#^E+4?vWvnPgt?dMPea=2kK5WOrKYzfIcd?qbK8XswdSxH&zbTP<oS!%1r*H!ljpkMIjGy?BJKiF)(a!k2<phA8R0!nr6RUwYeDlhl+lEWF{chp%LYR{&&ex7|lZ%2@NL4479@-LU4<3O7WoLS7u(Os`Hon5v>y3oE51W4+jQ;Kv$E0&R#ad`!aGk@KbZk}~3@RDiaIf+7X9bS20_l8wYm^4DMx*iv_hBX6-(C`!u<`d07+z2`#yWOVsHp|D(o!;#lEL0cb;CYyRY0@<?O<jMh+}<w4I9-1u=3XqdAtYJ+N3E8W^v=lOj4vw8@=X4(N|fjx`j;4L{nGh===)qaEZE&lNg~q1z2?<m=}iW4}cguWRGOq1L{pYM#b@^?=09WhC=ni3Z{BR{SSIAr$+NfUl}w?K15xstB4`5eypXaZAc$>ql>lpiAQ<}->}&XbydLG*m+~6e><KNUy2QvD`_)}n0^~0yk-mrxNn16l}iw^%Z#pD8UV7Tg31V*w3G(wkgIx3ya3550i1my7mR2iRd4zCoJy+&%6KjIcy0`_Pv}2oZ7)!bMb3OA_*IVgS>-r~fb#)4)P~ZuwTj`6=62+-uKjU-0FM#H`0}Rj
XR1Y<jhDd99|r6Jj@^Ov-)?lB{g(<3`|DQ3{gKn2o=L;XMH;?UEWTU8tKWXBS;c@ut5k_bt@VSPF1VdqXf5BJ3gxk>@6uwNjeulfA%XWh3gjGUvGG18>`^L`u?e79P-egPw=dSp(7m6>j=wo5O{2ChYGu;!$~gT=dj&BW;!@k^ga<Y^#j)MCqf`NNp(UK>yT1udOj3s)==DViZ+g=t5dHmJtMp*4jiqWI@1~<wZT(RYaVha*&Qb#pky9qrz>8OAgr&P09(bsQhvXAv^CeNG8)>X8WsRKrWC@0cJl(Wpu0~4@kM%VjjEC;FD}YCltVP(fS!hBgWIpA?)gm)AGS(Bo=)UaC{p+&S51dkE>Z&S?`f?uMB-ILIq)b?O>COPwrm5CzRpC1A(7g#dF=boWOpD_1E51iLO6Iu##UPgX9+sBWo!E*Kt|^3v_3W1gscmjditG8nxC#-o7lANC)AF$NlizLQxo6wq5SiHH6ak<VWQ~jGu6B?K$%T4!8ohJpoF6YLJo#r$$b-&!By?NT@nTJ^>koiumg|6$XZtS#av1!G|1&^TiXz#?ACLunGl~bCPIPgVhx};3+1HoAPct|$P!H*uEH|}|fT5)m<?0hVCFCMRJ|lJ^kx{pwzqYXwNwE171na^J-IRP`(-;e~mE{5$IJq^tKGMN|H|NpYZwwf{ig&k*yWv=25GR&N?LwSg-Tm!9M*HmZH}kO@Frk?AKrrvY
9={FJ?{_i}FC+O+RoX<EX;nDYNn%$wJmbU0bdi7QzLRqEiMX+Xz$e$Cp4@9OFQ%cKt`)wZ7bd~WLFopzv`yTW6(&_T{V*?t-VIb6FMdrrm@-3V6(Cmh$AX2+d)dUTru`E<Sr;tJt!UVW98eTjKyHvEkY32*Dcm+)$P5T1p0!v^q?4z><i(~&c0_jEVsT=z9?Izomlz%wj&Yecrx3;~%z$#6T=Jamw;CG;1x>gGx<km{t@3A^KMAQQS1t37ClMyMNigRXjx9*hr80Mt>aQ;30{qyoHf!jRO*SK;=PW$b1mhwG1&o{VKe!C0<vod%g3Fd?{{lt~$9=m68Shx?;YXG395hCEv<ztmm>{DN)W^F|(#{~>*Q&!wOyt1}c<dYA4Xs`*RiAqCG%4!1op;=0{r49*>^2~Y2Fn^>EhO7?f^%&a8yYKQ+gzsF+0lBiCrb3(k_{YaykL?aNHIxoN~<WYI8inllR73%J(UxAc*Q%U4I(&JbiVsN%tBBBLn*Yl#MHVJzyB;Wt(!XWyx2v>pI~rtrsk9yf?@-o@z7!VT1U54I^kh6*IE*?q(23!P_G??j3Wgu1Q&=*ERcCuI5=dWPK#5e$7My!2AxX?$rG+&aAP9Mim3k7HIk*Q1I8eb#`8Pi{xJQ6@xOMw9@^k_a~}3xi~#NN%IIMz(=<aK4;$yK<Xvh)y`ArGnd`a<cqE=?m6;S<JhNd)`VcpJjn>IMebP=s
XYH<5vI)#k@|W;dmlJuvb?tdVVk<`Lx?qiULh`1+pLIUJ0Y(e35(E=?J#vWaiJR@u4YEcC{!C-rVHy%9P8IR;OY^KnWNr=u(3rmvK0f(|++46wo>U}5)A>Q4<O+$1FUFsKFgh}0nXLYJ;{)n6TGL~tQYLNx79Is%d;T@*eg*c4?$Q%R!B-`g*rTk;Jvw9#*n+QJ%6K{?=>WhE+~6w$0ad{f<%s3xA>#ox7<_0k^HB2|e<x>hJ>6e`n@rgiL{CG!Eg<l9Jd1ZN$+?M`lH$li_;>hY52llaBr;4XI;Ie@ZJ|9f9F*20F4~IiNUI0`av-14Py*9H7aogtJqnYtt2Pf@;fQ-tUqlL<`NGPJuM4V(<6Rx%P=lLhk<aL`^Bn-eEe{k!$E%E_#d%-77;99dQ$JxXmLywHjN?uCEsB`xW*qjwPk|x4JQCR@4Trf4$EE8Mc=amaF+ei5G|wq819iDN;AT;3UHQlll$wMVCDB$oz%C>3VJueK=z!oMf@nS{Q=yh?6lPn%2+H={v5+ki!OW>I8B^>=hu-Osa+njTX5NnEvo-8}Qoo!{tvJ_C6TQ`J)-kVP4PgAg3%Z5d`*|rHHxh5k2t@(E^JS_WDwEcKOa{R#_vJ*y`<sI^eED%++;=OEFmUGMrIHH#@CvAJ+34e{Z#U#N!N+{I)`B9N@iE!3A$0}Imx#7hX2I!RW@9#tRU>8#!zKp>=FEpMGlEki>Ag~S
9K38_8ht(VYn^}`<SC6O+My|z^DH|x>cwkNiWoA6Y1mPnXH-)q8C#a5Eb?|iV-Zk;Y}(8}$L!@WNNh~3ag3KJr`hTAW1$4dA$I}|^MRp%!oOs2>E~UZENVRgy&N}=@o0fQ{L>;)z0aHnNF<xc2=JTr2IdXnXC(Wi{0>^Y_4fypP0!dY<-Phnlf_=c3KcQdk(xxaWX08vbnRz#5Mf<6?gIDFwJ?<fQU4YO7e=pn#+AIDB)`4htA0mZx6YAPOjR6Uyk*6gSglHFf;<ZR4diqlc+PYli%C){CzdfX(+5{CXlk)-Ix_gme(Ms!xZLR1tE@qddojX^;#q&c=C2FFDt)n%bYG{Qlf(ndX4EtH`|Gzj>YFwTfC2nA?OYxtU5GfC#;!K77mNz!^EyMn<{^Xw&tEU>E7AE-pXdpzJSjU<EMQP%;W$K?MPupaWqnW*$+te-kZgr8h;Xkpbh-zTwH01TOe$MkgLz@fu_U|T67yI)A4<=@B*0G7C903KRpm@8swVt|1={LOfoY9v5K6`sjJLq9sg-2Lfp2KBC(H;0YPK_^v}cVNgvthFC>K4q5fZzee+|b?&HMNoevM9WarzBfQz-AfKLun^7T`fsCU&=I$NO#27^^w{uQo)I#(7@DjhWEc0&_)4{32KhrdT^}VwA&FnC<|Q3WVzC1`E%Ls5=_|2if-0!x}X%5E|fGxyx|*_=e=y^L5@s`?BipnGFTCPM0y|
EIswyW#8TkwB#-Dd1_zxr$hRHD_d0E#BV)x2wK*hNf<xg$Z6Tc!;R~{{~YbF^CK9y-TXmv&Txnd^Kbd!)5%fDp9GUWX%wEx)U8WR%!PM6shoqvGp6FU&JQB7%#Dy(s>T40`WqM_Ly1diZ@O<;JdT994;)zsv7&Y@;{SN9u=OQ2c9r1Ez#g9jfXcWI>$w#=$g2t;v|6%);S$!Vt&gis)8JaFK~s*We`+{p`WZ;DjA`QWS9Ty!;Sa@iVaXLE^8?c?5kjuTFYVY|3i^77D!}xvAd2((KC-1d%A5MEe&^X|lj!(Z@2zB{%{W2QY@u%B5M9^M{O-R)b`UL2>~jjr{KH@;sYi%ZctfZe#ZdB520a>#wnF$%jhEpc^f_S7$9%{GSA=6ffc@qs@U-+fBhcckqbSd(00`%CbLE?<A|aa&k8m+obYUrAco2df;4^nZWF$SC3(V3sw5lOQVo5G#Oi3>>7PZ>%Eejxzwh&c<o;*v;B6LA>Cu-J0&m~q2D483IJd)3>6#TysH^;G`ft;UKJ#CUTtN^j&dd|Kxe@qchO<1ovQ~!XE+(zTfBUxfR<I9O>&^$!OG^x<BifErmlJtLz0F+}j&;7>bH%B?^oc1;|@)ngk9%D%`WLvowWz=<0SQOV<)FplJqV8^}R-cP0N4aHkEv-Ew-BmcuqQg%GeNmoD0<hW?SdJC;aw+H<H*gBa8DJJ42VNsGS(0O`5waQz5C#$9
i@iC;IoG1)w#ilFr-^#%M@8)n(OV=#KsU|Wt`7~UT|!Gru!GkfZ=4u}lGb3=78j@vo8NF<TW?hnpdlrqQe&f#Db!pLl1H5*QXBoak|a1EiJECm9G&_DY)CqmjRZCBk1_AaMNT4z=xWzR)h<x*@z@=9?FBIE){l|97FycaI>^`U^(ivW>QYp#Z(+yVInDb)Bqo4Q9<hN^>B7#$XT*}iQ0|IC6Zax?i`{yvv%E)?u2jEh`lu0GD-6#TI_V!vT{o|7?5h`ZfT#6Vo2olZ9=E1rM9@*(#w6D5vHhgExQ8TI*f`9c&hMW}1!2mq^Np!daHYp!<PGhSCW+Ah55JX5;z^UT1Dhg04Nj<N+$II>=FyEV*Cp!*QYXS`S_DpHSjEB8N4d=Zp3ralvai&!4p#0U3c|8$=rL_+*dA<nbbyWS!RQj1r+E-E3pVG`;&uMYL-CiS3{iH*$91H<%DDQpjpj1)eo!cuc+9BCTtBL#fDZP~(|3U}KICttb(6WRTz;)cI!50Q>g1{^MqSc07IlI{;S40cW)_7^BJd0kI+V@mE}=#K@2w^CJ+8ON-tY9&$#=06%Q0ni{d1i8#apW!KjOJ(th*DyqGn2tW<d{di=9*hNIhv%8;~P(w)?j9qYRup5G##KD9FGH)}J-_$xv?j<1hHHZ0*3FN7djwk2g$-Ao_0e-aHi~Knlbt)7~~c2n(g;u8z%lH2a3C;A-}t9*X{T&c5Xh
m_TNevjNgCxtmMw7n=Of-RUHGc>ol4Ygb)vol<U^ejv(AnQVoQ@XjIfprS36YaCK00M1cq6&a`YC&cDas+eQ{J`T3s_1}UY*8^xdf7-%RISsid=BZpXgJT!J8bYYJe{elA<I+euz^3HrH2U0o1v}z(_!h)qF<hAO9Yww{5Wi;z^Vnugyo&(}3y_fagb91pdgF*4a>e*YLv^C}z|@EX4-aI*diz>iT+PBlQ2w+{_Ru+vV9pD^W73Pl;bS(r)XuI5fw>}D2W``+fjx-?>c2^lE=(NHYCtmybpBNF%C)!!EouBqRR&i3IAU2~xWO+@TuO%M%Hh5Gp{`dpk>%ev3L;Tl5;hoHqRfn{!y&ZB%t|J->)S7f*6B(*-?9>ZKf~liuiVBXLgv~8eBtK>nwuPogJj(T>iPS!boh2*La6w>Pgfm1swi8qgg{|!x}N`X$Ma_<?DBG4A||$9uw@(x6m+XHSkmx31U7S6@D`=on@#FqZ2=)Q8-5*Fq<kUQty{tH0#W*j3fJB@)G}!+icD<(nj?cSq{p2iF?}F&iM6~8o3GptuLLcON+RZxwS7&ddMPu{Oy$PdGz8+dtBIYd@f{}O1x2wAzg>EzpqKb#oJ+Pr`BTz#B2T%js^CORR)8c8s+bzp%;#{+J3}%$+ET69FzFe@<qZwRDE*7>i@MWRlOve#N<mAGP%Vb$M5f;f3xp8X&b|seDIU<~YvADa!0;ZFvM~7&
Wt59#p9S>J0Y`jef?@-lUB^nj0#hOPD-MBMy+FCP_<K)I4m#0nREkVM-A~g|I2fAf-JFnf_c<C64S+QQf%Z4O>!*PnV7KRzI-uP{so(9P<m1>jal#W32Qkj-raqHQI&;upB@QdesLwK2qy>cOMEl1D2bbjo<LaGGScP>LpmPZWEc%yJ8esVdk~|=K#>N69hifs1V1Mu~bJvSHvUO$b6!BS!neA!?)5ZSVo$>vrUNfW(svlj%P`C`|MxC%}lxQl9N8E`fo3v;yo~wtRX#n5dK|hADvG5uqMXYo7*<3^qm+jjf*osX3QAN(E!10pwcS;JO)Wdsq7H!o^ac#<nJn7;Ac6BFgrjrbM9uo&pGCc+g;Zrc2TKK0L1W7Ds3tY}!m;u>H{|;bQ4-9|bUz1|UUZY|+00vYL1KU&=e9O(55_9;EJ?Gq|TR>?jn=-0XIIewJuHKe_)@xZqVnJS9yHz`9J~G7$L$WLoD}mK+i8zT4NEDsRQBRo<Fo+hTu8p(qjdsBG-$bF*W9&n2l|j_8w||`Z?>F4-VNo2s%Mar!Y-6(qq$$h%L6G17Z$e#Szk>fthzah5TjY58W6^qzY&BIFW@aZ(;rP=IItV1;2QlOP`Bsf6ARSL)IA&}6KSR^%fKmR>YM9!phgzF5Y_&)J*R_4e9PuWk6bvqebOUXLn-a<ZrgtQnULZm$->KvY_o)Rh%Wq<nn+t|9IDEdNCLMZRmVJMq
?Mby(S}nVcOE`E9);NBH=;Eh8gcjz^xylH5Ws&%xA3#MUQHH(0ec$wFKiwyz`A83eGean_E;sOx|21Ap&SPZGi0a?eo39{##_}@67vrQGHU{g)>5_7XbtEVtSRv(`au47pqR;Jlp^@VCazCDe#*K3gf}%K*Rmx>^mky`;FSx{7kv98onR~#!F)nfpf}JKyYHYA`!Z@;#-N{gh2Y}jLo|n$oPn%dCQ@c;Pywc6G#fK0|4itn{YdYjTTwoiMOVky$m3C5Xzd@Gi735Si4iXRAGlxa`yp6Ko2#{RF14#K)rbWVV{E)CLK54*sz^x?}w%II>5JP}w-9<kYoX62~{g>HFOfzZ{;6rRW<p|c)3vPy6pXiob>ti3YFhAV2#%e-~0|e}5eW<(*9hagJ8jsA3Fv3<knEXdkquVwQaB}-hS(b(3?<V{&Qey0d@M6?!x0%V|3VP_$t>(f<ZRuyih<{EMKz0bCQ*<gZT&-kg-!d-(JQZ1~)ukiLhEfvIFCKb#$Phu|N4puN$V4?D|GflMqU{osgS02FevZGt+`3Ngtg1J0aGDF<=sYI(nC!eS(GJe9WoHtR>86dE?crwW#rpj@Zvl#7?jMF65LMyc<k>^ws|nOa9zxN!(9;YkCDRy1k=>_dD9Xq`^&x3|ADZM>VFH!iuFx2WxX$7!`v)+Gs4e%!9yc9jy4VsxpTgeX0(mt~7ZKGH!u6Qo&}DSiuurZ=#jBh~
80$CUe-opu>?{_$pCus2P>RucXlb?A+-`{@R2x=VOq=sB+Obcw*pw+zB8^~CsOBe4_zE4CtAr)pPzKINWu`8Ljy*F=6t}W#GIAhaO=)~)mh%>0Xr`u7zACGL4UzRnAGfe!^|N4@m+V7+`$FXMl~w?BxcX!2j(iHYMoVZ!sER;u1%bPt(8BeI`M(EB_l%~8KIMGAMgFL0=mAj<t+Bc6mc7jHAiWRg#U4uC2I#~)b6tR0eTnpgnmdfwFe8pC?5uHNe)l=}YXC$_NNkQf-ksCxz6TN)1$U~j$^iPp{Mgl}C7}<#`ev1Hx47%M^!{HEP_R;M*p{qlywIPmiU-=#V>=soT3!Ne58`~dfLjcBWw&V1aY%NktPLl4QGoF!33E)vIWLty1Ya6WHZr=3_I-BO4mlkIky5k=?4?BI<J^RW9*!C03WcRRYe%^1`HKXR5D<=S&G>iia!YF;qoAirgmG!}@QfVzkvlij8{5>ccTS#8qFpdbGDVqgpFkl1{kKG-uh~9C+}?^5UZWU`E3D?}vAVobF(4G@ete0Lo9hsidtxguG@!5~yAtWP4sLafP<$E%o)Z$Vwvcd-E*Sbkt%yuO@Mqa%F*VaMy5jYhLUPP3Wbj$%2=`*e<J8TeZj_YOPpk;q@9;P&n2zy1ByHTliM8ml_R6T30vm%=e0dayaYDzAG9yrS$Ybd7O0JJhDI8BRPx~1p@GVvdU*11EaHp}kRD<h^
_*ruB*D#>cNxk((cHLNTj2z~aJ3K)Vrlzh={W7u#LQ@ynx(lCCJ6JK%+ekYt^X!)0l^wFWHzs2r1-KG9Q-B;pUZD2%`}FoAG`r6MsS(qP#szs=N!!L?+uo<e&{I3Q$3F9_L0B%L&0Qu9m()aMEM-_x9;T}yD}hP+x_AZ>npw6{-JccdCe*R;g6n~p%k-Juai>uaWuHSRQ#`U*Ix=kDAh@!p-MF^Zs2Y5sxXd4dc;7AvY@Uw->wLCKI3w|{;CxzL(uTVwv2V`hZ6I&vnlQSve04dd04daAc2hjw)+-Qgv(U=bz&B6BMMxW9Dz@jVgxB=-m4`kf4JN5x;zQG`>m?2Grm;hI*ZIMSi(vSl@zORv8?w0Xs?7_pjo9E*+M)yFNnT~-gHx<HB;no+)^tph?3SKY>V1TE@lT)j`p<7M)Dd!kb8W%b5<msI!>jgWR|TFF6#d(%>ye=zyXq+!I?VW4;v^ttoM+8AVKjJWWVBws=6EJ-GMAKL`aDp2uC<x@!*r#VLoqwcxU9-JKwh;VTpS5dlFciO3TOD!RBcRRH6T1`hYc`2!s)Tl^NERIdHIfgj|PHEB$O?66=Cok1B}x)yedQ+e0YDmjQUl)4cUOfO&gUab5T&**+eaR=u&Q)U!Z?C)JGHXYl5rJt-s$G6gni`!ss4bA$m=D+0YNZx6*a2Zao_Wm7(*7LI%<D@=0#hPhc3PJ>9%{SAzbv?T|T(HkuaO
Ya()NrUi#O(VRUvKsuOzH3Qi{U$^E#5&>fT-I(&iJk{dSp2oZUZNl8Qn7E{qCa3T`O6H2-^ZALJM-yK&_?KC`{;!qi!+$MmD(s6`3dbg6tFnt8POb?RgF}D<Us|pk<*FSR_`HHZ4)B`upGydJ;+felC>H`=E(t{uSZ=E^Dt%w%E&QHkf^f}PP(5R#E2j(YF|kh_L%6PwOijg|c^!_6-D<n3V=shyvzr3kP1*IM-*+5cG^9b6D?;M;8L_=fiEyia&btgG%M(%M0Gkp%NN@6??7iGiI&)XoZg@n?nUYNq0^);JmjFn3)}!EYN|s@}Dk&&Z!@?CBFjglwV&7O2rrj9MKJkcW=;hBl3>CSLo;De&#$XeeoPy1m+rX7vZZK7L&E#E_V+)?o*JM>6pK_kAhYfAIAXj9J<<->%p#9k9;ufJJo4TVj((jBye5Kb<KBpdZ!4Iyv#*_r_>G?DOqE$jF__r63eZ`OEK=yXE(ZgdS^%D%Lt+bE*D(F8%^?!5K`C&AxMV#BLhJG-Qx{?E^)@eFNs?|8tRxY?(7Gh;J150%yYpna0>S6raRXFZsjoSS#RcIy}9cwkvi|vQHlo=gEr>$nG`OQ@HSZFGzE+?i5>CTC6XF!;|Qe~NvC3d0x(@qi1Q!_cI4`VxfX)6qL=w>atVSdjtcuyYfIftGZ_~78=e_JDC+u1?tYI9+mG56#9BpDjTG5j;sA$n%M=IadUn^yTO
T%dSwTceMB8COX9NNTFMBWWyk2y^8NF9nce`*Q7fW#D^!)_@tJ=wO&%WATPCQyLo56NI31y0;~9v66FfhRI<@oeBEb=~D~BIf`_P8^wbnIiHlS4>1aA1reTb7G$j586c`6*H%Wa)Opdk_lSvg^}C%Up*qLDNl~(X?Aryl1DwG5g}t;);R{o^-EDjWBLyM-Q^M1Ju){gD`(HBU@K+AA5np{#(fzJwDCi<ZrE{SxpmESGL8^6JrqN-nz&iv06ZKQ~-XV=1dT@FlptA+Qj|WcBgdWTBUro!1iV-a-<m$PU3ThlrJw$dHP*qS_GEt<m4z8mY@y#_v38}i9&cb<?23;^#CA?zrP$cwf0OeUFjh12;%eIYqi-g}1Xsq<VG8Yjo&!zvnL*%E!i^di=C^7QLubgl^eavFDOK1C_bv!23tL<lDk?8TI?EYCCHp>z3hZs8J_z*tb8!lDvt}_+JV8HZTzRoqdIx-3CPp!WUhcBFakeT6=7+w{t?Cd|ljof^I31GcZH8vUWmaXn;+HhX(5Y8wys#Oiaq@kM9h4GVbt6L8<==p?VuDD#%Qzt+JA|=k{DQM-HWf0w4v8sK;<+jcCcHmjuC-G^C_!XM`5p)S?e}Z&*Eq%}JZ(;3`TPv`2PFw9Xe|FgdC@?0j#04~Bk%rpiv?JA{a~<Gb{!>Ri3(HXGE>%&9td`x)w>N_^NfDiJK8IoM%P+N*>Sgk>KRzrY5&V^a
PCz49Yn!(FzPW{>0;xEa+7LS8<v-BUKF4kwvv68pPQ@C>5ss@#h$zICSQAE^b_%;(Cdgc>t6(8aB&@1tnB&_0AUZ>fvcn%7%{`K&tbP=@WA<Z_otVU&bQD^{z$!ew2h-NLO*H#v{=uWBwpTFc*ffRQd|%FpfY**U-T|eN&PMM(>ZWd9rmL>;vDt`HKCTOIH1bf8D*(Qj9J5X1&HA}U(DUSe^r$W)ZgY6GdXaZph)sEp6P|7)fR70`aQxYsEyzF#qX%;p`$o^P`ANojN4{Kv;Aq+nyCQ`xST2gH?y~z1TM(!6Z){URsqD=+{hUbU!E?D=fDxCArmn|rI;CGz2Qkq(e)+`BN|Lg9oCz397!+4ovwQV**+IcUS?$C5(Z(@B0L+TeB}D@rcsr==A>u}y4AuDRvUTgm{9x5!;r&O=*XQ=QqWAh~V0Kx2{5-pR&BXzEpLB8(+PYx1BD?@xlZC(smMY~Y?hu&(9OIq-qkLI{r8`9(6m5&g$nv|ME)tWfEo8y?{3na(5D*Ayi*2w0#*>gV&R3ka`^Qt0ma`V<&;PvT*ERR)*DurdBD%I%C^gbn8WR-?YeM2C2VXx#?%AmTH{GlVF{x3HZm|GS1<{X^6vF?`b{eX|($ra6t+7L;s$_*>db7tw`?<|ALFY+F^6I)Q(mjwF|NFiPIDFH0=Gss8J1`E|b2^@(CJ%<H>r@}|@Ph?E=tS}JvR{p;e9oL!+jo%a
g!=VySr2E?$r7~W305`qIH6@Hq0t*2?g;2E5$q=3T65HOQU;1+0<W@+@G<0WXUg)~0u@9$-TlENk>`{eOm$)2MBg2tnR1Rg^CJtcYb@Zj@KEaV6ShSel>6E={1EArUkoz9;cUb|;u90(9Ao%6=AIhcD<NXNJJ&2maBY1yaN>}D@IrK5#g`&1SKm5;C?D(Du#z-di(r##WPFRr6KbXk$KFX($7ChD9jiaSzQXW(do_Is+s4KeE)GT`dccL`rP+bO>vmjPGHqNyG{;)IL3R_G`<;0MqU?*yjr+cAH!eFKE4hx$`~e@DI~9&<e5`#A0g)WBzHA~5v0LY}!%?u=EGd<o(I8NgyJhS1yj8cxPkm~3x^_aI+hoN~No4|dv3?cko$(s@z`AX(GetKUXYu)oR2h)QcO2}ViYAt7XHnu<pHi-1PHmh7T;U4>KtWzMU;)u;Dvt=eKKn{US>1dzF+ZN?!%wyBV6uNETP<oy3FB!fFKU}rCU2Ij>h!5-Y+u!P7zCiFUo6?+J&&(vhj_zaC9O{DAJ&FcyN1&HRrxS~VHys_qts*=+)aJ0pL-d9+Jcs_NR(WlLaCw#OxRlDrqmcA3N)E##0XdV47a@1v(SaXKy=8hV~%mD7@2M1wZ-7av9?lvh_OWUf&G`JGw=Iptwx}E;U3<t4AO4ah7ER@aCnoEA$t_!X&yomBoWj&apaR+p`ql^1oQVDyg)sO8q2^0{YBmg
_|?=0<tLQ$yomJj#8cGxOk#FUh|FIpOG5<QinGl6H{NyDuIrlHqL8XVxjHg#Dzx_%luI7=A-3(p!y6*W9<JVIG#|~VXFT^?P1b|b?bCDK>M6x5wV0fq!lRi-$ddB_7jot6BAI|C^OvpG@fbOY#rqcH?zJ-J_&HHb)HWL59=!LzChw{V?USqo<X%?YuS^XiYYvIotpBDHHz#_O-To_grv9!T@-tKEt_d9y1KSTKAY6Z~_UJk6OdITitW?G0PU0F#v92a3Xq{3Xb8PB0%a<E1eC$6uHGiQhYD(f|_eX;3=u*ejnH6&i_6mPsXzR0x?4w!^^P@MX;Cq|A)^<-Gh*~8t#pAF<ubF&Nyo`dyX;)<y9T2L`BGq@(UgIEWX>4Y9F1=Pu9{Cgd@RV?&1}R(rVOD<h{-T5h$mBkR?6i&YN|1$F{+_C~5Op%RpxyUdr6#5%E%z>x5OFnX)MZu6-=F!<jcKS+rB$9IOE0kyW#ArL)@1ho0x>xPt{zxI(gCbcOcLo@2Mj1>wgF<4$oKxS4l=x%_{HQ}xYn{SsEd&f|Ar@<JLA{%n6gO0H3LoSU}&VgRcEctK#?<=y4FBqHme_k*2>y>>fIi3+0$cHj=BHpsEA)JW8h73R3^)c%oVkOPzcn;<ZN`Y)h<n1%tS7;i^@h|@<ZCF|Jou^G#qrw7W$zfthD)RA_1N9jbS_ZT$h2;_aMNMRwSVFqwk6>jTRstTww7?
2dwjFu05@=H8s7@*sjW%Tbo}luhIpyMf;Q9=A)W<?Wa_04}%D`&%HC7(@Z@!bL6GpeZ$EhW-r@)Oi?z4_d5;T!JF#Fa+()@KxB!FXAg0Lj16hyA1%{(T63EWmad|`>As#Z>J4(Z)O~X(h6DIdgImxw<7xr8_P)7S1EH@mL7<ZR;vb>j0F_7)snWRP2`7Y1*{E!dnG&jD`_Z20g2C&k$B7a#P<wBs*BPB0IsW<wV9?If`*<$U)K7X8E6F=|RwK2)QH;<2;V8PQMWjmmF;JKDzck@ttW~T3N8M2RE7kUfag_RoK~na|gN>a|$^|_EVoaBLY^p1Jh^hI`R=hhxYLH(y4VMOls{z*{>8UtkjcodYLdhr>I)I`$6CA|d#Kr26@0pII&h-)<DwQsRp^NMNOf5e3iJi&nXY$nJBGFxVyyf6T8xHJZ(l3KA2BUTK?RfTcqOSr70fJFWZ4~+Mgkx`8rbK;Et^jp2iP#?P5Fsg)jQQAtPV77~O+l%1%C_HfNJa2?J)xxS$9=!!utf-$<<(ATgd=wLIT#jPe`5HidXCZ4eUrmjX&v6aPctwZv5JCJk1jk5yBs+YMhG9^XP=gghU20+B&YG$oY%IuXfVRlKyy%ClOJCi5;ROzWuKq=7=$9~f)Y#tC|$_*7f`~YE#jBW)eF<4oP@FWh1UO5g`Qv)=g5)u5;Z7cWB8yBGv*yAgIB%Fk`W3xWV~Z3%FGRA_GKw0
i>&7sxH6AZcBJ=KdN3JBqV5p(W~6gchMMr`xr-lQp)rN|LfK<Vj*lQ(n64qnE{uci*-+h)9d;O3-)UU%K?W^yvq>rEvUJRkPutnOB4l0j4gwwxlfF(Z<;H2g_J`K_y{jIHS1v~^nMdsGgaW=ESOh~_VD}u}QyK4#vK?t-`}@3~9*2CeegoGI^DpV)?4khKXY(6(CU8t;NhK}Y;#YEra_ti{6DCHnhZra;F@%D?=qdUhVU9fX={jhpB!(f%Tq#A5eIWO|&=<_i>Jq`a@<fCC8O*$%SvLaJEgUt<=?fz%zmN+w6d2%zT*QSq;YJ(McdH8M!6(d}%(HAhY^k;V-F+%$*J7O+;~%FsNH9g{LFJBQx*?)6urE7m|2yIC+`6UftRN7Zxu4{*{#E}g$YC?}yzwgc&7eI1$Wa}4|56z(Un)$5ExJpwp03XaL^2Oyne%#FSMw(nV`uat2R>Jm4EswaqDzSDLe1y1-8&q9&og(crqE*9&}F%r={{}x1VkLU*)Bl=DZ^bEGmsjkH`W9JJ0ZSHb9yh&8B?V+M7XaA(C8^X_Ctm(JR8)q{8)WC50jrkv_p^>9p2F3uz!pIy3J4GWLbJQat4(i<5g%CiEZ+ywEUXm7CQXD<+pyrbUm~8vNw4lQ!Oij9>RGaNb;lhY54I7cS*$fjBL_o4Lk5FUXXZY8a53+nP@<y`sXcZ{N+uBz}7icd|n-B4#NVCWA~KY+|-o1
P68E}1L=JThVebcKW0zxOQ*c^Z37)P2`OmIL^M2UEN^3RVL<V8=|VwAAFNy%?dB~JC=$m@^<R~m|CpH2q5r7>H5c#Z9xfo3jX58Zm`{(4pgfx8Nz9cIo_%{eA;hcYd)fLXVvD&oGgU{0O&hIe@d85=vx8D;^L>MBa_67n+U)jS+v&l}YbaK!^~#1^@i2j!jrSAzh5pE@A!idFg{<@Rhn7vLhWBAYfDr~=knP$ZB?>OYr9B$}OzCKtUZPAS?BDUqSYzGrX~e=q2|IEN{eTfp*s4q}cEMnf%!kEK3chR4f;QE!vj7f_Mk4CgMn{^mU7Bxn{d=VZIG;DY_bl)lIQp}6C_huYgZ~tm?E}x@PvSYn#K1mG(*2$$i_pA@h|XLN*@oIn_xsFG7rAV2gCHR7H`X&idgDBUg%~}7QETn8=za9x^;?An(yF(`N#mtG{&c3(poo@4+fxOu`QMF@l(On1Na$Ap@C|B3YR~)jsI<iJ10uzIYiLdvIz@Md7A0KDEFNdP!ktrmV#C=1ys^_?$rP<_2mindg*^f$X8V_HIcs2mpQK?fN8VlJMi$>UY+Y+D2RkxU*!B^7m+S)@Czn=un5?i@%F!Vam0hfr19c{Qr{56=VDUvC`N#wOqe&0(`P<X(5j7`TCt^k;Z(&AA58qVL<a#+((O?Fqo_X|7wMe1Qhosko2ay<;W-`S?YZR(>ds-{1I&_AaUS}i=<xDAPw`&P7
zPSiJ69Hoxk$+sknwjD;7xRzss?lkdV#_}fb<mR(MYg~PX>Na{oCTa0Zx2LLc??v}#3v9UAwQ{yQcn_Fruuz+G{qEyd}VA`N95*7la?wy)w{wwe{dc3zx1Ue^KBvouJ@+<MKO1coAU&ip#wT9{z2y>*<^Yj${B!kpt{M3F@F=$I|0`)9Km`@`4ej9JeQa?U7|q%J>nrn2rB8eOoNS3V||HU!bKd>q9_=I+v2n;d6I|F!A9L8E%H^yg+f$I?5On+!%bZ9^$@MLMwwz~T2B3+>Ti2gG##}VlBzSzA1zd(Un2xSrZg!J7!{%BK|la_)53w2j@Y3qnff?l_i0^?=w0Ozsg2X2Q=5U*j1eDxxjptKCzH9@uG{Wx%S748Z8%3`#N6El=uf}bKbyRKCAKx{?F;qX!K$!8mW2U<DoZk`X{?g3gWaV6$gTuW?zl=UQO-1sSkQP&tG70nS{UTN%g2e}HUu;xMAXn^y?cISW(i&a>C?5-iY$E*t>P6CP-`#h9O6}pW_krhLL`NMba(naoW+5l)I0*{PMq|Qawkn;MZiXoqWH7oi)_YlQTj%6PX}awGcL<n?5Fkt!+;wD8r}#7LmlKLk&@mK=&R|1$or<Ji!+37+d4qJn44cx1yfEP)nI=Qo7G^M!<*0e<T(krvI|uR=NIu{A&KVBp*fg;$$h%~vq60q=WsbpMo={nQ=<$xaryWufGe?``d~bCJc{`TmzmkV
!`nyuUGVJ0JUH(>w9qZ;SlX9Ngds=P##m4vy)W@7@qgbtjoE8933s+gLo@1yq{?&J-W~Z#;TjTw`WD=y_DW;07V+6FIbcLUoGdjPzw(~^P>}n{#MYf4LQ8pvnvn&|x2nnyLcSDdQ0!`n&QS7~v-JV`1QN!KR6(7QJ%}0>&(kq<(k7_;WUcx~Weh%1UwvOIP_B4o{!BnJs%pDqiA_31BdX~9EDz+XXt+1;=glvs?eony$D5syPnx^DRTWp5XPSSp9xi!(9Hu?4nQw~A(9mM`%#Z0Ez{zJr@k;SRJBk&zS#hB<g4GtBsx}6(|HrH{J5giUOuiYRqih#eG%|4;)VOo+wh6$R!+xPh%myBI=o}Th+8j}2RrjoEquw|4`wf!yJFWV1dGDtW{#g$&R{5}#@rLwJ`gLr|rZeN*HMzz%Z-{!Tm<hJ?dC;;i(jAz;_WoEQfmOl{5|F7%tHaSPB6H)%(n$J?OhLFerF)yaz>Zd6+1D#<24kTevskv*F7f!&`}VNnqU%(XhFGU{3>;4!JsJrq@0RUY4^LGsaJyyR>D~a-k|f^f3~sgKzX(M}HHVh8Irb0JVOIJ+Dr4RQrEyc}=$4%zZ$@%B&hA3z?|Q24a4D^4iDP65d)$Adq*Z4NK@7oi!UO{W#T9qJF8l2$;MjC7>&7NL7@wLqu`uV|TuKV+cDR3ouhGROh)-h_IRkva6|wYgS@Uid(!b(KDjE-jW8`_L
j5Cr?;?o=%IDg7}MkYM3ZC56jUL<tKUsDPcmEW>vI^<K~7}P;R9)CESZK18cQp)DSDJ(oy@kndHkd1JTC9>;Kiq${i36A9|7!2h0i{RBy7aot_aWP`ft_Jv{0{Q~~_pi<>c-3RdX<l9BrV!JMrnG8NQyRqF5rfDgdeTF<9!i&7D!?N1U;0lyby!lxa)~YuE?3AIYGilLpsr1HenaKe)C!wtpiLkAY*eA4=l)-lzn`}B58TBdGJ@^=gQ~#NH}MLCRt_xrZ)X#9R?wk*%{ScciXW&zkxGFbWjUx`VFeMb@=XQpO2=BJh6@rIi1?S98rnc~vSiBrVWc^Z3fWOBzVZOuvty+=bo&%IshSbAbNCy8Vq(1nrA?ud>AiR9bCtw(U9mgE+BG&i>DJwlp*Bmq-48C!-gg|ZDUQw_900+&(c~AD?H*#F^PGPDyWi`>#3IK*s`p_y2|61r5SWo1-s%n}4#Xud@Mbp1hpnW2T=;%$n9vRc3uZNszRH<ihE?_U9-)g~6F?uWdo6z|JNxIcl1cpzv>@$`bXHOfKlT#sF*ByjuHJP>IcU>v>X%cdEj8p-&HPRYR9vqC^uC%yRtTUReFGu?=%S7ek1}4Nbz~B~SoZVT0%HfR?5oFUg#K)32a;YmjHzY1_IoZ32pZurXn6BzvwxOY1SMG|w_>oTdqj%4I{olrp;PVr>dcfIRVe`cMgNpO%{HVJ6Gq5#Z?)Gd@WYNE
i;2X?1zxY*jMd+ckhyQbxU76dEU8gEsYPWna}t*a-)2@^;v%uvB&B0K{@1uuggayx?3aYgJg_BMR5|rgg5<TGlTlLt2`J26_L6wc>Hr%KlLLpUB(mUFthkzcF`m$m9#AL#U+nIYFfkyou#yz0%udoO9%}eLP(688u!ypgV){%8#F32<;Bae^O&kXqhi#GD9<<&fB;o}JoC(Y!>ya+J?D;_YJA8Y&J2<FH6f_oUuoc&|FaG}t{`I`42@it*3<Y*kv+vw3#*P*dt~Ic1uY7-a_Z8LoTW&xl0}js_c$S4AP5c<Q{FVxcvtO&v>OUYH&m5|``ATEodyn&f0reZA#+Hn<|9jG1#?oe$aPTAo4OKe)F{O&GGVaAeY!2dA_Cn7Bti)q`J9Z+-!)>BJ{1LB|kLCH=CXEY^P7G<qWTi?U2zzv_pX`h@knA}&;R;%>{vvPq!uN&+ZnXd(THpe4w9KQ(LqaH1*Vw~T&+89x^?~MSA?ACj28pt=uz78c_0pVJV^)`>sUO@0aV#zLys5T%>9&DQL#kD9D}h0~Ruw~KnQCR~xK|O@QBk=JD&{$HC}X9k4FiZM^D7HSEX_dzYU4YM|2z%qbms<|X;NbBtmF4)&JQ;(Km^oL41sfN2F54%_jG;7g0zGWQaOak75N(QSp+5Fr$w_i1gH#U%I6Fo@-I#|>o(Gc-<h%=+uvIBJ^1<G{e97?H(S1{K}Vw;c$rl(%-Qc&
3r0uN%=>(%@ldk8{~!mu5hM3MH;eK>2=j5Oi>Mx|dG)!PshZKT>%7eq(-56t)>TwYaT__!6mE3Om$l!m|4&gTR}I=kn^2KPHr>>To^sqEJh(rgapKTG_A#bZgx!vjkEE&<IPE67W7DHWLp5aBC??j4kqu`|goON%mu{h7>nYI)bES$5t2y<Hq}>>egJ`IZW53q>(24OGe0M{CgZ8?u99ffkNBc!0mUWg1{G8l>v*ChD2x3P2@uW&zgo1Bw#hkb2U=MYOp*U+M>P6er@&UN>)8<#QglCx^d@hg$K}tl^NnH08Q_+teDyR0OwJV6#mE{-U0lZ{ESH%WD9l*)VY0LteW+9g%LU>Q|@qhzdn|y{5m1FEuD!+~d3fYv|M*<4ED)iQIaD<2e64OK@3;f^IB1A~`pYGMyGZ0|^K#p~u1t1LkhPjVz&xuPIc=jBS=$&>Ps*liHdJu)bSu-B3&4dxAoGihi&aHZ+jkz(K!OT`QLhnAQ&h6k3*kwhw#HdeHA68YtdL}+=TP;Ge3;cvcBZ6r6uRdwT!v*0Sd%b|$^76iC!X&Cp6D(!~<US|dt!vwyMCC>I@U(1|bsX)vu#|z4>HkbRE>PTS8C-YrDFU20X{%z;r-?x-1^rZ3cFv)lT(89rvyY=315GOx*QV6o^7~sZe_ZO|Lx0W_0HLdi6E`mBK(=$byuThg{xC0kDB!%!JSN$;P?;U_H>Xj&ln~f`-?5?v
i_#_@Hkiuh3H%=aqIuedJ&yv!Hgi&LgH1hs=N=x%>7of`y_*2O35JZ|r4{*vxn6<bm*VAZ5#f6*xb{eNod&2!nn<uTENobd;GUqkY|Wh38<IIrO1;yLBUxe_6;_6-3LA#gG011#Y0m3g)AKl7_%~Ga%@wbqxfF6}<XrLOPs<N({m^@!)fl^KYT%3)<_Sz$-!VcE$#r@_*&T{*>+H?_FEoW)s-g6vPa-;(Oa1MZZfH4cv6k@8+ZzvArRE^`pG1>)0GHBC069h{qa7p)ww6s{*qNU8`*8D1R`JUJ$lomTTP7o>`KMLv1PORXNJUTph7@~Bh*uOyKlx_+t1Jc4#&OjbY@XJ!w)3p*U(I{G3;0y^A$<X|uVn}EM)#69h<JRaJ+VFYQQ!S@Z%~{2FkyC{|LYv^MYVCx%ai3`0y*{h4XApF(%o6t8Lw1$Tvk2;pLzPM6%CMU;V$tA?GX7kg^J1aW%7Xko%dhijr8r{+BRsEuYPM>?eHj8YRCj1fb{GUV~xnlELlhFuA}(m<kHu!AiOk!S1!;$QJ5WP;J#)SyX>1KY1PG#&9QYZ?vVZ+nf$&+F;uHHjr-lIWSJI0#@h!aHhv0tlTqg4M>X*ywscAN?}92^<SHoTVg6WA8^V7pDinYemFfO(pSyA#n*2GnD@=5=3~nv3cQ>O?mA2<>SEDYXb}sk`s)#`BV*&3(FX0HD4UDJ)JB@-v_Aw=g_qODKCh&$O
*!(TgvNj0-egFkv=6ECT@Ar>h)-=kMJ5sT6dkK7}819dZN=|RuNs1zmwn&>vF^<9gmLvazGz|^xfva;7R&{Dfjqd_8>&%%Gf$vn9Gil}k(YrzHP|l{d`Sw_FuIH-BeMKO@-dC{3WIKP?rBr<=VA}odK0@6@6j<Jb<a<v=a4Is_u4)Hes7IfFhkLIvGwZoy|EWvH6tU#t_Ce@1f1&UnhKd=a%`?Z1^u7{(wOPV*;t`NbI2K(UNFYAot%@ZXc3!<eW%Z_K+qhd4my`ffs7Ybn!O!FyO58{*6_Qaz%z@dVH7Cq9W<f^-_<)9%7=USxykcq22t8YsP6c$li&LZ{72qVlhQ<?w4lF@<H3Z&zP9kcRt=4n9X^sVEWXy1Q*W%nPI7txBMe#!#a=W(w`%~Ny9K)?`86|H&e4)sX_sSvRH8h4PTE^=Sgll7`Ku~H@EpzQ~w{hb$E>yRE6V7KADKrYh^gPujreC=_z~WkP^?`N?Zs%vwCb?r#0Y=6){l0aOfXh;C1Xif^U3PS6C%VPdzNcCsRdFA1GpP?6%u^4}6s5ypfR878F$kKypkDQv_pIufz0z&xf4X{p(7N2{=;seAh#2WEj~<WsCYJIxLqEq0N!(67A+i$Y@9Hdjva-#9G#H_r9?*@;yB_uF#MbF7*e=BUrP3$o2bZqd?5YS^rNNVw0he8)eC)>9+Qo;dl`bDI;D1{rBMl(lb0ZM;J&(i_Dh&P~
{r;gup*_|CXTl6bN1syVSI2PWDgJVCmj0DdN|Oj<GNZApQpyVd8i119QJBlI_Gmu6WvIV1;5LVaY=bKwHj4}rH4Ou;L@vqHIi$0iEu&P?fV!R&0|pR}n#?aW*Z%Rb5%GtgVnw82-wBTlV9B&oEna8%6F^GoJbckkHEV3&p&ETPQ8SEDO9fe*7gLW1AHDdU_ITRZAJ{;Kyoq(kL~ULSk6ZM+{Ok8Rn%5lf^1Yq&&|oJ2mu>z8b)fyczwolLA;OrcP{lzGY(<U(Dadq*?;5ORAPi_0!owcXM(O?9RTc`i0Y0x;w0|cn|NIHJXa8wOQ;McCtV^3Sm!g(hNWeTa;h~0oyQ+|0kT&Y}-$Cl9f_h<3#t|FwIwWx9iAu}bDtzvzsS^Y@@*;*xWyRj!B?RL7?_x1&eWtHMdw}`Y&{jXj;=|O*5$o4!PmFI~Ul*HOWrC9#KL`}~LR($1UJ(_|hV4rAry)=8&&Ot|fv4)~F|fgvvv4_j-vryQK(bpHWP2JjiR8IVu~jc!m$Mgcjdqhyl6yE&eYIH^)+7qRZ2<+oXG01f)zcP}LJ3}ErX3`xb=S1L+!|Mv!XZ1l4pZnHsl=I~sprTV+=_)uiqqqfrTCfH1L&c;VPxyE7*{EO3}?k2%)6wpMaiWQt1wYf5rPg*IzIB(^Z)lS?Sw1$tzbd;@m=;DLgcYs+_bUDRcm$8>c#Ld^bU4G3i-J6$P*fvy?NJKbx!50
iXhj&fQD)GmuVl&Y)KLRr7o`akeZrr;rrmZJ{HZsKZp)nz*rA)X5^LEqEoR|?h-IilCuW3!WnsHML<?x*30F}AT3JAn+j)1xwDZHt0%1^D2i{zDGth(U1r81(qzEF{gYD0`}V*f1pAqvf*>4B;d+FA0koH)h+>^Lzw9FS6Z{hCDH(d=>mJ`_;}C;~V*eAw327in(Y{pVlL_cLeaeNBHQEYy#inC{C;(*C%{KVVzKY#ofu@%MswRYFs=bq-o>6mtY62OnETM~VS8!Vt1II0Y=w3d@gJ*^EaV>czz3u!xPA8Q91I`<WN)Zm+d;jmyu7_N1bWmz%q$=;XtesjJT2Ws!sM9TR8ksk?K>ey&rdPa^6qD9-QHkugZ`BMCMlARn+&^0QdQ(#FHN5@ROiM@&JCpZqS~r}ybqsI9`vd{(huz7$wy`8;W~i~2U50>=^|9T|4OrR*b0B5HK9n>5(7vCqkk^qlFVcQi_rt7&c94h=%+976rVB(F^3tmewh+~<jo@;X^Tw~PS28GZ^RWMNk|<4q54`MTf9g0aaxys(;k#u~+E55itOyw24L^i1;xIuv^nx}t<8Y-!NXhRzb&5fVZkcQL6Q)7Cje{iffP3S;b~1}<lo(9<8*8Z!In%R?mN`|D$!`eJuT^-?x+QB;Xz#?@FMd#krp-waR&Y>_mqVD5a>qvFj~2I^k*0~U(_`e``e*88b>wrp@#MIn6Rffo9U6ZR
E4bGk|Bo5%5BrjXWR}UpT7*u7h){B=bJGssx@JX28x@kaWrs6^sQ>e(T&VpA3M!}4Xh|5Jo6PNPi=}|%Kz^=r7L}GWhxGA$f0LcW>92{I?Onm#ln&C}<mCcx5fCe~e-|5wab6xhwntESqD1l>{<Z0sgtdhtZEAL+?YavnTFMQEhMY|E{9y3gqg%im{OsWP7~R8dnc{hb{Vt=KS>hOx7VaQ|?(-B8Es~)HWwF>(g3a!>v(IRcOKH8ZBgEf5qtq(jBDQ)ZDX?wnb_u~PGbfVG&*L884}=5xd51O-^4!@WY|Chduvta^o|IuIj2j9H&PAA{fgFH4+b4o|&m$Z>@Q)exFXR|OkJY`)pXVI%SIPf)BIwr@8=6LvQx^<lA#<Ou@DXyA+eFKhEO3qk12dQ+WSM|1vy4{`(N$0G*X_{w@byihqK0z9U9Qq|B1AOYPR;z2*iwf@D>@w%x$*H-@{8<CWFLruF$0buGWf-!x!l*L@6i*JrlnZOUGc5rNl6ghzn5w@P;9TAg%JCz50}^dT_teuT7J{IPHJ%JR8#v)2{^(|w91BrUz>46OZe60as3Hbx_J}gG}{wC5nD{6*b!%@vFMqqbNurCog3xp<XkJziIQ10&UTJ;*Xol>c!7%Z$%G3Ev<!wY=pE}3$s#qR>ltCuq>YsFTUogL=I&CU$VsXSda<iAHi5CB8%ur#)V%HJj2!|z5C+CY=2nMTpz~e^6QUA`
|LN%!ka4*s!Eh)DeY}04L&FaDslbS6Pdzu6WN7A3=dC7g;WU0qtjvMzA))4=b)#dSfrh@JD}~vIh4DK5Ctz9sbBOEz!9@0ckq(0T@&&HhFXbi@WNy*|yZ{XSh2Q6p$Db37DhrBu9J~Lo0rsNqj_dY``M6C7&y;P*DGkU#vP$KV3p~;-r~BK*{D7?YGKFL0I2uWJe=@Z~Q*yb!xu`Df_>Iz-;ZUGMqut-Z1n-nHRDU9-nq&&=A&$B(;IPP;s^bFLR#<d1v2$sxp(nl)u=)mer@;yKNgf2wI@xDtN;^dNlrwW@R%rd>fuKE?US~VCg4&*(0n_bOdeLjBiDhi%=$@m`$$`@PjgNTs$fL=uwBY}{-4#-30nR}x5iL!g7CCj47S4D~LjcItUrPuMf@-xP>n{+>{Nu$lpk9V2+*&-@nWr5mEI+zV=Vo_=tY*9}z;ZX)PIyL)XnkQqt&!<J+ygUuo&El{B9&clv&<bvZXF#du@G*8L~^1b5MI_$dy%{H&%R6Dtw7AA&!FUxG<x3dz9y+tS0;pBwBR;^XuF}n*5-r^DD+A3E1F7Pl2K;p4cIbMBhB43)HU4-&a1IKK*QU(`&Kkc{1jXoeNZsuEtB7h(II_|yK2?sHq;#`Ske-aD8C5c=K>e1R<uNsU5^jozbg;o(T-j2Vv)yG#@%ZGybtAF?pyeIHhKpLgJw?-lb)$rIx=wOgr%NWA?=$EuTIk)ADEH?
1#%)~>Q|}Pun7rK7|0oOJ4|^D(-gjgIl(wFfYdgf0ST|LdD*WZFkU;OUDL)Qc;)zy3TEx{8X8eprF5wEz*D?`=*#OovI1&!r2+ERru#&8DN>$(kQ{(y3U_RcoFA{<?!~m(b!CPN1bDy~9`##74>Kw0qp|5erVQ`4$?Tt^ost$72jb#^*JpH8=sw-BWot8CQg_=CZ&G779`Qy-4JyMXT1z7~d}Nm(uM<V7rrX5L?b&RZ@D(o5$xcg%!@xGUjG1wC-WoYSwX=P7c?Z26W4r8P{??t*Ti3_uua4o$rR!6$Zn&jctDEs!aSVa?q!VMkoc${74I%0{(ta7!t*~v-p7wVTjaz?BHk7up<JYbVI&ofP2-%aI-Ah<)8~K#gk%EG;`r_!uc!YPHa`I!Rr|1qfvReG?WvSQ_A<&WDT;C|7JfKqMKpb<OH4Hf{K6HnUt2|DD-gAqCHX6T#&O!F}tw$c>5ZD4Hm9X#sFB7J)=q=ox=zLc|*8<L6I8(qbwhfxpd_U!QKw7G|`UzRdz<;C82bRo93k}2#vu|F^l*MX`NgQY%C?M>ENJ%%TJ0HJ+aZbGhcdRL@lE38@+Jis#jl_4$0leTB?T82E48mJEjCH=(Pw+4Jw;iy&e%$Th#d;iw*zMQ+koyT#r{gf~+g@b74r-t&XjDoiCIRU`7Z{F{0$_1^<AF>`J)T%@<I<@s(sL0aN{yIY?)`bP_X=vh7AS2rflK7|
L^Aw;IPY9n)4H!B!$}~KKLznS$JXc>ssoIrFsU<LhKd;Dsi!dC6U*>9xhmrqEN8+$r-J32JjcgcLIAFCgxyzHjFc6FgvWl(v8PK+2Bnp}i2(Qc#i&f&YgTMuN<?3^PF5bv!j%jTJsda(LlXDa+Nvb!GvF8@;92@cFWDK4ScUJg3PJFJgP}XV^g=E%0c6aXP=2uUO%Yo=-5O>qap3Ic*jlz5IQCMn^>&LIW26!Na7XZ?5`>ftH29%W^ryoJ^{%4?Ig64O?axP0tc*b9aUh1gh38Yz46Z!)s>Ajaoj5IRrRZ|_#eXyi-MTn=b>u(ZOlaLS{I$aDcj3E28RzrV;L4_`)Y=Ui87DD2F4A;Kjxp32W_Jrqb&!cnJ|4k(2z*AIK;Y5N2&@*kU)u)Qz@Up3Y9}uAiO39Hvym5$4gLD71X{iYXZ8y0qLE}btkUw9A8OADu)8FYGY=*Sj6;4f;gA)*0N5itg})=h!`|u|M0~YiS94*zi|0xa+p(}*b;0ekx?pe|`>4x@^RW@#H*fNe&7dh@4u4?z-)Y6UzbZ)t*4WDziO&}XjwBytnY8dWh+Vn{%+BqDejyJ7I-^Gp?wwEikTjzJLnFQLX^HtY6{)-qUt%L$q8aJVVw>}I%(bOu>j3aZE5cOe50<r{4n*FlE}fJKnl3`)L~9Tjk8>CrMTtn*xuk}x91F}sNt97kJvGhwuX#Yx!V8W2N{wL>`u^s$IqE62
5_42Yp<PDPs}I#P)A$B5{3E)w!X;M!Kq+(t<hk3ClF0O!c<>JS>v#TA%Z1{1tuG%kteRa_az|Ev?NtH>77@h9hHPh}WdJivTt>5o`zfwWUv^m#^poP7{H2Y&+a=8#a|EiI7F>bh3V-Omxog4AvKJm$-ZwuS=-F8N;tjxQXg)MI!GQaO<=N(h9UxW>hoC2Eo$|8aRK_A0!e9As0{tEJJ9j}RMur)57*L|BDTBnpR{s$e(Gx%te>&Nl;hDuK`AiKH{tC5j89X(Wb@?>~wP&2gU@3mkL!rYM{zlte3BqKv<Q{-hQWLa&c)&QpEHeX@V;{?szD(FZ%Q8q6%+{Y(!lhQ$Ih1LxMI7)3s&f=8dUD5{w>pRbysgk|sesb)wx&ZRO}F;WLp~YlvM~tNEcum^(rHxhW5bzUVxMr~+%lj2z$P>zms3Bu&$QpHqto6*Ze<rorI2oN<wFu_ltBzaRd=ZwiNu#+5|S<=8h-=a45t9dFP23W0H1FYfGL%jB1@L!%&1WU7S;h{^*3!vi9O*p8WPZ63vaO#cvFY9gkqyv=0}@#W9n4eh?27Z_+uwJanE62w{dd?g+>N)bH4>_(W-Tg=qQqAV2gl_S00ibac3JKew4pnd$Uw`Cbo$B0@s62{1L1j3>Sj`#777AXTs0`|JnRTI<4sI-z3{2gMpUn`oF$>mhI&yiN;4KuGdRHQ~?|=FA$nF+UXXb6xr8zT8)C{v*GSv
g#N8<<_0EpfnFzI0yQ6d^}rR|X}$#4C5&{o;V6u)X*Yz{f3cgwrOPrS3plzRW7o-H0)`5~>*X^fi1qpF`0kD*1Va!E)h-M#7i{b5Ylf*jEKMoNxFTdEVzG(2tp&?8jAbQ<H$<>X%XKj~lHafi#qjFzw?ZP@Sc#}p$CDT)vZOFQR`WPa`8SA4xM1T*fBAs}%KXswfuzz!ljA$bnyRv-`U-e7L`F1fXCOc&Dzj6eKzdp?ua~y{*Br^Qw^@klMaXils8U0`(s8^#So=pt`7hIZ-iP~Qh;fM>L;v^3zPcqD0hfgze;ckxS;ao*Aev;9?D!-ZFX(qto`h3yB?N&kn~oQXxVCU~np_pD&JYv|J^vgc)n5ARI3!aqjIQ^!48K5j)J^@e-RP>QU6Ka#afDq|D6WqV+uE0hj2DoZ&!SFRpf$%WrGG~FkNRogt!l8GPP-p9x;bij##aP9o~E9W4@UdJdT*m&_R4gF-<T}O)@=(RQv;6Yyuc~%f(w}lR2O#&JVa-TLFF!k>HAn~1*%jNqc6cobd5X$)^hI(i)E6l{H%17;i*w^S{_NCCclLxT8a<0T;)eHaF){@mgaHxBW}ycvC2$(+uIvvJjF9jKpUMHYq3%=A0(jiRxB)xF#-L9ez^q6m;TR*IR*vH{$nGQgN=GYkMAN`g^C7wra&v<M26hPZWoel<+uU>$J0@LEPbEm4i2CY%0J>6-;uh~XOQ-Yt^OV)
h9rueD3q$9w}q0mpD|lJ(GdC+I2Yo@<Td+%;t=cdgRSo58>~9bq(2L3az!gP?L9eI7OZsMlEXUiWgs`qLa&I^IhkNQB|UKJnAH|Lpi%r6nvxLfTn|7%!pJ4+?5`@Uzg0P_OFk8B`}*aHR-5Ln(QDA(e(TV~*?&$o0hYd@%j|ieSaF_0$>!7{XU&yYg@1AMq?|x6Q?7jGmukXDi&emc;y2}}`~l4O`gVDyRgda%?gRSH1WSbvVqnzv{2EF`f6?3t2B*8e^wNadB$4{Shhy)PlLY*GL{LK`RO*50lvdkL<#xxmV`<)@Q7ripx~R>aNA6OKFjE;JjUtaXAonSRIM{C|WMgd|wX=2(B{7t)&o!%$FyPzPW9W~M_n69B+&6N~-&#%aFsqLHE5{F*s1Ji0#F^eNG${rP_y_NyM!as95m{g6X^_LU1j{FtefbJDW$K~9Zs}-W9i9xkC?98TeW;=QSA4(>Zq&BmMnoJ<{Rnops$ipBh6`cpoAkOen&<(Q!_h2o9)H<M$ToFvM>Rs@=JoYt#F&>?!_D;_*71fh12dLr$Ild*87x2-n|(n~ENDq5)6xHqH&?v|;QkdO>2lZ{-J&4lPYCSa1_Nd1J@2e7zC3#s?FkviT{*GCgVs&>VR$IjzE_nW=Kk>|Db7}I%X@D2o+6TbQ({YyL!+|_z%XucU>+dp*M>U;va}?^QguKsR>EzI@wYR)pmyiyswOSeQlkz}
`Mhts>(Cmq8#KNNUYO!Y!l0nyX9gply1+rlP{@c42jF<sx_qsO6h*M*C31UWK!)Tm!_tX!rShDDQ>>qp2AzSB!g{E%@Utq>qs1KsQk~e^c+DG-Mfg2eR8Wbl!G;{%NMs0jIt)J@ISO8Y!kn@!dpn8`F!_RttV||H30^=|e95e*?UQReOF15LghKw$5>pATk*3P@OW&#OiA|8pMB`kPQv@OdR_J+d4=LG&;qZ5-uC_<K+XS76lFR39yrh@X_HW^l298vki0beY!;=&&|1-&~y4*kB1!vJ$0Xs6rYnP-6)DbD;EXx;2nKC335G{QM9r}(SYpH1FV1@OR=~9e6Q!;tT#+nuig$cwGGP^$~sM+lIi7nfoPn+<ZUu%^I0nV1z*%rN$IPRda(ZuRI<>k82AuV-6=$C=4(<d#$7jA;=*RSo#M%`_SaXR7S|5n!5EniRFGJTQ|6Sc`+bys8K1+*)XfC^1Uy6r}2Pmjc9&n~r5+JcLVszFrPe+o1Wo1S1F7i<0qSUgFsBlBbBp@>Q!I@NR#8OdI`iD?;iIG0Z5CN_6NU^jbtco4?R7V;^QCF)#T?r1ShPpSa6N~F(K!0KgMeo?}vQmjYr5`+o#T>omA^!%y#-boF!gVFe_qko(GJ*`;<WVO-EekD-+0tHOkJm`>*rvrLY>X?Ij+;5V4<g-ufQu<^IqEi{l;bZ?0=lym&8~Y+5Ttp!uOyYt=eM=7%t?;t9
Y7fd06^M4YE-8NK)(eY+GOw8-ixWt#(!YRVR7Uwgm~_1wSB*BkS(=k9>y<;15NAC{Atp;|?J}LkqOjSZgXt-=5n-EKb@MUFnpHZJS>3-u&~#ic#v>(J@w4&DoF;u0DZr4@weu$nmIaPp?W7X@m)`8$@(T*shG@C?HWNz_!yPuwDF|Ag3LRY=-U||GOVDQvXYF%*he^Q_4v3j@jMtt3(`1J1&XcS*TRz=sJ)U<qK!^Q|P4%8_QOO=~!Im0zztPNg(4_-eu{f>_lCAAR+L3T*pppQC!b9p5EGErNQ&4wZB9x>LT*yPZ@U$!EJw>FXH{}4?f?h!aK4-{)@)__eAXR~mBu5ysS)dQfdt*}%5P3TKF?k&Gg)hy7Yy&;(GH;(>scIQ6#}XIpB2M}#SOPY9cHpS$#*_7k_#ER-@&VdPn{=3ApjE<$Fvj4D;yrWLb=SiV@?N>+6}Hkp;To&+E`C_>Ph^<5o=2-+XUIP<dxaYXw{{J6=0+*_xo6eFb0jdP0TOcZ=s?xR2)Kk(Y1Lcv`CMSffr2}2aDTTnF6<1oL9`nsih}zyKte+}B6o;(GqH=Z2nSNwS5y)dw#$)qL3Lv>lxUn2RtTv#nBP3PiR?m*V&Q4(_jX$Q&n*yuowPrjyX-I%=c1u5@b12`jMdjv)dQhk=lx0u*gEUqWu|UJ#f8H;%|2SZu<+ra^Wi|!+|(L3J^W(iD4`D1pA{TU9Mkk|ITd8u
Jweb66UA4HYGQRvVau|A>Wu(A?bg(lr~4+*94Kt4Rsn!~l@I(do2s!S%^4VhKAIqH6hzv|n7;c*V$E`*q}~-HS`aJamZ1daqv#xgplqN6zJ%(k%^*KN{EYRGP!m2N!FvoF^u*Am3)KsI)P;<mE}mcl-IW;F)zVp<x*My5JUevYL~v^%dHF8h_F55umKhpfLEn4*6iK!}8}H}yR<2g%Tu1-d%YW$-g!-X6{ImQByozYgd$-hwz(H<C*gLb<nZy+IomT6})0}Y8dr9LzFn8DWJ&$agkO7Q`M^zev?DHAN8R-IhZxTG8{Ch=;8e+$F2oPDu6wNsV3xzfd^iqJ?s^Wn4rj<m#T*3lTd!4+sUV)7Q&8cLWuKYgNT<VC+%bJuNvDCJkZ+E0o+EsZ%cr7{h5tAlwM2|uz&OU6nodY%;ahyv!Q~By-N0iFBTu}(=-mwmsqGKnbGCS$wjj~?USwSpk2c_L?d8s?ah9R>}F|#dW$;Yti_Aeo6-KVpIxR<)Yitb<^y0gnp7+g%!7F83+@!nIUanr44QykRxO;8+6O-lzoNLzC{Fu7rT>MxS!&%|v6PiEhE69zWTtc_Dx7z3CoE_VT{`3J7mxq3HKG*&=L&JcGcXB)G%tL7Y|5A5~i{}NvLab%brCrmhqP?T1cfVM?-T13ooIO(W9h8mGU6>+)Hc{}NkKr7{DS|0K^pKYCO-GRn}WPbUNz0&`sGlF7vzSBn>
NxkwJ_S!6y^Snpo<}K%U%;x<AcF9OP;tnU3iyYCvtL>jU6;;R7+@eAxWWJ)``!)|o&3VDrI5ykA8)u)uL!aB7W(!*yt;JMv)97G9QFxS|wHvnKg)a$J%H4ka7uSwwnVvuzEYbwp<Bd)pDza3Bz`f3NCPT<eJIE)-dBDkIQzI0lQ`1dL^99#|7kL^T9IJv!X8X2<M=Or`Aj?}4=SP|?U86*e;i683rh}^$4Mr1Vj3HLXcINc6^wS|;ivRRgBd(Sw)7Y0JB$?qes&K#IKb849oSJ2;3B%`=f%>-haw4D8--4QAV;;ueC8UZNbH;cKwg}vf^e82)c5Z#?+{EKGJy$ERT<uafUGfIYMDx32W!k8nv`3k6GhHZvnq7G=T$gw3szix%2@c$O$6%fQ?1Ji&8qbS1xd@LVZxv52f0!C!aqF#EcPJ3<cX`_H`c<sJbTIWU6g`U8P%*9K5mvtk5rbo<zh*b>+-W|BY?+z@fr;a}Jkr+U%0Ks9IYgd+n^Vq2j}{-ZP&Y|3jIpvv&OTA6Gao)#J04+PuaNVaj4jcNSAfMYN-rwyvHcKEeWczaDmTs%I?Dv*q_CC%5jw2&Wu0I$M${zz7~l&u_oNf8FU|cW^3?tEU=Qj4n!;^6^aW<_KKRX^xtRSBqYeYag+W#2;K%Agk)JpsunY*bh_8*%^FqcQypK7~r@v=j^E}KUtVS+@QwjI@dF&tZ8?PM^Q?^<Wc)Uu8
gSqC;hp9V_F@4e=2=o<iBS>2L&!o1y*V!_<a~y~p9L6hsu;=FY$|MnW%*Q+!U^mwcs9i?E2pf=40Z%W&q=?V9nn;G&-xP4L)GimQ9||i24Od*L&kPl=pnAhDn^8araAn~ZgD`wSE8N#mAHKOC3~3CocX%E$>j;h%<bwCik(Lcjso2d`T$aYzI<#&`z588jb7`lX?o=}T>4kn&@sEdF5X0d$yt@2smEIiP6j#%A{9ou@40;|C=JVT<`J9tH<F3DRp7?bNpP58gqFLplFX(VN5*H60!%I8F8t?m37>R%L_AkOi9m|;0eC9%r`pc<H+RNukvp}Bft;iZHW@*x;AWTjwuXSlpt^X+gK=C@sVa|C9^Cs1kqRSA~S5$iXaV;^mp2knz70=Fbb)(+O;s(&yw2=7m?Ro~chn(T*VxCx^+2sh<c0Jun@&(4^hfP2HQoURIE&@^MwZ2cZR+ocEH`2WCVKs`<Z%;rZMqaER9|9TYwzyb#)*8~5EOJhm*TZFp2Ydt<TAeK2K$2Sa&jCX;w&Qz>*=fA_kw<ygRY4lj=_7dU_yX1e99M~&oglX}qBt{9rc6t`tk{~HMWHwzz>-sM=O37rCq<~gcx-Glt%$6YFEF3fLSzN1-N!$*R^J|@HGr^*SJH^S;tApp{LHr!&G+f+K0$Q^9eC$3nCOibX-^%~MBT{&!e0`6fdAbh>nUk23y}=;(7NQj@*xDOJ0pTXpTS=H
V?2sgLI{E1TKc^Lrzk>v(uY#&3mn#Fu?qv4H=fhQ`*!NEkYi`Tjepr=vguFF)YSvkJq5?-WwsY&-BNfBeelLKA+QB)4Gx;$egmK#Y1un-bj{o8l?QvTJATr<FR892%Kk3;B!3Sm93{PR*q|1om`e{iohA#1)@@sqLCz2ysf*RuncOjc(9K2r*(||F|06~xTR;t`y?dPJQHNekp1Y5IK^+v5v2o$zR)pxR6w<eIS^2%bb08Q$UMjWC6{8oO;WsKRmv^Z|z0=%H{;9Go1ij%bgZfoq8EUYCc0Ps$M8uKKvefdq!A1=^h%Im%G(ksUV+h=t;(!tJ%?7%syVSBS3WF=QiF{!BADEX)-r@frp!8haqcRg$c`#}ifBUlF;IVrr)lY(_6&XH)k!z$G>MK-5B+;;3x|;{%x7m|mX||VDi~p;CtVE2}{Nta4@bC253)M#1n*|?-sVPBWlpn+2^P?Ts86HM*9rr&0GEBIZqM9i<oD{zC6eQCc(Jbf3FXCTeE9$d+UY?LHQE8Xuo>Snyt~bd2x2-Cd#m^rr+}>=wkK{Ga9{ME2+I#paur9IApeZOQ+w|aFziU!?>^;>_5iBe^QKyQ*p#lE}K*wDEIMZ;aId!)ONQY9&Y7i<o5;S&;S2&3D`39XmG>&(EpUCopY@FGOxm#S%b#0uI_J(bw6xtC~<v+dYpkGdA-4pM;<K>RM-N{m99>7!#Yt8d%v_@SE1OfO_
(u&r~^%j`}XB{||Y0r?jBfDkgcz$wxyUBqOraC%HHl9EUoPG6XlFEQCtQIL~^~)f@R>N-%U*^K2psH)GUlnG;0>Xs*hzdLpkDh!(cG-e^0y@l2IJ(yEJYMygxfNS6;>PpND`ul6Z*$<!eTn&w5~8*R*0ZKdOSS+!-;2X&6UeBL<iQG!FV{VaV{)*fm}fIgCb(a!g5FLYe)P)R#BQXM&o)FKmXH*0+(T|`w}sWP^oo66?AXnEVmJ2=;P)Z`9xV`NOlH}B!J_Bd5Mh}Us=fuJEHZU&xa3~KBBQeNj)NsU4}=IV7wH_y-6Gu$lG$Emzi1t9EEM+EVl1OYpkBgNgbXelv&nm*BpN&xPgI>PWHP3T?`e7C^6kbWnrw}XO)1yo4%A`(pILcF&3J%)K8($|uO*kwfm#iCj%S6>BbMgoZtbhl3m{0|KQ@yL!?+6)E5J4_F0Xy2E&4!pXzUa(PYwQJ7YPqa|2uIfKDo~}12}h6D%GKN!A$jEckarWTVAJtu2Z~=dyrrc@ODtyPQ)wLt6+DzVI%1M$+@n)zMBrtDlFz>);Msah_D%ahM#iwlsQi+=l<+!R>1%$P>Q>v!BoQN->+2KM^&0)s(k#~LcwOC#{qMD0O}tEr?xGW$!P=#FQOl+vjA$_dQTrv+m#s#71qu>O7VZ>wnlt-XxLQYTJ~o|qh3c+DB0D>%t4c@J~X$Bovbz+NOthwStP+k1w7IQtZV&n
Qy@Tr`Z3m>&@L2sPL{lhb~1qoNA&l)BG(LwKln1(Y$fodh4Q82*qJy1eNJ$jPEMXH%@h<aWgq0c4GAu;K39w7ST??Qo^>j34@SwRq97u7HF!R&*BAi^iUKmcOpb*`S74~N>=ywTnI^77ByOm4;Ca|LNdnNzm^3s%<eG*!TRC-J&4iyqS=T38j(|DRKZu3^8RfCH#VBr>I&EsPlpRpWK)@Y^yqEtX_y&G-RHP9$$AoksqjRM2C#Z4nRomkP>kP|B6Y<HV?p<>k57pb6+=|01Y|b4jG~&?<tG#O7k4*PkDrKCO&%2q!cYEqes&a>ZmXYRRmX}uti5TT0FP7N|@vtEz$yl_^SS@%?0cg7)ufQu{nUJS1-Yg7W{f|d_j&~ad!olf@r5-qeS>7X>0`=Mizlwr;#c#x-#gFT<FwIm_QEG3RFcL%pG62pdnb;-ImI`hujd31G-GrugsZ4Ge0!$Acu*vc4Nty}`w-~Mr3qfDM3a840wC<_<UPcUP-C2=sb$>ihd#Q6GN4+9To4rmEcmDN&;98X!nkuvwF4BgPem%%Y7Rxah>R6bS{`6PNB&WuuJ|#Jh_p$bg$BdgKg2IzK1Gd~QS8nDAjk~OXiT80D6XJSPu1ra>w-PxT2P7?}0t!2glfhkkxa-!V%SY8wOv*#ich(Y=cEKw4@s|Y1wxQia11m<EeCaud#+SqZE9M24N%RYud`NYZ^$!BhX~!=wBg>_E
6<B+DW4;_lx_^2-M8_(@7bWu_EO|iUaqdOD5&<6zy26Ox127ZD!B952y(X&VASw5w<+Y%|x=O7c^p<aXI{KvY=|iG}@q-GmC<Qwzv$iarv8<}=B6sLel$Eeo;Dt>?R?}{-&G;G|E5}hplM=WbZtY@cHp+d^8prh2q(}n+9AbD1@wTR*l)mS>zK2nr9a68+2U%JK1-}yYYqMV74?7@(y?%H^SnhUY><)$6TGwW3GZ`PEF&S~S*9Ap>+LA~?(J_eH=lJ)mx>4XK+{thBrY6D#%WX7KwIca%`GnOldg^c-NE#K4A{-by>EXvL3=I_KTWz*j=Du4P#-x5j!E7T;bUR|B^`PBvYz8@efV%zK{#5JyuYK7uyKu4j7}UmNlk84lccXC<#?sJ*Th5K*&}`!QD0@yeK%M;YYgGBxT3W3=TPQWlJUmlhX?#BmPfB|I?Am4(x*vSdp;s_#>XT6*5PZ*Ls@fdh{Zvn7<&MA`hFe=5<1f?)qcwtm`h+tD`80G8px)Y1Ob5m+5SDHcCsk54_B)DQidQ0>ZLyK-MTeT8*!Ze~_I_ohAX$*743zLTsEi&?!FWtqe|+8!$uwz%k!t7nXgxo-!1mh5>iZ#e^=+lUnYn#bbw*x56RbI%EOVCr+>4I57BMM+7#W;gv2Hv2tm><uVNm8>5hS}cK@g)fRcnm_EEnT<ry?prob>{(ddSglN5%{zA)5nl*K4TTRF4ySu?v=_
)U)VEm*{DheP(%SQ2HgLAYoa}>uGCeJ5jQJfe^39KS9V}w3N7rx|`ehV8&+pms{E9sO||uWw>AWwGq?Pkg=B{DA-=~z`9UaB-R}X;TWuv+(_nk!LrKZR(B__GHTBlH-|UKkFaoU@=o)kw9->cY+@u|kx1$thD>a!*ZNf{iEn2ne%aA2VRvPXtALBs*_VWYaVxH+Z*wkH3??eil3=p#YFqbVL3k?1N89Z>plEPNMCN0M<FTMb(WTf+_@R=bmPHXDX}7%%n_tZgpk*9cZ3WMX5!jknG~j1}qohS~P@ou`Z{0kSx>YCr;+lK3M%f&M!agqh40&-Y9W3o@yslW4yP_^>626N)bC*n?Nt6b;jSel(&5GEw7lc%#!x)QAISZBK#MUukGCm32_^+R)&kJFMxM*aZEzNLU)SRs0We`jkp9@B@f9-MNQwmvNu1~>5{cY}Bln+U$zJ3sFB10;GMsW|Ib#^qZJ{qBK_F42@aN25$EQQF($q6fj8)JnYvI%-bQaLk!2xjqQR;iyWtCq|i<|4=NPrX>y*g0oKfd+2DJ{ZuK74GBjfLQ>khh8ih=VZYgkE<<m4R471=Kc5NnZ*%D*?SPCE}(iWn3IPR+p8p9Q^KOT*Pr_InBde}7AFZ>0u)fgFka7tpGjHR?h}W;H?$Tegy_gMC_3$N`h&5bJT|$^v|b&Wq+p@<(`Dg0*%#?{zxdSP7L#{EW88?Pml*Ku0BTx^
kRQT*sKq@>l~346lps>PCAQu4Ev0>H{9fYC25sd?Eccx)-wkld@f6>@j~dW+x~%Y@&XWKJAxx&fkYC9630<1w>aVAnVwKkr`1GV+NB}<dsm0M)4y0xRUbsc0)v^I~1MXG;Zu6ug;YOncIb*fyR&KoaSUeH~hhgCa%nH7c9;x|H2YJdHOHc98+>VNz@g-|N%@{Kee37@;e4f1iKRPl8wrJ)sp&>wR5?flt;Ffz#$>_%u5Ngc8q74m8xZSm~v5r~-9bQCj)EZgQc~odFIe3Z(lAPg{IE%i`IXZO>rNU|D?EQLnZ;^T<b<*M?-~ZVWQvE?rbmgIWq$;xpNQp<g%Z{_A-m^JQP@@xADZGNeZsJGmLtSu1*;f9giY9s^5@@{}{aN!WDWHizGz#W9EChuxabi!edCNo6-?9qhNecz}8CW=ur@7Z;`t>u~o}iB<X`}wRN|-P_vVaf=lHQRBA%dPL#x7)JNyghSMR~Uo!Qo<@Cwq%73N+V|x;jKVzq_~co77hHcmJ}xAY{gs=Am|g>Aw@syY<f;LDb<9zBB8tc`M0koT@`I_QIvnIkMUYa5<~aPE<e@Lt#Jhv6+9<;_*RWkA_+z{W?kcwHhL!vHNrQs5K=3MRNP2RX$@N4`WO4e@aGynfkcrA2=D)vCw{{mET-(J&BpOolAsEWt7v{%sgnhn2xtd-*+oVm@P4)e}DntNUgjDT1-p5A(4~z&4e}LB5%48
=yIcgo=V#v2w@(o(-p=Wt+Gj)f90b5cP@`7Cz;}B{FTz*Wqies3QyV$^^m1_=LpF=MGw7!N3SL@@JbRe$o~#m?_T};{7#*$`{y@P_^LzufI9gweX;}HX6t717XuzwfT{=DFvs8{jdVEY@>7=(iX8zW_1<{J`E>o^dlaOCBv5W6uB+&y!^{w1KK&mn?HsW3S|drts%L*B&CNT|835g2eDaqXalR(pzoo}=PN?tmQ=eP%wM2jNU;5uwN6#;K963XTA`k@v#fMW>V$rL`k`8hL?=XaC2XDdtP<I;eNvct<<(a%}V6M!EtL5grWbWm@T1KZ9ESTEybgX;Oj5l<dWO@ZQ%;fmhu(BzJ>`~~r*G?kt76uw6BnrCuDtdo&YzQ)0TxWuRRIqL=oiJo8#Q5DvEh-Rg1rSgYSjtMwEJf7d#v$t$)X|v@v;lXw)8pN0<8@~r`vhuDS21*fb*dvnKevI+cbCYMIHge!mBPtyIe5NO#Usf}H~m6VI}Vzqo(iZ)Vpz$^_(v0$v!&v=jo7fh#*FR*qqM|6T(r{vk7t)qc_Ycj)P3KXAaz%Z@#L3kC0?{JiVr~{qC1VI66ogC7#wIEbPQvc%GjMK_=DD+?%6I!^p7H-HNjXjXGqaW;+n863XUDeQrRN->WH^eXzb2X?M^vkwGkKeY0%Vhg)enlQHocgH<YCJQ$X$fPRwXp=22g3o@_)Nczn36ok+`)C?cxLMemFN
Jqe}G&jk{7bk^`<k|i$>K?v8cI<F+Ws^9aMry*E@8%_w%M1IZu81d`l<DWOpp2G>8fjo1xvXuD-3^K)qe%-ge+ev7Zpp!LkOVLXMXOJZ@o=8;bN%kUMd3!$9$dtCtenJ=${N;YT67QXh1g%WO<UAbUX-EXwYG@XpkF@S}t5ZJxKp;(6y`!FZk+_{IZ2OH;LOJ=h0UnXaivh9xEb7Ehlh&MH;zkyKM#QDJa3U?ZwFFsS3{4I8hXbuOf9pu515-cL*nexaal7rCEZ;(GR9w-5f&iZerY=$2mJIL!5LuI~=_10mkR3^N1Q6XWUq?~JiC+8#fB24W`o{H0Olzh<bPBM%3!+WNcGCYe090CQqCFl>@HRu}Whgb#ie_4KKx975hA{+GrW!xh`|QC;K&DoN^wG=tecDf-fo%b66|+XsRloM<<SsRMH$>|f$xgBIWj;}2Szj*5(0=!@_rcI=w1U8<=Y~1Q&)EW!`nxoXbN4y1OvVRE4gNtL6Mu8d0<>@DOT=QoQW`3$dPJZ$w&oVWvo}H%kZV%_J{JqwE&YpDY0sa1bOzsD$I==?^aa^=ek~(X(&fC&B4i^EyKQd@s5#FB_wd6ZP7e<3=4jc1z|%-5!hT<jr>Adma||uq;_aqDne`^#9%Q-cU*B0Rb&pvxwomz1{_o%P-0D+PPhBa(YxbKl3MJ<T@JO_YIjj+NtATKSFiMwIgVxW9o>i0y;7U-F|4tZ+
r;P1Y%VZ8eRic0m9LJL>e4p~jt8z;rwZ`V~i|S~|3ofcKLm?wu#ECKF+TGFYg}ci%$kSp9Zx2aT=@{KMPFmcrbrBl2EkCBstkYC&QE`m056T#>!xqt-42K&&c9TUKa0*$OTz;u;wI24=uFDb}?fPU)L?2!13->(IApKi_#ySaAe{;)po3rx!KJnhVfAd$F?9~PQnONA8)-5OlioCB1eOTf48;EK-z!#M*7^tciUax+|#CDX;s;;c~W;Z!-rN+Ar*#_3VIx?H@G2ZHeL+jM>&x|4lQw<Jfm$q)A2Kbw#b-0h-$kF+<HZ^_8F|g1=q-kKbWvp<}xqnVvl=JHADs`sA`EH35*r@FgQE)zf4c}Q6lYl}2C1`1f-{HFJUyE*b?g#$%pA#lVE_f8%!y8yd20&-iyR6gmVWzvS_%X}#k%Gn&wfhg`7ta-^xM4($TPafKoBUd|DCZ0V51BMBz4M?uzs)5uqP1R6vKal4w?*Dy8~V6;XItnIX5CkI8o&my2!1|Vfh)b8tOJ>>C`rn{4k*XX3&Oax$_#dfvT`PXd*dqmTaVB7&NhWPeU*NL;-yx0++4Y!KsQxN1-xf|^=J~H+&*p|i9{5Zj`0{_Cp|@9SZ%LMCQDNv3k=@fBmz*04Jd$ICzI0(HxFbtna$J!5lfF~D5NE3v3OM=*O4b3ey495`BeuS;Za@UEVh5J^qCj7b&)6)Mc?zzJwCjmjLhx4Q?U^E
C_JllerqcI@tXTOwmql;XSUi5TH|aAtJHzHs&zJ*7SeZv{ed2w@BRP~@V;v1GYhaeXm%}4`NEf>jCe}A9(e`n=o36x2PNp@PKWBx<XMODpj_e{4k!a<RAoVvF)lV?<4s!(eRIE1lTQDuGshEYlNf9EP6FsZ&2$WyV{GK~p#LJO`8w30Aa1lWCL_m<0=R!iv$x}{7i0d7VAD&f5j(AZckN0~JsgDsRl6*2zU?B;BMEB;$=)adZH>H76Ft1vRRsgs)Eow?(_;Th*-l}h?;+4UtOT7?ymNqZf->g^C<}o{ivxzKzfmuYZ-!f%C91{F_?3y2otnIF?lAv+=By58+pV_5i3WBzL;cm=IPpw$4XWW~a85d6FL^ql8X#a>z4$NG1Xv8mtSY6hK4Sy4+OjIL=$5-#_JB>dw>Az7^+a2)gJb@e1hKV<Ng@NZ6f{M4#{Cjn1TbqD3z4XYFLoP~R(7Se!J<9NY5>>I4{sY&gm5Z)LVtDsTj4*d?iICGORfk_2AT6O{R!ERIBx-9L@biyt&vP>Wq<|W0KwT`Y78E*srnW<o5SE5-o!SQ%0i&YzrO%}W=iD*N49(jL3!X0E@}|lTxaap1$=l+<YTF^kLf2<CyId#_OI6p#Y&$Ri)fm4Z8Vod5(Vb>3A^5Z(2Zs5LQoW#w)5Dxg3yQk76L(y2>N%y!1{cSw9Ej|SQihKx`>VlRo=6kv7W&x>UAdw&S%zVx$(o)
mD13RViDR%<Kq-1lzQd~>n;Tyk9@ZwOTX1WvM<;fyC%~r@s!?GLn@UHN&{PXz?<If+Q4l2H<oUk9hj`T<5Pd4^YSwQ-dnbwI!vi#rQXG=GX#u<>8oiwEp0+BD8Y2ZHC!NGlTNuvvlwkax9EvCM2j3!Xqp3aw$dF3_;M;SM6{tQTL4&4ENS8C<YE%cB+EXu(KiRae(aSkG^9yMF$_it^;fnPRAfjrPqQ6O1+~Tahja3W0+J+D_Nm`}ad6T0U?+_60}YQy?jGuBB!d1r=yygoqnxSZYVu9+Yohd@se++4D|a;9%sLN3Sc@fx<h9e-Um$2&94FXgdFs^N^}kvCfJLtt!>N7|i~C$7h<iCIiC*bker8k3DkY828AO2Knj)=ebe3r-LzPu-s~?ah{%F6UY}^A!vrXI!e4vUzTwmO_?0ysIY|nOtpcNIr4eZ%e;ic41T8O4jkRyIzR*cDGq0F#3t0>3vw+L(hR>*!CV5-D41i0D6Fa-%VD=g|FtSI^tD{W()(0-y{p69)-3YuP|b4l<_yp$^+rWyf&`W)WRG6n~TTYaes93<TJw#8<S(F`NMo4R|zeLVBPKhf3ByNr9uqoI3?>s00cR#rIq%K|~AVk9o(+}Inf*l+g5j&mgqKIl3OcP?KVNX<6w^B`gR_2p0CyP`i>lkjv9!TYGANMrB{5g12G;kpw=SwWEf*_X7LgX(d+&MqH{y;ZZZ*w%c-Kw}jB
GE;e7XYPN8RnKPmL7w05@X$*Hab6@PN<DFfFLZ>g%l81QlQuM--xzHvJ>w{`+m_l_<%fTH3{aN#aTc*Cu$>KlVaw^12$bmgKm{eWj)@RI7nGB>Ftzc-SNR|7mILjFfOS6j?oZNojfG1D3s4Y3f31LuKIlkhaPN#nkl^)(0Avq3W)F0onQX8s6?3<vU#T={avMWP@S}dp7K}y4y+x#1@~=l$&sx694wG9OhL~UZ<9=XmH>FP$&cGA|J-rG3vk!f>uYD3wZtk;WL^`8hNpG{3VnW*%Q8snPfmc!kSvmK~U6oWR0Oy>lGgRWdi*A7FjMM0h1zx2XGxB7M{r&p)>wQscsg0RFJn*GOq#dn@U-`J1;y9Kl)U+80A#?%PdB&e5NA}f41z6Ehk8W-Sb|22C|7p@{MD?I_nqs&Ev^<pc_qZuWxap)8gEx2EIX3FbWlVj6H}W1j_K$B9oW$YbSJgM{>L3c%spehmF|jIV;7D&^bt={-39gKt>*bwBFQSdfRn!m7e*%0zQ%iE%6x{h{R8di_2*HBQJ0x3=Q93G!qc=a}9X8})lWhL!+6h8{ol)X3j7o8NTLgSVX|3<#PA%IJ;;0jSw#-Mjrs+Ng*1ghL!8T~!d?G{cFw|K^+dfeZI=dv+9F4I~JSIovXrAT%K7hW8g|JyQ6{IR*GR7`RGn8IP1cWQSs?GgKE30tV3&n$^K!zH67<h)InYxJ08~SH@x&StG
7!Tg+vvC^Ghg1<g>{37>F+s8?weS|%kx%%dSI0JC2pfy^)XKRU(o_buN|m3TQWHkK6hm(uPhMV&kD4c^Yq@RUvh5ON#H=x<)1w1JUWZC#990Mi7{3fi$rl@Fm40iSlT-Cwuyz~}ui?m_K{NtK_^1CDLS}DsTPhfXr>mL9?M0}UqqQgp?C1ny5M{L-NKVm(;raP41*fyEfY4)5C%TkJ@tePUwq&=SZqs`F1}<IM^f!?OO5u-p0*^A`X0+Mbe6cW3N;--3Y$|PTZ!j_Z?yc&_ks^6DEYg^`r1=#ncsaVJL*k)RQ*ZN*_IgTTR^9;aH2Pnzn>3OPWC(o0la2FX1BTD<aXDzVHG%I2kF8Se37TQlrVg`s>Yv^KW%&A$o3JM+6onuo{Km+?BCIeYi~0vy4zjBoZVe9ELPi)#(4f_aW+7yx-t%H+$kp|mN-eAcIVSnD-6tfU*M4DyOj*h?%RPzV{iU|Z5Bzc1GL}Mx37i)fCqT4d!J*%D>N39uifmnsyhjy_%Gac?rxS3^v)&*x@#-Upzq*i^VxLD21^0X$`^bd_wnn3)kg8f6C<&3lei?`KQvJb3X}?4b<sTFj_f0BUj%#5vjVl)l?7Rb(Bx`FVjlPR>jkyoBeov2=XFT3D>N00@r{zYB{1Y*LgWG{dQwbaYh8OP2V$*RjOohR#Tg`rJxgmE^oL30CseK;~9eSc|^p|H&i0Ii{Kc{uqjkQucv^Owb
*LCw&l?%hD(J+NZ6|T|c>@uSjuX#;aG?s|i;$~(>%RxjuON-9UBlMO3xK7YG3_~B#kLBvkBTySee5Q{vc>FVH$<IRoF9qYrEjEmNUEZUGJO^&C%@ixk9&_AV##)S=fe$MbLvd&g$wupyzv3WV@wIW$7u8csHP@9=wyL6b2E83hzW@Dcgg7t*io!UmJq|OtK|}Lt11QFZmWz@yt#$W29*7$<36+a}waeFlL1Jikm2PGaS=!$@BC`bb{gb~-<lmXN?ir?#r?h^kx6CVf@aBmg-f<)7QYhwRUee;N+<SCZUtT7^<9B6;dAm0SX?)md_(r}$vuceH-2FBTQcGHZBd_O%ZEA9PEI}km1-N2IMYpC+i=RJhpa6Nj)Fowl=3oo8-l+AoicYZqB!J^w$}DahEe1bL9fRA@FwhzVmjqMR4PUE72`-Z&bza3KRyS>ailAixeU@_t@DHFEVTkDv4x^l*Ofc=?+uB?=Ac_iB!&0lh!*C>rf!w!t2V~Kj5C<WiY;_NxzriT6Z%;jc-VF*gA^!-DpPO`H1JB`y?_Z7@IN9BbIe~oR0BG6yGIst{Lteh!rNc7A^DXj#C6y!AfV|ROL=P0Q|K)D3U6vaB32x}*|0a#b(ALL<s<pn(tzO(JdO#q@iX$Xl+g>*V%M=dTB?YG<39*eDy(S8Gp{W!%PdKIv{&U3_HLji0t78Q>;YmpXU%&57c_F%6n8*&kIL9DOl!@#8
pVW2%(D+&wtsfXa#*;{YHMlNA>Xz=pKRHGhV6<yARWIbIRGGsR4u9hG1I~y1{5&|S2_%@=b#g+)kE~lpfgS`jP5uqvOrPiXIG^DK?u*XjH9&fRQsy+d@LhNgs)lqs%5}X9rG&4My6mL;oK$rGI|5T-vE6+K3qgFNR*gc)7jmVTOe%IwHV9C2Ge08V>SBd56gKGF(EyK4DsTZ<SL4DEy)&nwMoG-iE}xd5l{1j6`v&}%%oJ*H?M^QiP}FV8uHzR2Bpv$FFO?|L<r=zPY}^3r&Wt&|y1lW-Jo=vmRmd`{U9VKJ<hqPr187AkP_HT2_qvmGU`-c>08WM1)u(?BwAteW^n)elE`$W-*S1`D>LroG1B>Y;Hhe|DQ&lVbu9+DfpH7y!`p0rfk@(|>`9jbK;J}he)etvx>`FmO6-c9JbG}sZX6Quj`cvt_Hn4^fT7?iiOkl_*tb2h0w~A%1s8^4l4Juepj}b-8KGL-6Qk;w(q#0#oZ4Q{Q<Rfj-H)5feieU~{?h3t^mQ+~V2ml+(cqSq=(5@pO`MV8SP1CgdL{Rsk95bb4XV8<2H2s7Uv9hJHO>O9_&c`7L-j}Y1;<>^<G=@LQ){-;w=O${x6U!2Q7=s^j{!UISQEcud)0yV9&k~jKk}D7OjYWrs*kwrjlyF$-n`Y?+Puj;N*&h!7qzKMUVt#8D`UTcI;y)p?ls7i%M=CSmv?bA#Bd1|yq#-YtQ|B_a
;9HkUa3O6CW!+(wI#i5}v6tu(^D`$;OK5_|2ph$pQG<R1f?8+KcA=OK^E45$e%z8sq17xNlJdkc)!PYEkCn$fA!TI-UzJ2n0!S~Q52qKY!&uqa<Z(_jj_8@ZEY_J|0KPvGK>nevQdH`M5@6hAk(tqtRWq;e!9UU53-mNtUtzfd6n_2a6|H*k&jH|i_(3aE37H>}Nq3p0nP%?7V6@2;0XpjJcuAwGb41U9=nUp93JX2`X_oI3ICXpMqbQ?0`D_Q?lOiZv@z89pi_q?fr3hJrL4B>~8Qjw$pY)OzO!&WgWPA@QdM=*k@zx9_qEh~eUWs)pwgoU-{*c`DH^X38mM#ky7Gj3Ko<_3`hBfey1yEB*6-wjmPQMz6m%+PU)9@ZY#A9Z90_{*qhN70Q{VuH(#fK0qza*XjM}}$sX2lhjW>ryzvL7&Pbx5^-s)SPS5eO78fQHPY^@i!{e!gBHjcc)_Z(EZRQmqsBtbOD!NkQ*ss{*F{rP!mbUZfhvl<^}*s)W20c)=!h<%$30v!1kjN@(QkWFzv2$`wBCUR)sUq85cqn+~{6+7!R{Ayt{a8rTU+zX${jNWm={ep|5V$_hBjS-{AnieC4LUb3JbMlUaE+w_i%ZK-8;3e{Vw3aTpKPMf*U8o^-E@(8!69gEU2X!W#MH0@R;+6#*^JoMjUi<ZeMDp3Y|H-kV?cZku^*a?+m)-6_|5M`7%LHhvD&e^)9poEL4
i0eTY!QTuMv6Jw(HxUBl2S-ufJ7}_B8#&li6jMGV8NoJvO|ekDmYL>*vV_vlT*4cU;I?C^9CG#;ne*@o&79UMl@L@q(PM&7DAMx70{|)OeT32`IlprXyVR^MZdTf85z7P@$1!Sc-;24Q_K@AUHdp98FX+wRr1J}bwr@9VL7fYCdU=K10-R`lxT;P-0<v3Ff&d1Xv7xQA1DMS=7yi5T70D%hLAHlZH4jlkyTJ=w5043Y%*}ytqJKZmZDpCB*=`JgXXd}Q&SVek%P65oOQZWAcdkoxO<T@@n3U%R@8R`&4TsAKyVyccS^5w#>$v+u0x4>^$x7M?a%^yW%MOdOfA+D(fPa0oz)q_8+Mg!=S7(bxbZMFZ&}E|9qg0UTyq^Qv9oT&Ep$}6%6z*1)`=Ue{XdVjJBi{SoJe@)PM5wU;xf`j=CC-1O^1@>9WG*PvU5-flpL`SaCLm^UlEM<un73HX$HXpF1%TSf@o{9*ZZk?5l@8EyQapgAw^0&4D%MrkKx%KBMXfd{yWGQLr)6C)zV9Ke`b{w{1B3Ec<ped+wEMn*2BP2Yd5UGKs6n(A0SyXnzw=>DbkN|uq`0a86QP6hte=%*j3l*c=UodVdmgUgg35KVFN}E7=eMR?@=r7X&Yrbw)YDA(x+15G8TJNS$_EHJuNAR(f63Q;*(G}zO(L)zz!Z9-vzC@|GSDH4kbq@x3at(A@NDzy&2vfVbh6*^m9eBp
zI;&VJ7r+^QIL(m$!#K38WqS`xH@;GRVD=AK-4U}(2$xxw^Ocb52Tc`r|ze?s7Ct{VU-p>9#lm~ngA(otnH?pPWJF8z@H^wdYa`C;7kz#FAm+0G(D(ehDk+)-{Yk3iS1ixCC(}Cd)G2*T}OP!-&x|?ATVh-<62PK=rlU01lk%qSjVQ<`LYEHLtm%MA=d_d?(K^qd|Sb|3Q>b#-`n28EZ^oRo|FiXVoagu-OreX>J7so*g;Uz9D1T+mR(}1#5nYe1bvNUBfNW|eBeu{YCyZMVINmh>nK&u4RuBJMnsJ9Vv|c0lEMBOG(x_T;BRI~!U_xr1(m$i`+%mY!8n8NEiWFpdGYj!-dGg57ccUlk12=$z%XKv3yo00ACf?wHyt<5muW$YxYO0~*6&BU2C61L!p`I;3BwGFe6TpQLv&}_Qe5p>JsbEM5Q}9SXfBYRE|;#GVNStb@QC`(0In`cH{J$Rc~;`-QoT1`{N{I@gL2mOBfgK+6lfC9Yy2bflT=eFbD_!~$q2hZSg2Zcfbaccwl!p;GK>5sj2G}evzSx)0M7?NL~p0zQ@)x+|Fl#zBxG3RbW!L4CdN;?bZZug?-U-mpF&b613mVl3FfkMuQO9U-%Z5Gw$%Qf0=4cyud50vOtx|OYVOmX7<j+$2{FXQ0U{x+T8Ew|OG-J=DeZ&*sB41~g)_XL8z*(*F3sDicm57`fG(B&1uCYg6QHSMomLEoopVs4
|J<8y1rstRsYX4h7k1;lj;{)>JBwK4FPo0s*xZJMXS@#M|J%x4HJqW97bHnrO@&%{%UEz!pcHhRGf0KVer2!B@iky2ejNMbuJnN@p)MkA-^HqIzAEz{8TFe4k-Ju*7(4Y$QnO`i1Xh&YF>Us%x<N#M%->sG<_7V0Z{}&Oh-5<p!a<aE<7$j*`vM41yJ=~qiLExJGjnp4oPoRM5>IE&8UZfz)>4m8U`_kUo$`Qjm$!DwcHvZY06F`~B7igISIHLZ?Y*8xHz@pyx0q;-OC7+t<e#FNo9htV;@uC0*`hnQzglMx={aPB1EP#ia@LtD;dqH-@0|Mooo>es04i3!y*bM%qL4XCcdkBvD0AOqu3irEK2)^6VJH|0r6S8nC<INb=bRq@3x&f(<+PzklW^L6^)UK!WOkp@omBI|9kS#uQ3%j!U}p1pI8efS**vT5{v3EjBUw3(l>$le?N%>BBb_yk7z5%fS`nJ2sPvS=KgGP-#YPo}E^Ljg&1Vh^!tnr2A-OQr&mR_Yh8Fx*<*^aa^FG=)+e~1!fmmZoz#4zD(v$FOI8576jFlkxCP?uJr8&V{BX@?=1v9e{3-LUGCeqz@S0!TH?+JomZMy^cqJa>{e<fMC>2*1m83|w69JxpqKBEI&lz~DU-6`O|oI*s_gfDqP#lOoHUt4lDK`sCKQ#25%2H5&<E)i&Kp%@<llR9bGtMlAm(>=xwRU$f|{!;1w<I&C^
<+13Hy_+l);W?$7p+*A7_Z+YB{mpJF>m|@sY6|sFip|}lhg_`D8!~TJ2xHsP0wm#!c-=$yE+YRSXJLf**+Ofe77Ch$=|b>@S_7(~4e|d|;fniFg!p`1vVqd~bJmy@RI@N1nd$z+7b;3@%rfKPa%^h>A-WjMDKq+P|K!OZF3N=bI3%x8VKfQ#q3(>I1#N~`twvw><=J_U{zW^|!I8=VAoJXvBWhTRbzQ7bS1XFLzoA2GW~X8Qzkk~R%p`XFn4?(JT<-<kf!DmdQbE|wK9Tbj+h|3Bdy`h`+$;*NV;ouJ3<vG%U=mp_Y^Bhi#YJ8ffP7qoQyd$a_igH4C^R?RaKZW_I`Y$)-{9p2SI&6!ItQes$~SyMNo@S#^<JbC;xLSXA(2Ui(^&@l?AQ@Z?h>iJYP}+x$t3g?ayn#uD`EHraD)wrEYJ?E3xCQg6ABlLG2qlnEr39D0m+@v0f&q|AO&pKQNCA-y|xpW(&Ar3B`?jF9e8FvN|=p*9jGda&_j-oF|18d_oqmV%$zTDK(xpTts+7rnF{7PqmJXD#o{am!d#{O?FK{k%-3HE9!?<}COOZSh1`59xHK-v3mllG)Pt2##VNV*dvpmPUvpDa<MPr2)PZcAodo1+c&)J*59MbaB;?!Ar!<5V<^;rpZ9^FL^2@*`d_-;{n8rW)3svk%c=?)ccoA#mYX6)i9D=RR+8g1CXwt&YH9_vYr@5d?5}uH#Y~&T7
e=e~_Z_WiqtcnUKaS5?wr<WXu8b%2Z?=S^hRc~*Fqg==q6-)*bRtOy?J<nNa^@3O@LKZkp4Ym?O7ex1WhiY7LQq0JY`M(C%F#WE8kAd}3NlQ4<G5pYWI}1(+6_YR66yVT_PmJpK@`w+G=KX!i#IYbS<(`OrD~s3%=OpDprd2`kp6WdpE)4D5$eGFDYFSh-H)@=13Y#*Xq(P|weqi}Aefvcwnx(DN)D~!o_vbX<&cS%#vY((aEX1{%el(@A3-UHr(5~wMQ8yD=^L54`$m3<ZIqxjmyPJogbCxk?=B{ZdzbI{#^-vjVj|2Jf7eS89s2Jx1`%%4Fl3yMgLqPF{%$$N30!&rD-yO7<4PR>O^Oz;HHzWPF6)58TKFahrrVr7T$^L2W*cMAmJZ5J*i^vB)J)Ex_mFNU=N%2hlKsaEo;~vkvIBxDv`{dTU6OE|KWHL!H-`?2#hsiCKK~PRlga>3_m4gViQ98Kh$SN~=|Arvy5(j?MqaR93wO|HXy|y@_d3=7^R8U=-%D?-*00u>?b>vk+%<1Vdbin}%ge_3LPxaZQ<a5azC7m4%RGU*AN3g_^yIUu%e5m5FdvCJ_UQJ?e<*$i*WE;;;@X7nYQAE@)Kmm>S6$8dnM+KfB5v+fvcYeIc-HW;^04%jFN$7;iSO<wag?&!Fu4WFGj_G!F82B5k#Zkj{f<cqLFj|!rPXKNII0e<q!Pw9#GKBA%;Lu<H*Zz}m
JB!5j(^^;j6%3a<xFd|M-*Q>}-h*uRXp(WvRzz&&*d9#Uq)xN!X6bX<H2AN2M`5*or6+&Wk_DOA_Hc2Up|=-5(|7~K(^k~&9pZ^AOPF8(n9Swmw(E6To&#kvYuXi6$Z8R~S1b;G8SSIRygV0ouL`oEa#DROj19969Go1PO~DFEP*^fl*8ZL(yfDs%RXwDCy8b`EN3Xz*lR|8s)V*>@9|IDzh6<-Y+;xW$ROExbvVKNX?I2CEVB=eFOj}M@WpCTDgcTmY(Ju6HZ%n4u9a3^&x6_y##wSbIN`i4DAn6lyl9Gkdjt|;gLU{`1x9xw(DO2OePK*nz2Od9Wkv@8ZSK?!`wH5tM(;wLRvDd%GoY^p8u-Ag?7ks@n^QQH1n8EGasla-kGL|k8d0flFh*|P4+WRQo>^;RvOeyrbpZC{|pCOk1v$Ni!nbf)Bq}3xGW7BLCOdpEzdt~3Z-(d#n$UUk-!uYL;<LzVBZmA~dnp_KFSkRajz?EfbDM%kLCVHzyY+_bUhz(C_#||P?PMSx#NA009l+3Q0<rQH)Zh24))I!hSrGxID@12<2<MJo{dy#tk9o~TTlO%joXqMKAO@p)2&Gz17?gvN3y7R4unGM)bEnjqpS?w+A#&Wb5+ZiwC1)3q(&8o#GlPqz)gLEsgZVcwa=z_#8b!2wtel~TUAv|o3L2KWGvRITsh1*H0|JP1doBN01gTcHXVg>Yf#bHYX;$B(?
#}uXzgezjHW?sV}9e6Cu=YAUg8`iZaG0F``CR(1xC1bztd4cBJb&GL>BBvcUi+y0|U4@5Wcp}ocsM(+G>BRB|dG_;7HM(?iHzd3wV5-nU=WJlMSk_51%ek+NO%iG4{AE&*V$L!f_%<=$$mXI8T!Vc4@iHfKV<`rZK;?keiB50UL$Ez~mn}V{IRDE4BBHuhAfk_x4Zvh&dt|3FSv~FT5fJECg+UMk=Hd{S>N9;s-FEqmtZ<rTssRU>Uc_0epZKz(1usmLGhGqQK{>1<Sv2hyA?bmLUVR0h#tlkZv9m=yT>Gu8!Rqs%$~lE;F!+0oIt1F259#C%oKbF}z`#QsX8!~Xi9M<^zN|*0ip_k)+hPoifjTeRlC=qWTm1C_L@K!W56@U?;1N$PNS^{)+eacNF$s%s@aZ|9`cjgO!MF-=Hm|^#p3BF}tQvxD`fD|48p=1N1?@RM!QVn42F0%%yOQF?M8v=67eU<9-N(S|D{a+pMQbs*xq)&jOu@iP7rM8~poq|YP8?R`paEpNSsRXsM`O+1Y0f~=95&ld_VWv0(0iP&z>le-1l-0)@)~rNJ32seQ}TH`L1CEz``vUY<xW&N?x6MdOID;8?8HjGtOwISsSlx47mwKwn71AyZff!UP+!z*d)F~RqlRM=_^wD6EaDF>7mlfpbh}Fb<~int%>~yK1B+(k)a@UBl4AZVbM8@uV0Qq}<xf%_qRl(rh>t7e(nKJC
Bak<MxUfv+hXavkT^HBJ!A7?DSCaVxv$hgyf|#M?@l-;YCC_5I#DiChn7E$ACVp{WFeY`~pZFhYV{!kT$%r%3;FoE7w~`)}t~6)_c6bIVFT^2+kmm3>K-jW$D-i5u9ZZqoi7?hZm`iW{Cn_^QPzAt(6h)e;p0|zI&VQCV$yf}7hjz)|pR(q97oK8Og$$Y4nbP%d*O?YVpWfbQcoc|;1qJOqf5wAuM844rNt#FYUh-^6Nz&FD&~s}CmL&7qIYvR<n_@~2kliW)b7yh4?_LYL#(M8i&h?dk;6n~Ndr^oAFvb_X@iOc3J$P?)mQ|4;YJ-C*=ip8~-6=1lC8cES(6Hc+ve0%gzl_JP?WZTJ+KF8vgp7^yYc->5<d}oA=Ww$LYo#(|xKw-*qG3EoRMPJG)QOV5+u#YXFbah+0%J_{C*Qz8U8tA`Hb~NQdyu+Oo;*h1Hi(sKiX>Y!LUyPjLKh?9<>KSYM-oA-BJ5VUO%g}Pu>Y+&$Pz7_(-#L25kgo^G3T&7dh0jEU3+G`hDLnt?Of?;-O{tK)6JyYBk)?W<C_2^`!s0bX*6Ql|J?O8@j6W?GL^ZrCll?l1i9mOB5|eb5ut3-LC5q#0QLk|TX1<G@miR^^%8Jy2}>Iz=?3JHZ_j-U!ZIcv#g{sYueQa?AE49g#uQ$JhUc`HmZ=3r6px3@-IGM@ooi5nims<$S=4X<Pn6+`A<9nY&R<Ckmk3TbodCI!
xPDEB^%dFPDISf-jBHuwKTT$eNBA(kp;tY(ivJVI;Cp;GP9c=t*VFUD3f9!Jkzv{K^VsWl5Z7y((nFcmAL}b|<CL~Hsch=B1_s#~oe?MzCOJT%t^!d+%eB;fOa|JJkP<kN&cbmi(~BM1Xs+E8W?#sLCeDVW>(kXqnIM2~fG(;@7Jpjx<MeX*{tWUyQVo$kP!8yOHQmIQJ^$ykLKy^89x-iAa3O>jFCbAErsr53QKAae6O)-CLt2N@aGz=$X4Xgyj+^4S1AL`v#<fn;_kE&I6W7>kfgyeTyBqW(&h9kV)z>J@K+e(5dEA*xDF6Qz$Wd*#bceer=r)ZDed9fzEkDwB752$DKV`7c>SzU+LK;i<NlU5?!%w~qbJ6*ogQB*GLv&yS9GBR0E(Zx<%)d}Der(f`%?-oqms)Co#q9kKmet(5L&a(I9}?xGHiM@$q~eU2h-rW4vqj6^d;cSYR3&FeVNRkDHa?5~sj0?FC>7b~m%pKJA;FgXy|Q4Os)-kN0r%d9zn2TjJE2Oc@To81z-+;7$?tHaN=ReRP$rl)NuRS6w=dK-U_UTeZ5epFk56HO{$r?c1fNtamF0gy`425WmjId57nc_M#3vL`0ci1RN?Gds7NB0SK!uV_l+xL$Z{%dH#;eUyWxy3S|6wl;QI-s8GPXyMrT0uBQj1O+<|DgZdt$CD@yzEW2z*aXEed)7_o>xAmw#Ey0*1j4hhNHqCRmea
Sz^1!*ILo8bq~v>!*&Z89*=V>wa^O>Up$Oq%$1`JCLV*s)*O=+?K`N2h}&0E>-R}FdX>f3>o!o3c#K7#OOj3C8)5^vOq&zAlIwDss5Ef?#FRB*Vzl$E?oc~btZr01slSi*3waqSz2RL<gUOjk<6`{&b~dLp>(2g+{fL#sI-Iga?ZRxst%U(0Q3oui`!68d$^3Vl2QQ(WZIT(&dX2|<O(9-BY8oT6qT;QTiJglgI~HmZ{1@)PEOa~Jqj^Zglrizye?M;edyEs7sRc&xPYk(?4uL$D>VRBXN^MOu=+!^6ZF(}u7^hLx-ENV~#GxAR?+4H<M>6t@=XMlV5KYo8Q2Ex4t{jSSjc+tsJ*lzh)(eJp$H!c_Y}Kf5ukT_)7#Vq$GsZ2q!0rg^vDm2Ld@ns1v(1HMh<Q_^=)3h#0SBPbwUMxMsMLG-G5-hcPuM-01i>Sarrl!wbK?zek%<hI4@7+w7_Vt6beO$8M?@DMKv<hF<`hjN{&=lM*E{=*CT|Yh^U3r}NBaG+WG2J!?f1kVQb5h>X+Bbw2-0}1H3Rm}f7wPW%UYqhhW?oV*Fa1ZrcR~(4m|9=$W&DUDD(%GJ|LOJ`hC^k1g!<L3#goMZXLUWm0kTV5{w$=8>MIyij=kjKq*6#<ZF{Bp*!88rgYUqY)JizZe1yPIKLO;jyPYq|3y3C()sN*J5ec=1jBzx!_Z5mcM6-}LN7rK*Ii}HHe9DKbCgEI
JnGeFf)GqKcfkT@hr7{<O%1k5S_GmGMLAO{r9Sa}oR@gUm`NT)_NAXqtHp`-;Vl8u0lo+_fe22}bUB7vhL^BS5xex`#5U<-_hNAq<lR_d$lx`VBl=Mg;zP1@WZfY>3P9PU4j?pFsS$odskPQ%OG8j@0eJdSJMN9A+9cbIfa57U_-L~BVkVU<+!WEeIoaErTiUc-SZ7w+WR(c(Rjty=<jH2T9VCdXBp2u&YF+;jd3uJ`?vlM`(Wb!a=K?8KC*>8#`YU;8YH-+rV#MFhd%dl)!QO?}>RqS84c~}x^{EslhVU;I$vOzv)b~;5g<J@?1Q^NdD^Lbj8KgFk50Wr;X3=`Q$jv)E$&oV+@n#Njd}1RZ@_I-s{iy6$o`=W)b2*~@y{9?%N@fhs??L~Iccwb%s@0avfLD<5_?uWK#W#HNJ@zfhk<IeOU@saDp`+BrTLu;xK*q(GgjIBj=>HY>SEXJZto<Yjtf+*p(}&sAk=0s2yNkT}+yUSP6-|RD%Z)kRw}?dR>3ZZ*3wAbGkwk;l9<<vH!06YWvPtH0J+%A+HHXlo)blvk*5`maPuH4y>Gx4%BmzP}nIUr0tW=j5iz_R`G}eTIL~&-_F(RA3B^k`ZBaOLC^B&8*T<Zde$epBZG?P~dDqk#=sR`GSrxAN5dj8|0YF9)^0)#wRnDw<3nS-iAjG676FGj=k%=a1}c=b@7`ULGZ&k!6yAZ}oz->T9L%xCti
m+CyAFeP(wNM2G>)(Pz9v~iQB=$~nEyQ`D7g=%{FamP|Hrr?jvfAh9E4L(}QY|l9F`p<=53pex%nY2hvE#M5;e`tiS&9b1}Q+NF07+Gtwx;WbPh30I!U)RVKZTDl5XY1wI)+_A{r#P{Tv0&I3T3e$l9_>n*I~7oRjP-i$YH1YHle&e>wi|h~>TTwOwN{Y&4sG>=X*4uRtT=zxcmA9q=WUQe=B@*bRq8?Ve=6?SU_~kr8CZ5NcyR6q1AXIz6%`ElL4m1{UhEC@@aGK4DequMzAG?B9MYe<C$!^4G)~3%?|dQnh)$g|Lm}!PmJee?K7yHauMLg(P$_Gy4?jCn&s<J?qaYcd7^8m{>Q>%K$~8E9u!Kto4)tak9p4@duOuum{hgOIf78{#&iuG-{bL=%8p<lj+dS&?nzeLq_-np~>eU|C`0bgd6p>G893;PYzNjK+M|^D<Phpg<lzYidnL>v;-SinTn3yQo0e8w%X_H|h%448lhX8jnSsh@@^Q{S8W%f13(JR>FOIpS`6`?EB;Zt!Ok;~*&x;)=R(}dxgt~ZINpe#h_xtg9>D)Z>*(>N5uEGXZ(aJ2-D6LH$an6@ggJEu5IC+QnS4HbmIM=DOooJasiW1=Kx>j&2{>>dMf2N!tWuN0H&eJo&UHTnErDmBnK*%UuwfotQbpm`{5xw3lp+lGm4JpErFB&vQ8&z#w*MTAD>BgX6Jg`c_IE&%qu(@jy?
b?UY%*(2kJYa7J6(%d<d=!V>T@+lR&NS#tF9X9Iq$_83c^E*CMhEisfe=V+MP9=A^XP@T|U`(Seil5GHlq6g&*;lj{ER>`-cxL4W<)PL2wmSW({!=zcd*h?pow&1JnRfkQ=EuaS&%FM`q>X^ZK=og`=r^&bZ@yf`zo#<b&rP8TCw!v4Pgi?oa@4o+Ai=~*3<qD6cWvHJ64CJ&xs*Q`Mr`hxGw5d<#O&DvJfDsNnRX5JuO5>iu+eBxB?JZS<qVB#JFg_#n)9gt<EGm=KLOd+>nqYUB#*v?!XE|)3M~H{H)Rt*z8qx6C4mw~NkE6~ja=TpXjX!V0Hr%)RszRt-^e|XQ=9(FKgb#R(4|qe#}gJQpAjOT@r0cy_cLJStb!)!Cx?eC`uA;o7sJ@`1cd;Oa9H`LDmKUq8H^#EN_jT0d~ISkw8DmxZfAIL$I<hz;2s^Y82!SwjGGb*vVCiTQA@9U4d?%I^JjO1@Iwkk>@T3q_<hMkI#8}{owrl(va?7}u-9wjWjrMM%s(|M+av(X3*bGy9iU8U6kwDFS13zf42VYLz+SU35WEmWW#wn?$MoTW6KI@kLLjqltnp)bWadnBh5E9Eiy>Vjy&U0&QBK3M71-nbQ8vo*#x!<DE(<y07Ps4LcuBhW*i7w4oE*j^dTBac`l&i6P6hfVvYb9lZuse6kx!tSVdnZmAp9=Mmc)fw=JbQr$XY$mWEU70ng5HkUvGfg
MttU&7$XBtkvvBl1A1Fvt$ece8UaoE3-<!GAuNU2PY{%HFZ_)kGR+=DM-6q^67^xo1{<6J+(#Em_eh7d68QoHI}uznacy=XVatfT8#=bjKcCLjQ7u!2LNjE!p$q8$Osn)4V|#>;+P1Z<NJ(;Va6$^z|9*q+(Ushe`f0YPM>~L0DJG+L{@HQ7&I=|;Hf?Usw5x?v!bExt*xk+f6{3i)1y@F7WF0EUiNXD&RuHC9|Lq_l(2SC_SEWpAd-2tr!ijvsg2Qz}w333{Fc9`xY%%tavwEKUw}IdqfX1?V34`!pLj#)*QoiN?DHUmIb22(6tFaDk^A>RS#|C2Zu)n<N6E1JgxnMN3P&=_PL!w=ZA%<S$=Q@buM|a1(4psNbH0P6Hpwilv3}h0s4#%lkI|a3b$;R)McUPH(xEfLghxPHeNA$Zi3yA@$!e%%nGXl5ulQnY#0b3#Jz9sk^LcSugOk}u8QEF7;QOEQZk*E&imi--mL&N|%=d;dh7JJSlWDn^`cN$SdTn;K4EQ=$dH?VF_Px)Bcli?&a*k*|LD2<BToGst84B5raLe{SS;>on<Bsrc2HVxoNnQsfQyC@iGa@5A?@jp^JyIL9}BhW~0v_!c|+5T1h1~8n>XaA=3q*nfED|04uloD?vyA=dN*0&CC;xEk@w{b$0!)Xc>?YeBPS>YZ>4;FjzqpfPe<gwZU2^@8yAst!6e;_w|<e^oKB}zYIDe^W$
C+Uu>yV;$)4SAue^HeQRzS-UdD!HxuyxF`zYkQP_b|J;@VPLh2m5z(>LG;^ocwBh5F?knl`R$(se!If#wK-Rtwe_ntNV}_#avRQ}p%VoXqa|e-a0YYq2N!z`8i$&??oyZDuS?0(<>yyD$;6b?ar-MEkDxX4Qd<nKz;v0vMh@M>4^!I$BaCp(A{_JB+r0(E=|u_RtVuhnx2JB@?Elq}Lu%sW0A7mKX0wJSl*qok`ZzByM_As0W-i+B#^!)*Y&lb6#>NuclTnsJP-S&%6G-@#tp9P(P`yU?JnxU{*-|bvJh4x>J=P@!)dfvR83;D(sl$dkXK#UlJFb5~kWKu)s@xNvFfh}E$h!GjONWL<NTz=%$DuGd1@L(>W(uEk<3g&<G_}f-L@eF!cb-g284q0_l>0J}oGL&;YkXZ$x=US%+>dG`<{3x`>jLRwi+8@+v9cc^qS5qmxfJeCY3m8!qDoDj(n$sRn6zA#+4cD(OP7`%i1fiF0?yY|?)Dq<C6mL-sK1YGMI6YWD!DW|cmMagRkpuApFQ=I{M`TPyn2Qzg>VPfk6wRN54O(j-gbl&iL<>NSDlc_?wm`Poo?A2FGCg#60vc=@7nXux%z*d5KT419n?)Mqit7m&<)gtXrP9frwQTHC-={F);D@78F5u`t2j^b0no#+rU~l-hSP|tjrQrI^dorld&o&-KSRkg_3qVL2TtsVUwrF6h-Qvv_OC&N(K$Lz
b=J?Gv^wUy$H%h+bS~LBmPRd^#nN9;|IOV+O-5eO6a{jYClieN#iDS{*9TfK_!}(pFX!|ZFp6%IpTF(888be2cs)x436gWnhn?ZPQ>(Y*_Uv(|?PbKGWUtd)Ik?{d>&XU5wD=c+s;K*AV1p`g+}qZ3=1LP;IN4<;m9KRyakOJrVRTP?!Qi@>k7TMYaG6LCFVxp<9j3gf5yU**6TLiYAd$=O{>=4rx+Up*P(3VA_PzRAsKy>3uu_6+%XO>@Bica-$kfzhpaVixi9V<DD)UruZp5LsEYh73+$XPN>>X3z_a<gK6fP;921NCUrPa%{xo^=iX;{vX$}OB#R-RPJL(<Z+jWd)+C^27*<Osw_0IBz02jY+atQKP_nX(WRT>wP05guxJ)m!9)ZBP`3l932#z5c#H%C~#Kvzdep$iFP>zShkSm@k0xf~<@g6_OR+Nk_D0HpljQMvx|UsvE|ZDb8cJLV2cRdK8U1i|PiB5cdBm<9rE{#XCXdS{NfZBT53pBinBt9qhhi!)TO=cJW33i86vrc$DsW{P@AD0;SB5UM+ohHv{r!g3tgFkJsFxrl4sE0lX5XsM(@w1;7wW`$eJ`Y-u74G+#n1GfFOH>Dz@eqR8_Ob;<?WvEq3|==)F6;Jk0-uiK9CC5d8<j%fdQsSof%+;$x>R7Mj5x6S%^l^V=@3IOkK_wp-ye{3oNxgO{uISP?fllyE4Zo<$-Yt@fWvxP9V
Wo<igsA>aJ(}}zL$R*EI>ybo~I6!7xC^r)R*+Sd2gs#%zels<LFzh;@YxVwlLBba{Z0`N-w07%Di7dpLh&v+Re&>;9ts9@Fc6XmGNkG0tEbe~sGh@}3gJ|p8@!0)Tf~w{)r3EC7ZVpp`m0r>haFR@PgSq$Cj<36j;^3cm6o$JUwl^?<Ff4s^=8wUm+E>Y*T!K#SJpMiMOXJq(`{d}H6!&r@H4JWQ+pM5%Lo_(KgKW$WY&{QwZWZ*w2@EbSOkVcEAx)FtumXN}NRGYOo(i4ylp`l-P7cn(?ls?bz)?|=$84fo0I@EU2}yoj&FE(Xvz_u8*~<5Fg>k6lXMqmqwmn40J#GM13ZXhNY;;Si%ADcMS0F?2C#@}jsTP~@+=4o)`m{_6Xz9@uUl0(=KL2HSk|}peZY?03H|j~VT<Q~~GG&zaTaJfF>^1`mmtAJcD<nc91oaevbu>c`Iw?!LOe{?EF|=6gmG+G;nSx8BRb)41LJ^YB0y>Sj0EO9LS8rD2DTd57P}VMwhUbv`KO{UZ@{DW~qF=*F9i-|SgU*5M8_MIOiPkrEtwFME1-7lnl6^sxHbQ76$gpoOdGUCW+Ra3vvgSvsCTn7BKyAK7^-XeuJt~UVCraTrYTg+kJY6=<XKkG7d~7!~Y5{Y`>G<Xh1XU?cmG4ZThB$Hr^w?j6`w(Y^HnVGT@;f5s?Vs?M4IWefm%@|xk02n3--HS3s9@_9ch<aT
YBAMmR@^F=Zf~p@Pv39ayQiZ_m?Gi%=q)~*PWX{AF4b}uu!yEruG^I0|3U=euDo1LR13d|TnM_-EW-a)Vp|*4E`j99J9(^vKDE=yU>UHRAh^xPz(_v)W0dhB3Qo)1c>rfKxR`Rpk-d@qu+0a7f(Rq7FsNomzDQrQw)M>V*=XyIOk?NAvv_jJv}S_zRCX?vG**IyBh?;=)u_)nCLJm*<**<nti;rnkRd`7^G7OzsLJKZ_Q{_ACCzc%?NOY9Zhx@SR-lNVW;E7cAxTt~^?`%Yk6iKaB;4d<Fc8B_zHH;{qhiK=)Ipz-Ga?2-ra2IrPudZv%R9+zfc%3q!tw=9KiPwmvE^Alw|rzCCX1kYiRuk4lUx|^WJ_y?{i^Ix00g(TrdAib%)Kn@*_s(UzhzT_{BCbcEr~=f+B%04+`Oz1sIG4=zDOjbRwqFgs~wGLF}ObW&|S&(q*X07hl{QxRC-GcF3GVn3e)rpfUWvI`nmGSX1T^3TPTqmc3ALB!?}*{Zg`VUnO*4wiPnn#?Pz4_7uY}L`@5|XBj6bTpK9k|JF!+P*eI@s3%iL<;u5C0`IwOw^<5kzE!}F%ZYe2VTIJSu@(b?khOfE?yhpoCCTxSP9rW+xptPfGi)irJKN}d&ma!n=&DZo;XB}*C7FUq7qy|X(WJ{No5s`+^?v+2Kzn&!vR|CRD1oSV01@kr1u(l~qU9gEnEEd263{V%L3<S7LIgu_C
CmtrSqyX`rH1yRkQ}pu*1lXNI6S=bMrQVN%&T$f~x!=1fPcdW<&LL7*q4O2a21`0ANOwn71WBZLC2%&m8@)c_w01$bLfR9Y49?NB01*x>apIhPg|^wa2b(5ca+Q|}EGNnTq5q8-Y=cJL&4JT2FP^3W0e;1W+`i!iF;?>dn8iz&4DbNKuiU<80ENp~=_W`vhQQDkDD7@QS=pgH`&@;FBE5sjy~I>dw&i?2yov}-0UjZhr#&XO4A?(S$Y8puc`6kxf%Broe)LTwSE1LES=35kVLetJx{b!=q?kLME2CaNLy$%;HMCyHs+4Zqu)k|$`~88TU_I(Ni9t|yyT`oWpY-2XLGbFJ!Ylg`>i2J(W}5E}VIhc3Si-B?xMh%cZ%q9Y@5CA07q^s;?qmv;2AR{j-`YDia?fEwd;eb<*WBM-!2X+X=|CuYzpBuVh2>{0`ep_8csv}km;Kw77kf5*+g-ta`=>re)FpMXoqv@guF+0?;#woOw&9nGqBPV(In9aWgf4blK;Fhu<w8a7OQ<uWf<$JArJ%F6JTCm&WSO*B1<^k28w;cb8(4{Ag=ZrD9#msMeWlh@S2j#R1GNINAic1&88eGscRqNr0n-TnH=@Q4=YUGmd|NrqbL4i|Su`jf#?<SP(x6D%M4;iNRP|&KX{ng!$hnT4gk1ys?Q*&Py4+_dnzf?Dxo`8d<X<Q+Rv^hm>Sz+j?gDt3GpjC@y&mJpLq4m#
tqSM>788Zo)q(*zo#yC7lZq~uh5mMb(rOb-Kl9R?Tpjc__5|K(w13l<=y}tq5Q+z=v86HmLEj6^WR2WL`!FkG;SdUMBqoGUvpFo99qMSLZM%9yLN9TA!z6WDgRW5d+bn=n9&$Zx?SVt^dEnW->YB&LHzBptKD#L+1+<V>RR0AG(cYrj)R8!L$N%r<u0T_Yj;tiOv1h-XibDVt()eZr7fZ6o;mn29;)I>DG&|h|^esZ&kLrtaSlJtVp&rygX_l#|j|UGaJHS}!S0<YwQmyZE6e7S6Mt4cQiVYVHDO-uL&09re9zRStxWSI%{k`sh8!0s9ZdSm#4TmyJk@DGgKSjx2rF+i9<U*L2*P@(7Zu|V$sSOa<^LiYu!7RvQbyupYL!TA0GV!Di2|d6ZVPez^y9{1cI-oX1ENg&gsAj7)5bbe3L7GH9ws@%C`+uF8(+oqYN;foyw#X64ALBfZwrpjdCeGQt;3Dle9m=9Fr+F5@79vLW6Ke46C}Y6#AKjln?51G_Cu({~H4{?Vd*tCN*px3mIK=Y@acWK_ZGbC_!I|nMUfwKF{KCtyJ?+Dvc5hhm!~d##lHW*~lKIA%AT8+sfR_b1D<S++sp@i=*}pBi+?-HBuT;$j`Z2#5IP?!K8&~7PsTOH$W;4B;d2(|Y8y>-Yaw6@660U)3T;taQkv|x*SV>5cT}8MEvw~aCg)uk(lDrOB1gdJvp)zfp6_;x9FJSPR
Y7Z<A<U4rj=U_C%U>u2ZHom9Z`7w7eS?eEZ9@Lic+lKCL*o>qKnoH#0DwCAVG02N6dRr2YX}rsuGRvjw-fGM^g#&yKO0y?n;M}EB;q+-E|DwaV6IVf99LD!LI#Va6wIx!k-;FEvbfMl*;czGw5@Om(1PO5uz{{sZC*N5-<{-b9Myo19k)Qf;*75+-k)Lp_UXl3hPkwJlI*u;=tR(fL`yaDdWzwug%K5YkcGrc8)aa;zW)!D4zVPxcKm3JL$zZ5Cot}eP3tE=ofl^(3s6>E0SQ(6K$h8C}qP-WXa6F<K{Z5lYEhY6uF~S5K7ukv30no_{-QA&+(fwu~6E*`Dx{`Ao7<Um^5C>>k+bY>pIT!E?&2y|G?<=~vKh3%E0eE+XgZiw<iLF+KvVP9zmRSot@OFX>vaK(O4EB{NoE;g5W2!)*_*wzSsn*vUwjlp1jIoRMAB(C}P(`%w4t-fF#h&@AN*VT7&ccnW6*hxL`~W_ljlDg(dZJfYaZy?*=&N85FPxRQ7Ik^c9ojhfb2I@nV;sFd?&(T<_ej!YYw;j64uUVx?y+u7NI#lRDgZ?}JwX#Zw;KMs?S0DM?z=-}iu3V@#V5Xz`3#>6rnm1|8pF!rDdghXU>cFQdAO8eNJ7eUn8`h;xeh{zbv~uE%n{t{A649nb%#i(xYJt;hKzw?MZE=(w3(GH*A)2;>`&amFMmU#{<i{=nl)amN7vH9h5kRR142jj
>O9K6_--7a(B-ds669FDkdytA2})*k8Ppx7dt;foo-!?=IeZHOz!R2nia>A5ka!s5&%@u87DRLkt63dVKGh@sP(SW3trsT9w&=M0jXEQA!&>0_jkcpOWC0ns4g<eyCitBcl8@0XhBH1t=rpy5uQ17m|FM{rM~n)uApU%S8VL>@a1r>55#JP+kQ$%eUM(pTNy_<RM7(4Z2i5AVsSYL0A0L|wvb19m9q1?)GbB`nJ@`a1(P**r6!-{7_95nKygHl}LUY+ql$3!x_tCZk%am!J$<&6QE{)YeWZM;Cp|SO5!Gg2auO==Hv00F&Q9u8Ql)fvK_2?lwr9=nVu#~iC$TPXkV;O*)5kPAFua5+x3gQ4u*uSxx__c1OXj(FiEmYmAj*3h;q^Uc@)(Dbls}84kD$8=<%_|9ttu|i92k8%zDgXN-sEnY@L!GDDYX7h763RuW2a)SH-!>UF1uft3g^Cm~yb*_`<C;>5P;k(~4JwAt2nlRN13(>$l-J1=?jO9R#RqC=_19u)BtuaP!TAk!U5@aAQl)yXD~JYs8`;^A7GA5>d~n(FNKJmwE;n>t*c@kjx#Y`10=>c$;)r6|DodV-?NyJcc2U(EqQ4|&%W1qIJIO0Uy96xVj(tr1!InMk@6gF+3c*o4f`>@RE}SgeM>PDK1FBi17!9!6wU%IilRO|g`Jny{DCQ(IlNQ&E3fSfu0baNgQ|?<Nqi)Qmp@}8uvs4t&
*`}0T53a$NkMIbjWn52jla%3u4NMm2l2)8BvqFx0aXk?HdeqN<qSMp_7?!$e0NuvL1hgp1dt*T6cQNf#`w3`qM4PSHc2Ia#K1aW|-@g8X*xe3Wz9b^$c(y<m4w-iAwB0M2Kfxmm>WmYOC-DKAeY~OPhVlNR2(F8f#Yu&#R=?@^n_2d=o+nPHr?kG_en^CPdBhy^I>h39wi(~6UFjMJVd=;M(+`_j{cSSO$Wi8R{r~gsm8reZQJ1<JKwDxE{t6vd1am+(E0YODz_Mhh@S)~8Ooay#mSsctx?F4v-oN4%i~!SA^Iyrv9|^o{G9Z#$2NdB06c3?{TtA(*eiVGrc&ifeYc}*4%pC>-xZ`P~D;e(|i>@w(=gOv;eMR*h;Zw?od;dDcGT<XmFH$hhG`=E<dZ!$p^DWT+5V<SAgd??$xR+N!WeN58i9QcDOTyftd$z2fbZRNl&AUg!>ONuH_8V9asy3iWii9n9slJ!GV44JBA$3%6BLXDU>_{vcVzLz(9g)auc6w`*ahiT62Ail11x}ni?HE(R0$c-{V)gGjM}ZvrqA)^hP{<W5BH@D;zGyO2+yDS@lkv-v!7=l`MKsFjJ#`)=!Z$<W94{aT?|R#l3_&o1Q=?X87%#-(m7lBe)7*CIxa7{Tqt>R~92^yWM1&qm$?3Uqud3?BoG(oL)cst9#k99kylutdQ9}W_{fU2!Sm5$UK+bVo>F<?(YB<pKP4VwO
E=xn|F4LOncDJ2&Dl;n(B30_r=UE>+W4LjM3yOmP^rk!>>46f3>*dQ*(VK2CS?Op3^XU197MfOIM$f0^FgMVSE#f2;u`C@{W`O|Si3`uQfhZvtrMG<ut9ObpP(x@%p;l`@Z<Rr#ND)eI0jRdJH7=>oRw~xN09=9<g~kDBMWx0ZGKqg-($tu3-9yt-hMvgOI@8K~)JR!C_arg4du=zH30c^`q)x%;^dv;XA6RlFB-Ko~7d6*;PjmN>GL$D3zzD}jy>+&N+y_BsS;+oKtxBOyd;(ip9cNbGF9!l--4tgG;+TW+P13AckOrMG*FHmrwou*HKIt7y#RMp+6J90MWEJ_u|GU{a4|c@cd4r!sBX2MNm}<`4xm5QM_1$!<sme6YyfZ-l^jBO<6Rkpkvu@tE=Y;OfD+XWSmC5B23^wN#<%#e}q8F5CBFee$X0zNi8{Q{UrQKm26Zff<wD)S>BD4BVn9bh^B)+wwGlz>bYDD}Vsf?{euec?MUqU{GZS$Xm5M{Cn;y#<5d%Qj^gMI*0u4$SH{94NdmtL!3b`@iuhDhQtg7E7<fyb4ZxH=y?4BQ5oJU>}mSZ<SVW=EKJxwr(lp(zGL(!``0a~#V=3D}~8joK%?b?CTUw71-s@0N1o#Fg^NgykX+2CITU=)cv&vk*g2;$-K8N!!!r1FQBBR{Dg*(3#A_&=5$cow%n2xX@PnFVBHGRd3>g2v%G@7-G09enQPs
Ul02RjH7-9OBgR!FZ*5LJam65o~FW95Q8JE%k-<+Cu%ws`l!76pUdG&dcQ;Y1|%G&=<6ii>`ECHhoPx+^6LJ@==~$$%nT!fZP8-}CqB@Loi?Q=-xJQH<}0)AcgYVzZ8KDIG?y*8pmzw21lTs`H+PRFSpfYQ)2}?Pky7aC9*OXUH}3$lS!gHAvPn6}tMMY4=8$rYv|O78#Q3QBmJm`Pw5Hrjs}Np>@w^PU02-89o1j#QSVh34qh+xM4Q8OKd-Zg*CvUuh;{4>J3M4VXhHO(uB>os_O7l;SpVA3Jf(h!rlbGX_B(`sG?XmkT_?qM2IguH+Y?D2rn}6`y)}d#OQGA;n*x>KlgIz0QcmX!Q<P{TnGM;$5(@6cM3CpAKIOwW}sNcvdlTrGU+MB>QBH>bW#w8u(qerVF>)K26Oqqb<0$u_CjtCkp+6C;`2olq)B757OoB>}a%{Uzs$7r>^9g=YNIiUJcwZA1gu4H+~y)4EU_r{-JiRgf&%(m-gIyA)$b_vgj`Wo%1qzEs|&cHgYOEk*H{AO%kD5zBHGzf;?s&7eRrG3uA>?ClK2eXU!mA_)v3BDGQ$~Ou(c~2I1=n^=>BDqHEgavqvC{!rwD-1&KE+G2=9?-X6VXM+Vzf^l^?l41rbYI1qbuqd%=FPj@6k$xr7#SRTy;zT<vgkIq>K|i1+8hhVt@nYG;W@Nb1&)Jlg$xJ+wFx}y^Ro)?HHJA&)^D<h
T%kiR+aLomKE{_oX8rr@>p&JgKg9}w=@y2eViZ(D0QQ<FHByQZN*zBltb=@$f3&p}qq&6{(Z*<8uDXjMu@R~UEz>_CY4BtHs#%LlT{*{O8oUap-7lT{`(idT>FHSkmU=tgi^*$i=9iDht>P#VAQ7C$_@}DC5C0}|zW~1TkJf(k4tH)Q_(27YG$w<cF)pUhLo97MVFLtnM=xj?lh?XLm+tb;w*b-3OSg$=*m{_y#@x?A?B7^N^jJY8ztqUH^IMSvp_9Jh`Sf-R4&K2h!34zJTW*HH_V`_2c{bA-8aro=eZeoTNk>WFjH9wh1Zq~7M`47B?hE#(71ZA@c~rUE7UuW{)h9S2xkN_n5*0;zz>(Lk>=7+p$l%*var*c?<o6sM%T@K;+-~A+#J-hNQhBp9Rpl$!qJlru#8XXImIf|>iA8C9J-U1t?>LVKCD$c!Zk#ReAsC6}vTT3mCc*?woFOQDWRuFqJf{%MTq;5+7V$%4;ZG0>LL%>%Hv6Nn9yu+p`&QKaciWCdVU~p6{q^<C`LH%|wNi!~x;c0A@<j-VOV15$K(h5BRGDgC?`I(4!N}$=iM0HEii2m%c+C)w1z4A_6Xw+24*+|Jc7=Cspb><jy2zew3y4Oz<zYUS%4!*A^JB%p+gdXU{^(u5Szx*T_G71GL5FL2#QQ+e?3`VdH|kL`b^j2I7zhh{E{@8TUk^myfirwk76<fPD1&>1>Ys<e1OiV#
(oBEJslYO9&RAXr46o0HeWBojsNnQNM@sefa5U*l%g`_WnOG!ik{eRO8=wzx4=$-3(pejIbMWy`bZd#PbNEJ;XyW`dTWafNMv)80<iu=gYpx8okbuX0zpsM9{Jzf@bs?JH3_O}mjuajUdK+ZGZBO`6Ngvni*0#v-PpG;S{AO8|wZlyD=W0hkm;r^Ey1fM?&Xcb)>4)!3wf)p4LWpkOhtqdOaonDVKq71enH>-)BT4%rbcTwM>)$blvr#R1blcTL*;K%crR|B+(9y@ab_B(6AJv?8J=^*iNRYXG-o%^e(wY@M3tUoiqQ3CxI^R)?wTgy!*qX1XSc*I{K-p>h(N8nBp3M&X25STz4^KDLgu6(LJPliTlAk|3)W<u@e{BGPHz!jF0c6d91VWFYfZmZHB==x8)#dN>hg)BbS|NC8xkrHpF2HHd);Ggq|5fW^1KEO6KC3+3aaj@;-^R}jEvY^-HV>I`BW>zoE#ihbqCtCQ^p*ns=_`=xV>Jb{b2Afjp6-c1JVpm9*|M<7Z$!(IsI8v`D{T>8e8=5*pOV20n@moVCLf!#An7xyn}Z#Ca`Te|L0U)Q2SoF>;yvNfro{Q~*#=~-lwv5;Ou8%~#!-XU8IiY&lMM1&Gdh8x<^4>?#)2q$Z~MaS<nBU%0`axcoyRSsxl?TF^Y_1TS68wb;CS)}#aeRxi(Z|7l6Imxa?x9QO**%OG8z8oR{V&-d;laCv*|z0
u8I2Bsxa8=1E%4v&--lOY98OKTHDhKo2U0CL>wpEO<cN2!j7SQ$&cY4_=BumM`x`c=il_AMP0yZGwu4*d5moKezJ#Mh;mI#G1QI9=9>38p-a8~&=T$o`9KXNv%dJAg|o=hfM)!lHt$p^56~3)STwVB-Of+7<^n^fx(;H5684xp)7WU-esQY{LJ@b8;nDhnj0V^x8D-lqBJgYOuubEr#cln%f?_F^WuWb#8Q%Sphizq{=p`q-H@SJjK8*JFh6yL<vh(qHs{Bp70(rAnQIqT1;l(U|?@%t+GAZFoCJq%XO6t53Z(ji>>AUDJcJ~P0L(V#BZk$G%ox%Opo2~&Mkexu+Naq>Ma2*2jrJZV%XQp>LG}2%Lsuqos<CZgFPGhW0>EB1a-zsz43r#By({dG-fu}7vNZX7(%nk`2CG!!RX_@8yUG5YV^zgqpHXv)GbvxGuwDKfzw#gf+-XhQQFxKhnQ1;sMy(F0}P}by3E;~k)oDL%IswhLDlJPBtJm^z}5VvR}1ePI*Dtc~F(oEs3pqTYFI)6}o&^D7`nBppK0Qd{k*AD}W_;<P!n`c6;!7!H>DXJnK{h1!g%(IF9#7H8`c$y+;s(O0Qqi`e9@8-UMEoCb^uDXSvA0?d~9b1f1gL%`5;Q@l9vT`(p!5;KFqWHO!&zpAu1PbCC=t&-imGiXL=1TI4Rm7UecHrC!#<63FUFarE$L>Tpu?9*U9Y)vi$#2L>
{?{wL@tBre<n6jXuGP<8EFD43fGD6n?&$<7(!y<^x8G5w1G+;?PA!F0qeK~P+YJeudm&FAMXr)3ZZ9`V&D#|IXyKP{kJ~43&{)!b_(3ZmET3+O{u|D_>lj?H!#AefDEy&K&hZewQ_lSTIqnpxPakk6e87<#YVN3{8;umxRkju-<&y3!Q>tw>Kb`tpuQ!Rgg{bS(O50gi(6p*tplCP>#2wn1zbX_$8;4o6N!=38+R{JyL+Gz=<<B|&c|&TL01`?j+O){@S6}RvVJ_d6N6PBDV!3i;rKB=v^e?dGG~ta&7O^d+CRN-1P<5A~onX^G0&X{QF1se==2pT^Jj&)CGgrN97WcVSo-}FU6r(+jK`C@$o2U5{gz;%GGpgfoh2iheEaV#^qx#)kv|CJ_+F-A%76mM=E=twBhn(&iti=nv7gU+9f=*MM&vldn({VI#rGO0r?8n9+gVETlmI+B5s8;*vg0mJK3o9mjo+S5m^B;m!qE4(nb?X$jE7i3IK(s9#0%I5X7SN>M*DNPIg@3yKHOPhSeqgb&jQ2XHV!~B*8ivhoK8()F*5(}R-m<yY9?I>i#+3~z$Ae1IC^wll4Ch^_2<g|QOr9HyK-Hx9KK6e6`0+uAG~rD&#@Qrg;*U6tvwx>CpTtVrGl@VAA&w-Pf)rnKrUvEw*QlV^U%FiVlfa0^Isgh18##jhtuTsxojLF%W3`e4714|R=VHm2<ijCvJo2vv
6Nj~>ZmU^dnqpMPWd;%I?QD%EFww)crwZ(X$uyIS!H07EL8RXvRH~hO^5998wR<N((N1vS%EQ3OOkPfZyvKDS+#!Z17PTcl&p|g9kidW>6#TYjNi=^TPX9}?U`H452j0M1CHYv%ekRKYH7iRf5lr;lzezH*2cpTDwMbP3+;?oekuwIn@=Ee#a7%Z~iM@qeFI&`$By1XZKbOK#?P$Npe#HXwHR|Csiy2Zj5HY1OZH1gK0UUu?8?TzhU_qu_iT2BV$@~H3h^mjO2=kfqxiBx4`5M(1P+manV$cqFP<VA7l+-6_IJ}Tv-do>)?GokS&@7{>YFhHdTdn69mJ{0$?XbnPhQnS;!K?!UcV8Z<VlJrtC>&^uHy4dt6p)%xjI&oAoVEW9^R_VZAQc5JUCh7ec!~~Cl0v&mQ{(=at?mjbbh<5P+MEA2VAj+R^47#*Ip>r2D(ccuytxWfoWd!PUWmsec>|Utbhh!z7HzOEtD~m}Vv`^$3#R%Wd6ZW1)-rbBz`?Y?tZ_azMwK9L5d_#Hyt>D|)lw{cVxr_MzEOSV-OeJVakZfqqXS&ftuRM*m>|o|DwMfpK*|FV`u@Oj!5vPo_)VUTC@w`hm>>b4KgWEA0@pKIpt>^@9b^X;FcFEGedKeQN)2guF4nisJB@LI6z9Dq&SE!Va5})O%t*{s1*zl4<RVS&vsK7<Ilovt&4-c$%mA>dge~eG^<Ld}V2<G%2}IYX
uSb!0hXYi91>U-x=1x_qVoc1p(~DNB=)op$@}(NW*N(rjk`lUBG)sq?vZ{o;HcdmvKFAaZW3LM%Bl`A$X?&Asdj0tP!~yq%WIw%!qE)0VnBp~4>2qSl=uzo-Kil4kxv_>*o17ttCE%ETg5q9un*h`ngK6{SF7CuMC#5Q_qghH(F#)-iOHN3$6v?(9ykYonvS`B<tq>JrTd4W<^@jB?u;~?bjUK6xOWFA^SwRuMwaIKRtELEP^h`?r4FxBc`6rHLrZl++V`Qe0H?U^hFEw^ep%hdm)0Y9Tf)&5NT!?Hz_cKXr4WdQpPPp>hO0VGKt%UvjDXXP+D=oF^su2zAR2{t4i{=+#Fa$}UOljNGHP;RpH>~(x6a52wl7asd48DSU`Nn!Nw0-oeK|Y!-{rLt!vNTqQ*=77{z@AdJ`MRn;whDwoh5gyLZj11UYY(dJ_*q9h^j|K^tZ4_N4=^FfI4|h{Y-q5DfDK__UV3=vQ$s>hs6?BV&h6QRthqNB#P3FJO)HDO#;#x%9j#~gI?E_woqZyFS)m4Z!7Ew{k+1CByO_Nns{yct=A<O?DFTB!<(c;e`3*K={bdhZ)PTb8AwaRlvta_}{{8b?Dd@}tO{W~<tXpxUkZ{IlX~!+OI`wrBuK_RF@c7iviFnZ<Ro_-vZ!r!q-(I@9IKC4k4Y|cv`{#U@KN5l1dK`xm&v{b=&629KeypNHvrTNiZ>%*D*SMHE0*h3x
qF4O^Zsu?j02`bNirQ7n<Uq#pjEid2#4f-!ZC(*VAx<9`X;Rx1#?HDZTr-m&n&td=0xjLisuX>)C09MzQ}KEqx|TPnBo0Z~6(6IS1-##69i?{Z!j}0#v_<IFP3V#0VB@~W3paNl#giFP51qTGUjRVYVzvYSNnhDJ0tfY=vwpP`wdAikwE~&7jYo9XktsacoSAXDZ>T$WcJyQ_w9cHALB2$W_I;Y51eZ>CnC!`qXH`PRY}K&Y?stj^9Os39TJ|9;GB4@kUH&LEP0I5_{i#K<@M>BZGzydk_G9Bqot3)ZgJ-Ip-h<OVrRoS;74CZwNUR_iL)6#RqB5B)Yyg*s!<vTJ{pjv?UzK}TdiqN+Idy31S~t)@zJQ=y#puI6qu-$gIGf*}L?Z_5_{DA|nP_dvgDB+NrE=T9G@?>P*HsQ!7qQ+qROO9qH)DvREcVzoz8UKOhgA&thO7PtVx^lZX3>hB1?F&~+j+2|64`6q92xjBI8o`FT3K;lys9`AFE!G!Hh86*ycz(R7R#Wb-Kzd|kz-{k$=fbsUJasOiSNZ3rNtvt>h<t#yL%0j*wDmhg^#P(FfLO){tVTDh^=CWeO_Hhe8V7_J|ad9Cf%<i*;CCM;kYZKMm0S}j+Xv31x7Hi<Gk{*#Js4jAs5bwfEm?u&Di3aqDgvu#+ZA!iUQr)L4zREOx>$^@`023_SDTSFFqU6KX;2o0x=$vKJJc$3r41XsnLE+
>1&ML(Ggwkc}N8pUqtJ%P*^0*B3-!Fsnt7!GO_5(|4Rrh!`zjF@$-@VVNDhysZW$n?vn6)UAOSIb<8ZZfr)!U_uo4*!doeLt#dx=S#)Et)(3_|r%E^C0|v;Zj}k$f>&~&-KFdT7C(pGmpoxF;mL?ncbUai7!^^&S2Dd&->(OyH#f_q3GT2kh^B9%*r9Tohpu&|DS2`^N?O>{!7!@e#`0mowN;x&nfAP4@p=A2QYQ*KMRq222uX}#S%3HBf->ODl|73<@jKp}Cz8D1BX}w^b(?EQ>wTX0n2&jYjN|jcK#+NU3CtCmgg<OAas?Uetqhr0Jd$=Y}Lyw56onUrf^u?~&bg0-nmC$+;K?Zn`I8e;n<(8y+7sFxzbz{V^xz>_gd<n^#8B=13T=)nc(L)rdJ!8TU%?%O+Si^}V0&vu1k}PR;MN}+_!3vCgR67gsT>dN;<n{4cHEH}Muq(o;c1T?r7NTB!qSb(%3$&JvrTlSzyG(Y=W!T3haK0^xz3HVJ8RM%HS`W3r!?bMz@YE#&SeJ2TJIKR~82{YGa0fF847?IuJ|{&n*oNUwxT=g(^k+Xn7PHECsmnlv`ID#n$ilHY)Pr(jD1_5}!#L6ZIPqZA(~UZL3!?3MZJGIVym#(5pX9Di<~O-=fQKB9XYD;er!^*OJP6K?=2gwyw9y9oC`IV=%Bzq6)EfzgKc>b>E;(<r4pYQw^|Z=y$VsiM$w-Xa5(MaD
$!6aiicR0}d^p@&4VNm>Rjc$e*s&K`{0-COUV>+Q3#2o)W>_k>LyXMXmPThAWYz%g_D$3J><OWEKrVUBV?FKdA@}|;)#XODr?NGmr)hu&X)gmBZZ2*I1eKTVWGA@^TdA8K6HhWFp1tzX$}kVa5>KsjeG@}6Y<1~akFCHahl@{b>hE_E&bJwEmF-46e3HRtHWNq#u3|{c6~UC6%fIX^m=WdScqaXO7M0Ma_WYrV=|ivn7e8&&HOMy*+N#21{{|u@jsQaE14>%SXT~^<&BK1eY5h!DZ*%DnH}ue@1vn)*E3Nj^*)uG^CA^d6eXJ7&%$96#-I)m6S;Cu)p=uf^hX#$hfJ|m;&eJJ_swD~U8MjWSUgvI#sL+{6qQ^Z|+%4D<UG8?NAl*LX8K#Weq;y0IRWP)jUG8ye{usv~ZMwAxIHX`$ZKLYko()OrRoi~($7`pW^M4V(DB6%cD78&Vxw0(MsC5!TOcjmdU|uTd4yqV8E;Opz@uq99;zhVYE7Rld=%+*xO*Lk`bE|O9J;Q0-!48eufHS-dft2{=A95k_6&AcBO8xKRUU!%-YJ@cSL(|4gQf)AQ_H4YcB|}5vui5NfZDm6_NKfxGh2`p@=Y0GdP8&_Eys&<$uERy4TLQ#E?ve|uU|7@(4-!b9;DoX~(5xMT%3qzNJAlTiss120(>t`!X*>Km8jLt%jMAoVO`X4wfQY<4L>e9(Ym3!s<K@Ms*Y}E1
^PF-{(%gKhD^mU~AIai`HP^6neuuAGqa*-i)6CGJdnSz;RcoW%F&WfJ!Fw8HLptoZGXyuELLQvYS~fh3<1j4!S>1Rv8m?4FgSugrH-K!xG-Lg+Hu#H7dZbLJxItHWepj?07=(0-4%5NGKYq720HmH<yCcqqTn*o%{|tWKmJB{JIaNX0Qf)!ic$<e$0ID7#y&0Q@dHTC9dzDoN@ucg2Vl72h1E!*Xc?~h3Xbv(KVpjYsT)*-Yg{5XABJc5s=$qXPdgNfMuQ8(SGLvIwTefN2@QM4o=Bv%;ea^yuO2QX;p30E3S^L7nhnOt?js6Oy>Cn}3MTzkd8!P|5H>%wws{Viuy)@S`d9I{47KxhG$uN@ZYVwltbh+8<9zRjc;95;3_8_a-rwCYBj4%nU?UC1?R%ed&bRa6SD&BT6>4y7N>GGO(I_Vm*m_7=3g97sua5?bA;p81xs!_aw8H-T;I*ZX7Y`6Yo#W+bds1D$t@*9W+dZk0SM_!N!Ou>ak1IAz2ur@;}8rH7Tl!Gxpc|bim(hi7n2wOl6cSvXSlbScKb+gz)vKdjT2~x0axIx??0Mpjb+Bsh69zq$XV2UI=^=b+x1~_ApOVll8Vn@!=l$hfj{t~L7%xbI_kR%S$B2)j`sSs8hvl?H=`;$`1rYcXn#&S(i40EKMta!BT94Ba+DYz~BCB)46SJGj5qSBv+;$*N>Dpl;S%+?Ya64L*#o8yY@v+<!E
yS2P$sKj%wxEP<89(lgV7A`^@)D8ehDr`8e*5aP5`1?(t<h9EuuFnybV?WN$z%Z%=2Y<G+Xe`klW>k<Y30Q4=9^dz}IRVNGK~zv6AhuC+{uQ=+&_UwfPyXu|ju1&)y>)j*Z*`D1mKjf{75YHFM*v{v)mgnmfjWiN-vrfWsIYy4C&!;KC3fS|H%O;P5GV=cfc}v$T8Qf-wM%+(jGQb_*o|Udyy!Hag>-PS02)kkPp%zg7*-B%!R2p$l~NPc|E?0PU0ctzm#}{)z?N@D=}wdkie&u>By+yaJw~V@DO+6Mg$BONac}^#1Phva1$a)YKAc3?%_zB7xM1@Y^*rPK(Y$dCiCVYFi&ws4VBn6A#b5@nR4H=+iN>DgHstsYjZ?1V-fyrMgbF!{1^V4Ms4J@u2Fow<a^B}6c`6&Su#PLHBo^ULpE8$gIQD@Etyb$YrEQ~IdDuK>7Qi}O{bL^xTy0?CkQ&A$sJXbH%8i+Be?h9&W>x&GDW-^e&81*)a9GG>X=JdIZzg&4de<IfYk<pyKC!`}SJ`+8V4F#D2xxPFXfPqd%Gn%Emczg1g;GBe`w$BFWMT_!^v^+zl%Wmc2KGPZle{}jP_nOkdrD8Kj%*EQ3?nEe>2t5!J4?eU7HC`Q^rtz-!~XTy--h}g?guW?err+ig~OYr9>IVnxI3i?%|LAf^rikzS#H4MCS-uKQ5Dm+l!r#96!Qv_93ZGH>NaLMPBI8w
<w__N@6c(;c-(mw_3<fCyQMDwkriOY62N7%!N6MW)y&-2oxgoyL~fAcm7uS|+9|{=ZeDAH7}VestR6K*Sp*2RL@Bi@2R593!~1X@p>LicH<+N>OdOSYVb=wb{8a<Ma?BN5Jpr5oKmP#az}srb6yQvYKs%*p!YH)Zg3D)aEE>vFDJ7d05VKnm&WFuXqSOF7Y1&~L+BL`4$NJTNso}gI9`%MGJOz%3o<4FH=j)Be`>Lg!H4&nNtxtH<&4F){8NTzPdbp0@L{-eONeBOxA?YZk&QG)4-z!9=baM0j2ezj5M&mAp^$_Q===j-#j|`yxIhv;{a<(tDtuR*Rcc?(PNd_t79apJy$p`+I);>SQc?~<!aT%$@qh&`|GO;GUC^yj3_Y!2*NxnF+oPJ;dg0?mR4CYyJhvev%4D{2;Z!7UP+t`?|2SvgGY)3&w9ysJ#b?2ME1V_@`5&#3&XC>9mz<XYLzx*R_0@2Jbur=kXBA!fExYkz|?^&Wl4esnWYZ@1BbqadA-XFKjzLyOK-gkKGmo<gor&3_g2kszK8y(JelQGS}Z`o__7cKvxRo#2BZe8R{iLU~wmIIGVh*>H&?TjG<N2bL2h#KEo&^=%QG)(6J5!<$T%FpAu^=X2qh&gb@k$$tN>KioF5<ZIUOr&w}h)lftDc-Hz)Z*@&iqeZBYB6G4(}mAM0de&3b{XLJA%<$-cp;xPK`sUOi`Y#rymb7Gc0x@3
9xZS5Uno?1a{GkwX+@g9ApC#E=-Kwd+D>U-;i2StIw<I;)+V1FEET9CJbN=6>o@J(jhG<Vi<-1cjR?nwyS$skhl#b4QU(w1p$eV;sn5IlVx%@>$}^*}*~ck4%%weHm5~!l{8KG>tQTy;ADzxzNwr}Uh&l4OJ}rniZbeE9QPC5~Ou(I-A}_e%XA5f@O}a_wE4*P}1Pr7~envSrMkA=dy?(XWOAADcYG#cbUjMP8cnPXz>`XP2;cq0F<@Gr%sBBR%1bJv4xMpJgmc2r`;(*?GepX7d-8AdAztm3yQv{c2rs)Rcf_Is|uZhBClG>8_xOgpQJ;WVSf)rN@EYF}ih?i8fa2QXnrNrp(H}b%NVFBqA(gwGx=X9bh8;pJvd<8XR9LiV?72b7h#7CzC%!ye^e_So82{3{UJ^0T!4cpUGFJ?1L4g99WuT_#B$q0u~F1)SCqI7F22N|9rw$?gd6JAO#st<_Q_5f}4UI(eQu@)F(&kQz$eL9Wu#w`$0>W-sw%({@D+?lR!WB^NhYUiR1htkmiT*3<7`HjRHs4S}N9<&C&V>JuTG&0^;98<|DP`vJ92FQ!^z+2DTO(6C?#A+D2e9nRQT)fma?sHD@XZZ5q#GQVw!QLT@-O$d(z790W)4d!WA2<VMm{dM{wWQyFjiRzDIYei?Zg~h2EirvUK7ApAYtWpqsk)>$Mf-(rUVD)=oYmm$44ZRVof%H*HFM5xi%KXb
<i`!sRDt^0mk<$RGC>Z$;!Tjo!Ex6AL`U42jeO8NZ^taT%mmbpt4h!I1ZVDjqf8^NDp!TKvTy2R^heHur;UXCuTaQ7@gP5ae8MOK{PgVh^yMe(cw|a;6EEX<OYowg-{gd8ihFuIa^!GJ%3oi*`K*QHHHy8f-Nvv^YLjrNYrUTFN+f!8!tlP<GZFX$shCw$<b`!4R#ckHUc3(%_A(dsS1at|E<CURua2ZxZ8W^EdHHScBIMHKk<vo@{ew?voLti7rD(xm5kTT3R}g?arr^;gaP-)W_#8Q&xDnuE2mC`4s?vF-_J@X6b3hKXPQfb`K}L!SrrH!t;MTU>P!{JNG;%76v@~X@T?vPa@hrPbMQ@`LwH^7}B~kPeBrkt8WwR>>C*KlLBc6TobUnxe*e)Uj1`vYW+H=!CEt2ZL<@It0sg+ltBbAkttG2kj|7oe|NA(uC$SN-N3OYx5X7l;IQdw^Eq`La&0!M~Vd4}mfc{Ty^upyPGUHtRLv1rGEG7*uU3V4dIkWP1Kq?gND5H2}olZpZ^R&K3u5T1|$N{@pRQz<-k^mJJk10i5igLat^E@?QDfL7~xX~#i54&m&|;g^C4vS0U(!$~3qo*?x1TU3@WjmqgW1+SZD8QXT9K`&`;U|TOA2_i>Ze8+(A+M&{eKnFNm7m&xyHDE>5(<0jIeP@w+ID)@zC;kSz*~umK2a%1l2eXYSjT+drQ-x>BM#SO~(m0S;
A1v4gVxR#%cC%inQkz9g74Ox!oOm_SnS)0cwghf7Ci<~_D}iB7p=x!J?WULqIm|lYXA$dFu2TB)cZOUtx}=h8xriynyE|C0Gqz$*r(<0rGaD(hM5DyiMYi_-+eW$8Q_#es4LVmFnXQosQo(AP9-w@h4+4tv8OgcHPKs{ndb^><UQQ91U45!jZ;Qt2y=ddV!rj_aTFE00i52u`SIao1rhOj!r7XQG?-CVG=}pLka>#We^Z%)vbKUx{?8|XzS%JBqXmjoDO};>2rO}0Ojy8z3-R^1T^AN#hmO33A@$tHNKIN<sEOc;+Rt&qh+O>?DN|-(K=TrC$$l}ZB*tEwi(3Qsy9poYbgP1h81Y0EtR4Z%@K6~?hl;VC*4*&Ws3&hZLkO!_(d8!Vob7222x>omAgHuphu;0k4&}Znm?Bc;C-Lv1n<OgL2b?*QN$Mk4e`B}Of_zNMBQRMXgeT$o!2A_ux5pGml9U>@1{Rk0bdy^e>M+M5c6y36Ez-UW>7C9uvyt6rCD&Dk_p=rB*n^@IKp)SRpED7uG^NZsW?(%X3XGGdQ<F_J=mdr54@$dNAc78C)!8jUE_>_W55(7QyH)5c#^F_W(nje<r=FOO~gdp>C_TxJrw_kV74J=otxrFh7Wpm8#vL-s{1ByL5H8eyS_{hxM8AMy&HJ_QDQp?k_h+HRO^E=QwUyFnOB!e>aB7h{=bj~l}phj|HijG<RQIu#26f4JJ
WTPFT6y5^QD38OlyAx_js-Wp5VH&c$BOfs7H7UkKH~$m<R1w-V2sAIegfnRm8}rSH)q`0Z?U#5gF-}VIlF$cP`romtoSg)v(DA15r-&Yn6BR7i@K5<FCxK-9U}ijiVlq#VRYT8V04gy^B-+$#)?Z;D$Pc4dfLYp$6mBB>ZTvEIR925bRyvX)`Gp)Nf6o#8tv&iJk+X|N3^kk;gB!fmrIdc9kB)t?;ftWbrB8U`ke>-BEMtgqswAXCO$)@YztYhqP3O=b;U6hJuJ~|N-UCnhZ}c!+rIeXC1Xir(=^arGiX||!1NE%UrHE2Ehq6~XX4R!ZVu7u*k*5MKLe5&QamjR9CAbQQ*56M@`~m9d6<W~kE{Qh>Yu^q6O}W_1&L$;HV{D9>l;E1q>d1RO3+bHr5Bf5PF?lETr0rYEG+f2y)?QtUt`-t{WDbVkARJ&CZ+KI9?NQP0n}!B)yWmBib5dvVMG!{1%Hzy}&N_t=KA(cv>0!DE90J^pgetHHW`;Zh#vQB~$+Z?$Y;q_BvAq9-R0%*>q(+s0iDBS5g|Qf_l}{e8BB1q+A4Tk<R2CA$7fwP(cNn@*{|SuG0h7=wg9o(&7&1#zhAFYddpG15xNpLLJh?olY`GY17N7@T4B*ckyf3l!Cto9TT6hazmoTkkHTim%nX0EAyqx94LE3D3)G<wffS8tnkXX2D*A<jz?^u-82Nc>0uguWok*}0Q#c6zu?_h;U
{-En8y;{CW``uy!p$Vem5_aGtRbA{fWwIjJV|VbD@&k!sMJOqzUSPst-l2kpeP4_zAjz6elc09gF7s5V+z`zJg9RMoidYiCkr8=0Pl$*a<r?Dfu5Q{`vTPpvujhAhW;xe*H&Y2kMr^@i_n9#^YD)S{tGLTnvT2=913#yx<X>$IoD{^q_hN&dz=3G<;Gu^(n59`j;TG-{4Iwpd0r9jv5xKT#q*fbqxK409+Pu+nU7fe82Kvzr%w2ChR`rx-=fS?kJYSo1Kfl7^QVczlJj?+^efoc=WUYjlyyYXSQW@Nu$}d>kxwvh|d$f_DB>4Kr%2A<~)qRUw^tv88iVZ)Uo|@<aP8!mVuP3%nv7+-7!>htD{5*o$QHe|aaKnT%cQGww7OsGrlRu=2PB~0R#w=)8m<v<e5&bMq8=d{D5q*&9@*LAKkT0L*v3j9<pqYOWWSQHlBpRcDzEac8P<T`;zKji;mKF1fGW)8&m;|OU&QiN@x9rT%l{6o9(WW&@bwRI^(y?nts_WQRyplsZ8esEnPfvFWzJ$lJB%EF*o3N{H$@nH&AFZOIa`fRP?3+{fo)E8Kq9z3d0h%_8;E(^>JA+3~5|=U;ZB70T1Z5B|Gz3}YV&s)DLj3GV{H?b)oBr+hy8;$QUhWmFM%;z;l$>z63NELzcQ7I{TmF`AK#ZooJos9Mw61Toz$Z8pugQ(hx3snJ=~g;$O!^Dc$4O*gbrbn1#FzR;
LVCRy?nGXOL~E+;Gft_irxEJ1W7QRP!}=69I<lSsNVL{yW(onJv|qSkT8}~IM?+rZoe)eX2rEsLE)1i9r15dayoik-K0#2NiSQh!^i*~#y}@(MeSpUhpqKn9$!5Oph8`<H5gQuK^Wh&!%FOUn^iNmvnqfi-%q)Kaq15#haoah@Mo${sSMwuHM7G9U7-VRNKAGKpV?RbD3;T<w1&+vsx#qz(U4`bqcHF|bCm}wO<DE7lkl0DG!`Rcw$2G1r>$8la4y=yVRV<5J8xS2EC!X<oRQ=XXa8sedC@R9LKKnO?FE8p6MpZwJDDq3EH5+esU2sUXLcjaZi`ozv0zzpd%J&FD6Vk-de9HBb-|)q)D$60V%k{r8;t6p=O=}xEQi{6d-W?w!m4^8$(+3qEe^Is10`C-G=`*%f>y*6zgDho#T_k0-MX?*(P+}tdjChpnsEogdC)Y{a`!7AmpBB_kiXbuMr7<V803J#=Nvb8Flk5Pcs>|Y5*)niW{3h>NInQ4LDhTHz%2sNXsGU4WuE$y2a?6#jt6MB*1ZfLRv)Kct$fhXbFH?R3^4{QL!~gMTa77JI`hCv924AY~%3X|8Q??BkEIHVo&T|AM8!`(;Ks?<~;Q>ai|0j|*JA3HSmzL+gRtmp(QCiqGKB+63i@<Siq)5^YCd>eM?QHhY$Vy#1Vo&ZR-WQYbK8V(gR5QcxehfNXW}RJXCnE%a3sfnI8$=gmwdM>~
dF~zxf8Jf)r;HMqeGYjH^%%jer|4Rf!w^bYq4LL1T|+F+%1^n)ld6KE`59vpHcEeibs#l4r6|UAG=*Ks^C5+98Uz*-ooJPm4PFLMhA=h)`S-NE!;tVgT07Wr3ht+GJoFhfmjIyjnBqx*QJAb;`3|zV_#+JM?%F=L<x<1}zZOI_Hai-IRhTTG1w7=E(>H=g3(x*S-25mULmj8kPJd&Q-;gS5{6st(J2C2O1S$}wMsBehDL)Hd-)+u_v&x&z+dD>9f8@adJK7IoyV=C5%&zmeuPbaH@JT1&_+>Wd3uW4%19Dz-4^P!~#%2*?JHEM&L0d}j(3)H4l8WE=thYj&)9G9}E>!T$lSNE7dy`kPlGZ&elb)ki+E%whUW>mtjbp6}clkqO#udr$?JK}KeCvs2)v6|MHOk9eyd54#a?lMC|8<rZBcwZ0ElMS_7oUu#IE9eF2L@vnJ81I!^PlsU<^GIgU?3%DM!w;7X_as6kJAjyG>7?fLt@mT2|tzdhgX;-z(OiMHDy+vhY>S#ZfHEeNo(kU32j5nU-Vk#r8j4p3j#hj6QKX%vn@jQ!&h$80N6rzoqG;hv<tj+va<O{CCi1VOY@bkeBHss=+q;yyD;o%W}a?pH%Yna%k4hoV@8umktN63-D4uE1wN{o?SWb`H<tTU0SgWW&|V4U)B5J<@8N{Yya!H4kCmYX@<$`X5x>+>DY5#ST4xXR(Vu4cw@4V9{Ab)`
j`v4+>xLM4iVXfSPir_X-i@X4NjOM_!h)6Z{j}jt@eK7c+)KNCfjQ>+jW=rk?#0P+LpmQbRflF}_G-|SWXrdZ@^cRk+7s^~v~&f7W1B3SNpdao)A19_N{H;i_*HNAm~zm##|8~3v4y#ONM^u_0*)M-oD_mV7^O??UtlNK2F)<t8-V@ehzpUjSW4i&NYJ;&u(WaVM|3jW5~MKlJyvbTcX=b3h7r`>LH`ssbXWQpTRj~4Tkzm8Z;&Bn#y{1u0UU^F*O#W^3Jz5Or-5&xsgWm_?IciJC=q|;St*DoGkVwf_b+7-orn;FcGb~b;qx$HBB)_BQ{#C@$!JRDiJ^hVui($YK>iN~f`JV2L5~sK@%HA)Fbn<f@m)7^`o8a>k$YcOpiTdS)_Zkv8)vF-@EV|7w1wW)W(ypo^g#3QaxtHXoIk(3E6eXhPsX|<c1zWC<rC%Y9(E;++A1IrZDSSWX3|@VJZpC8%<?ofg9r0v;bK~%76;gI$D9P^<Uh(y1MA;6<!$lMrKQ*BgqS$@LfEVO1DA`b{7nom6D@_6|6pg^#)_A09Xy?@fSFwfO2@GiMcT7y_m|YWjpbaYb`aU@qbr1Xoh+!6=DM|rPt{gmifb?<l~cub%h|+QO;D6M@D&2l3hs?+ke?Q@sLuioPs?qZx0A2Qa@O2P{1w^uxI-mQJexenfyK@jp?K$PeowExD|W(q4j2^9BLc=#sBV2^u%QzWX<#R@
RI6hwZwuzB<lK41xe^f>UxC}E)>=aF4QYe1#BOo6hrYA$OUN6IDFf5djDDi_5)Lu|7T{ezvJRUxNeQ<>N`XBRDby8At`apY{O?7=8b($f=}Rc^u7)bd-+dogh6eX|E8Q`w!14Hs^*z42b89nVBuxK0&1Muz%1pbQ0bFFNIEx}yVH#o5)<QOy0<mif6Nboh$*TiIoIzkm<&V%)n9aHe5V036K|!>CVZqT0Ua%mJ@dGzERV4+l%T<;@69JOOWGNp4c{sJ;`hvQlVuz2y|KuM1jXrZhlmb9On*t+L>_ki31>k{#J-qcy{}soN@a+MV_qupD=<u{lC}qD>RFS2GEM?tXBV3}GQhtBJnK$Yl^NXD}$*o(=hNpi@uHnjxE4GVL8kqgJU4=-y9_+}UgSWm|mkpplyKNZ@9h6zC`imiiv;>tU-t`nr&-XY`x>~zi8A6JVZmCz<b)HT285d544vJ5fmgY4xuBtV614)SBP@pboR4z2pB=e^$R}Sd>GDyzwN4KxADMr;T5_W>F$=3Qz_INNdZ*N*j_QiA>kmN21#gPE4u**R;LBt#1Asx^Oc92JrEdj>(J&#wri!XEFUYT^Nvyz+I?BR0-qucPX#yq%mdBwvmS-`JJ+V!OT7KQd4vTd_@4ZJLy3*_r`rJIf#`>W;wh0}>L;aswIZ_^OMvZu%65^xK>MD6+4rNar7U|(3{_Cw**s0^<=cpnbrteC-kW4}zd
?6k{_ffS(+Q60qvVi2D33+bTAC<?W$D!}#6!~~6|Ki7pCU=)j70+6n=Vs_~1jr+ShVULxv?-usP&<f!y_IHkVtpyZsT*eHR+if9>g&62lI1St%{T6zI6OR+zwuzy`BL?<Tr%u@FR*(nEG#UQZeH(rvmt3uI6XOo);0<Q{wORL%0-SsT@;>V8P#qGueul5eQ*6|FOz-eDGi4N5UBr~oogV4<Tk>YchuLickjH~%UM3%X#i2qBkv+K-5v&?D=|8FicLUSfjh7a`y2}I2T!uCye`ehDCktOgk*VMb;oZ$_7<zpqZ6TU%x5H*gp+_lgAYl~(A%N<EYMF`di@^mpEA^^9m6X7f7Q2BCu_!z;nOHeJrUHsM>Z=Bzpn!NQ*ylOPPgY%F`v#a^rymj>f3jnzv9pyYau0}ONY|Gz48<bTlhXKULR&(p;#_ABuK^C>DwNiP>!aGNk_a%%ig_TazvI#9F=LU;Zw|$v^nNH&&FYQ0ZHZkb)m|Vjrf1&B#04)%{lBP-GhVrv#F``J;w9p*1ESr29+|sH^tMyA001$S@=#LZ5gB?fKTK3qO}|C{ZdA(=wIdlVd#ZwR>=i`LkcWZ5KBsSdEmC%v#&IJQ+(utyrRm;@5<*IHmWyJ8876vo48!4B&fM=TgjdE^efhsL0SG^?-0Z9)2e1f;=nEFh7P{k@*$4A~GHG(R<Nn`D5Q#P4P5R#Kwq7Td=2Aq84P4QcgIz_r
GOg2bV{4VUh*jqU>-7gO@w0T<Trnz`WC2mpeJiC_S-So5r7*RJfN%wx<dy^=)fq{(mB`<SxMbk3|HjG7!$#p@7BqGvkvzVR+L<ZzFI=yem98W49wHs^&hvr&$p5^liuOz$GdAnA+>H3jF>hQT3UprqMmAQSD*gdjU8w9#2{PpKAJuf%B!&PUm@`?tpkYWIL*=e4{n}~nPfDN7FCFtDH)pOL;moEyNuuAplZnR6PE^Nh7nAK!jGZk!;=wdL8no~xd9fU$-2lVSAQW7Bc=4}d>Np9y9n;~F6oL~00i?S|V2=^iJXb@ag9{M#h?+h=Y1U6oTSq&aYc8Q@EF-f9X}*Wp#gLQIank9P4FZKjLME*o3cr<=Yk}^Ln7eCB%VUIliaF}`Ye5C*S9IuoBM(7gq%sl#KzQEyT%ov5hlWbsLjJ*5A`HrC%1tAo`euD%02_BIca3P<-80b_$MS_aGfTMy0n(t8D2*b2yhM*^A{G7q!2<c*g^G+utaVfCbj;(j-_6vSt@AXmU8IR%o7DD?2udx;hzb~(hw3qqTZZQV-#6u)t+4u3GL-?a1iEDU2=hs9_Sb3odld3IW@+p4?20(AFf>8M1p+elTrRsgu+1GTfjA$VqiG{~Dq`0?xlo|E3OV5-aZ+?%)I52GGaFBX6AW-Y%*$4fQYR5O1&p{;Nz58U$B%1wPna-EIWOJF=4q(8tw9J{&DZW@DcW;X+39x>gpNIM
pWEa{pS3lG-?W}Q8$rSp^cmOFjh?~;tmsnz=^{SfAEn#9K;EYF)pVTZx?-7Of0@|WEr5wM!(V{g@QbfMccZ+aLpbXWrH>zfM3!PDS2H1p|6or*sD>27k(14&Z8^Ebka-os+8_b#Sa+sP5KnWoH<cVxQkL?MGZUe@-%k(tnf@FGCC;~bVO>=;O9KMo73#h3Dzg4qugLtM<k7|TsvN$XLa?<gJ1#VaV>C{O_qgW5oP$sW8X&Ng&ZUD(jSd8P$R4nDR_;93a>hahrQWrniy~u37O^PUgl?@hmf+PpF`}t#@k$HM8W`SK4y1KPT!Dezv@Ld>2{9a$3%p<MlpCn3o2uIy)A-3D4=!vHa``LymVEv=?>I|NL=6&%rP-h@W6-zVtT*ndF`sA95czqg0{RRGFfzIL7^WdcZkD7`X;@n{#DtI?-{TgFP(oB)J<&9gQf6Q$Jx(xIn&AL^2;#*;zL$Y+nZH$~WK=poY>M$gwL}u^^|`QJce1^=OaOu(nKcwdQh-j$68{hJYP#Jqmk%Gb&P-t*jZf@bv(J|fQ)w-ltl}c5P9EIm(Ed1J&zK8%Dj&h84}4$~FY`Uey3IIh#-h{S?@PBS_kz_u@%S82F4PNs!Cji)B6G`umjn5|9?o(@Q(3dD^s55oxNEXTqC7X>Ok<g?&2~iTX^hD=hG`H4;)0YkSc{E;;PZYqr`SA@A!xG|ueW*!6)9HM2iR2|At09hZHual
rWfh}w5?$d$d-oHjyn1qRKZYV5rd~-2=1%5g-`8MLpXCB#{c1_D8?UOT1oZ<|7DAAaC!~qiT~7hw^XC?3q3r&WobfF{T$zDH9V+dm5!X)v~Vg9bGa%@uU|TqbCXhejBVy9gUFqb+1f(q`S{GDWqDX7l0<a)=45hH@6s1PW*C$Z08B~LZX8|4r9VHSB^5mF#Hh<jg9*3!@9FH18T2tNkr#cF=6nQZ`nFmM{548_+G;QZYwkM6-9wHoD;>1)lQj8Oc`Dsdzb!hRw<avB%$&mJ<>Wwf>@{%iZS5xnWU?hb&||T#ZZo&FMa9X~9vHS_F(TJykzcBves+$b;w(dho!H%<TT$XFW%U)M3nDpyGDBdMy>tqVDDEZuYpnj;Itn9+$=n$RYjUcCPoQ5DSFS?Y67LIgkwIMj^X>cg&O!IZMoAUzbqCabW9R6ok*Yl+!+r9e<K~DBolWW=CzMk^#Vmcx9sa227|a}41`82(kUFm6o@zI(XO1#<NzHEyE2_!X5oiHpocfi<S+WP?-(meixBj-57Nv+ZngKvD7=h@b%~dy@647xy`^a%h+QGY^&wRkBW<H18oCh~4K)rHQg5n?ab~Gf5a?Tn~3wTlw+k7`Xj>vc6sG_xtNO6YYB`o){DRZ;LzCMt|RG5&LOk$a}*20P~EN&!03xhLFgF?Q2vI0ULUN=aLU6&NFHwuw!|KH**-Ql%1(yE3sJc|}dV~RAB=TErX
iZCOmH$1P@;)0}p(@5C6#VrH_`@*_!1}&9tND^H4r81NoO6MPFDqj5azadS#w2YVW6G8*lpC=N6O{>>z#}AQ{vKbBiE>1=H@Q5}{``gWPirHM%nOh|z!+OE!MUX4_>sHsoWu&ms;x<S^GvHd_M!hq-xtGDxc*%y$whxI>G(#@Z<=hHHp)R<FjQAnG>g}fYNv0?unt+NO4TI{(#xewz&QmN)1E2h1H+y3JPTHKuMcAbv7`8mIi34f-4Qw|bzF$S|&4G*vbZjqs#BBOMNc~zA-t;vOJ-dR}K;-N@kX*b7q3VKeth|^%XtS-yTsYU?bj^<+c8`QoBBcSWOsj=&%b$8F>Cut_+2wZ~K|j&g=2^!L+kueAGY+PjOw%Fh=Z?vOH5nU_0zJAtKuSpk0v6xACxzV-k2I#GC9X|3tIJOf%!_wlbEl8k$quinTEQ0e;K|Aulz#sRI$sB4>tH|P+lq<@PKwGJ%8*P?mce6Er^kVu1E!hz#T|~Uw(tSCW@?jQzEY@GJ8-Rf4bEyzNo{6Htj_KLu_1?OK28#iNK$KS(DT~Uj8`UWBMn_bDv*KKpEj$9W-Pa9*c}li#P5+gfj8~l0+{pC4pqkSA(vJ`UEkUyo$anE4zNwuM8eUu!Xr55TTKdzfNr+f9CGtqSP#!p^u7$VsRPJIk~`xdh=Grv9M18>IUU*W6w~cXfOF1Ws%zTaM>A%a_=NIWeZ<+J@4D%7&(<r<
*O9g3I{lzG;g_KxT)1}B3KK}WDhmvP(T+5k)VMPUTo)AV@`yzxUI#O%1~lkhzwG%x<P#<~yGg2>6}^Eg8kNRU;O|wk48<-cd?^4e3_kmg$Rw%n?$!4JqK=GTe<ycCLBslr>U0oB?$6R11~VNXtahlYUu&AD9npi-u`%bKAhN4`McvrqEt~(|e4DtBCTglBn0HdTZg0|G)D^<jU7STb4LaA({bYy{UNCjy78CTVU48RynYaqyS$LZpk=062h&eBuI;n4GHkvVkSkf8c&9m)2LumZu^USW8-$vmXcQ0y=li4?lKEfHamvptZjDL1;c6F_eG$^ykz0aEn7}^cR-4wN*)ON@Xow+;MO=!)|IqyBs&4>Z|PWL-s)@WRg{sI-ZYF7}leRqY|VMh1ROZcRYUk=$_;zL=BDIpB9c5Y8Y1fNszmbyCiAZB!qA;*f-BBzXww3XEw6`N6rNFd#~#-8>pOSMF8HRBDYCgdtlbQ%^2B=O=W{QS*7{d7&zTxIiH@Tza)i9IY@J!4$8!zm?U!b2Q)(MP(Tv{zLsa6X{W_5ftNMtS6*ml)mNtjiQS?0b^SwBc5S?~xBkp=OWbKO32c7Pocx9};P|K$reAH@1fW)o(}P3bhPm)-$g2B4;kb$&Awg?I#G<T5=$|)K*Scib=<3R8e3*tlP#&k?eIc7k4G5{_xcHho3)MXET{!N}L5uUu-z%s(8ICt&vS)nHdmnhgbX8
TwMLoQ`8T=oyu3#kzUxNU*dh9t*e2r{|j|yq^Ixs5n-{aOUENU%KDC!jwFBq5??ejXhj_AJ#6CbPa|gVaubj%v6_z4S?liin~dt|yzFm6`F}?&rsSazK;;q7RD7FQp+aR|r80r3FXN<C{$t?bO`PII&=oT!$lmSo88wSqxA#bNknVJAVRib&6uLC-Q8#FEYZiw}KQKs}HDHYy86vr%9j}l)c=*ku``W!l&Q<;+E5&rW_R2ghp=92HDPNKMsn2T@cMcj)h*q;#M@iB4A@Vu21bKEwu}8<G`RMB7AOhk$6%huejyL>O^&K_3tRm)M^D1c-v!RBzCWIFsdmKMMkB2{of1El=V{G%vpLqsnrIazEQgm80KJoqowKakaGCG05i?YTQWff~=;K+-)b4`^3MfJJ1@>^#%vCWS^Fy$$Heps}DRT>`YL%Y@fV+8~!y$sq$UcqMf&WoeP9-9=h?2YBxC8#EzT>6=RuycY_t=@mm6imNHn9#)Y>e&4#BZ|?%3ws|`rViSDDvTa%=ifJ@HdoysG6Q1=Y)-Q6I-pbe;pJ@hjZPN36jixWGk2E801$eFK0#^FF?wt_0hWs`65TKoyL^!6)Fn>^_Uq2~5Hcwx3%6Qr&&yE<9Jff;;2Ojhtmttb27%1GKMrb{hSQU!6X&5SKth7%Jokzkbsnws8PoQ02$vG@l$<YJfT*X-cuR4t1bs)G#q2^Ag=RYn&jAw4<#ju{
Di<w&MfEco<DgRW5FK9A?a;Ap4V_EN^+cu>(nUO1yVEWn#6`|~9iM6KCQ@5*ugM2dDKIDL0Z)HAiEC)fB=wHQ)TB1r&Fxm5tnRGWeVLRPc-1zovUM>}j5AzrGX3olTcZb8N2K<nt7X1M3=>>E>h3x1L0<3;n`GKLens{W7cf?x&P9}fc{*02vYLCR#PJD&1e$Gzt$Jb?Q*S1Y=Q(TuhDowufx{LZC_st|r~l?>qhYJ+bT1|NirS_CNyI=L0yOvPU<@8g`ysOKJ-8sEt%{~Yr>Yh{lSG7Z%r?{E>VmC`lNe;9AjH=h8Q;tcu!<uIeH_nFL{C_Oy`NHQb{tW^0k^>%KhK!<jw^i6_#$xds@+3rcBVj0mSk++bI0s{@?htC5|4g>r<wYcff>I31N6I{F&1CIaj`f;%@eW%d^N8RKJZ1x?g{=s%86}WM354f<s~<~XJW0bC8>)+AT{cGm|xF!d26eX=owt%#uH^YfBEtTe1~l+%eQMbc_T(|H6-RxC34w{xFX8R85=2z8J1kU!DWL7sQt+raAJL@NjNCTos8bs#b`G>(@EB~rFf=Xv3+YYbfcX{OOz5}c0qE&?t+~m0#Sy+4m#3R3k!yOh58I#+4RmXN8WkpQ~tXb5sXHt)}WqPM6;lnj{lGc7)~~hErfRQK)`qE!5A>;qALZ>o-Rfj;Tp+KGyiVQ{5X?$2VqrFLv^BHa+uV=3fYTmBn=I$sQr@O
#j!a5G6Z-8_G3E&7`|VhnG^5{J3b6Sb=<8l+p8=t(SERa8x`;EB;v2hyER-qKhYj|=Czd%g#<_z$4;sbi$#|O`%J*MFrtGiHC|%GRG1|uy(~QKB8Sh|&>aeBjH9y=MURb~4&A=LBN&q_eDG2Kb|5J8KaRRt+XEdci~T#ItLyGDMgU!V$>73A;`8o5LQ--{a}#)~l*7*dYN@5tdzn7UpU3<F+4jk^!8qK?jUUj*zEg-oC6^e=b|{Z`5r-TijE`fmhBbff2qo`vzaiO(bS?6h@ui+<e}T2zg}TRM3fRXClX|ejx|V+yN9(6Pkret2XnB)Dn4cR;x=C>IXD@HLy+&&oooPE8_Ev8OWVb?Hd1-<9)cgYTOb8nt(E`F+GiZFP5k&oRWZg^{gIN+XHO35-MrYWgk|}TPPE`BZ3C9X#W$+u>`F2O|@m*txD=0`wa|(n1?&aaq`AF~kkvt~rN8$_+>s0G)!447VNArm0U?l&A2{>zxvr?sFmx#r-DinX7?)%by1iEZ|z|S`|?o}rn;ano$=ndtH0!+K-gd8_4(3NvlUwYc<?doykaAcB)VHD5E%5}k#8?+dGvU0eu7c+KhNIJC=m<56mDbGWs2%MGapFgw69yGjl1Q>y(V+)upc2m4!XqOrB=KQUe7lpxRiQ=m|*7SZU4GK&)sdAQ;m10dibk(g2w$BGo0;*5|`(XrI;jQ=P%?HyK^@Jo#Y$$rM*8#ec
EjDJ`F6hk4Nt<dz#}XyL=W5n|^zs{09!!c%lA|*Rhc}8MZ<;GIgaQb3Wv!8aG(z*TTy}+iLs{Cl*@ysR5RUrXS>lP9G<i~F4YQpVimoBZW|C4+5Ltf2(Ri3sQacB5bT((V@&Z0DUDW>xq>0>~X38V(RRt2cSSsG+)#jCnPjFg6Ndz_7kyq2`mX|zQqTuE6a=a()X)IqoOJI!R+PJQgM9&xX!*;t}Cv|IA&)v_7o468>=WgsPF1zg?j;>$!bMh-uDQkeRMRnK&wD4L{yH0SwJN4?RUiqO>dd6|bYgbnqp3@F@isr8>#3P+AlkhZhq{x)sfXz`5dO<Y7Oy}t%M(BTIdYAf)U)>h4blmr<+fzhGh&gcD5j5M+s8zy09G`WeG~V`7rZv(AzC3JJ*1H9-wwaw>Z6UO`$#!C~HG{d*Bp+gG=n^Fzc&FY7QFsS)_Du}Op~&s7fo2s*hswb*AvEg0mxlHOab_W7$F^zc@*e3}J_Owg1u=~pL8{}9`eq8K;mZ*=MFF1PXs~q$1))kz5*$r-ma1>1hLsQ9GJKW$$n?bl;di}P-y=mEy)#2GP7!<I_uH}hJW|>Ux7^)pTAMw7a0+z^?U2G*=hK`@&DvE@fria_^Pd71go8L1CS^Wto49m&@otP1C?0%ZXY=xN0JtWfswR)i%RlA}$^^OkN6)c-@76TkpLwcxm-lCz&E*(w6x)TRH8hVxOt;|!(RhAFCu&f0
N<om#=Gl`WR{e*pvJ6r0PewzfiF?C|0f9O0NqF2M{5H2(BKGGreX(-2bJDIFMY1hC)kvzMI)os!r!fjB8L>Ul@-;^ls+U-5zh^i*zQ?&6H+P8zb;1py0yLiv6f$)5-qD5j4HJJ~q7j_~CiBiU$Dn`LE7QRzBrG%4nJebjw1@yf)O#Itu`JuI6R`TsxegZBJ@l^Wwz?qU9)b3yza%1lCBf?pBsDnWVmhk-O*}Tigv~g@-%zSYELbI0HwIHQowiO1VNdz@(lF}KQgRw&2~a}JNB=b)j9)b5xs><h9tc@r>ML{Ub3l@j;4r>|1n<cwz1@C88OZNCzXR$6X1Fn1Ru0;;0{5KB=~E=_HX5GX4W_9|&-roc=@WRdG=;qi+LU_}Y@r!i#<z2C_OMh&FYbedQ{8(SMmCos!0d6&#G;Y~r*-L|ZH3duvm1lo^CSkyHx=@;(tPSMADTbMKNN|^33)%1GDRNHX5FVN=UTB;LR9n=@tlM;2~NF{w}<qDHMxq|3Je8)-B;i5uPW5pW{I9Nvo;94H7{lVM}j3#TkTb`$58Sl7H6$YGsI{488xbqPx)!OA!n_jPl#ko%z156DxDEF--HDg;oYoJwGAuc`-1+39&|^2M@W-zPH<k7l_>W95i**#{PO^aRiS1R{t}oF`?IpWVYy|e>AKsEJ}1Z`vqY_<qd^_EpbXo}&4%y^93GimD+Lu9S*@E>Omq1H9cRjht_0(|
QgAe@?Chb%89xB*hKU<x)S<Ckijtv$c~c;SjHS~J|K1_cpy-@oovm`R#t_nxKL3>zG(Ius28<>$n`0h>@Ei#yuyF~i@&#)qgA^la%)FC%gJpdipy`R!XlK;ZQVaQA4m&!K*NFX^^R_-6zWTOxuhj)Lys_s>6(@M1^zD26T|e*=1Xn2{G#7e%2%#6jHh5GYmmGrH6ILa<KXeT@N9}xtmqlKEoe=)D@x0=TqY{P|v1E!=3IRKRD`32Rqs`Bl1~^$N^puV9Rtl5Mp*sjtgBRi-87PhDM<-69eQaw4Ex9mAi!JCs8!5XLz;OJBxm5nw&Y%_C6?ASzF+eTR9A1UkUkI3C)`+HT?L{s*vU~8&-Fz$fQWPouZ!ouf&S-_ldcI!`=jc%w0ld3qy+Kd6duPvf0v$ocdvvl)AlLE^^mwI>0mYU}wmMmi-;^kWeQqVtE|O?KE;g<9lYL6Ff!JxT5)8)WWMF5MVcgv1!}q|GXuc*@$RdA)6{c|+7$ohVX5J{MkY`a+)2mUVa07L$4djou>MCUJ@>E&Mh?*~08#;DPW+7u65HKo$&KkP0TR{q$Qb<_yR8n!1ms2xYcUG=nxC-I&h^OWM-+>1cZ%`3*#o5T3Qhpf21a|XHMmJhdEo2M-K7JzN-2Gf}7ABAjFV>4zTmw<tFFl~9`DXr=MXm}sfagd@k1-AaZy)#ncTVp(U3kcK@m@V1`HdCje7~5%*P~lj5X9q<
H~Bk^ampiLDSTsAC3rmnVU4Y&?CGFM?1*{qi}qCi2lNUE&*6tK_hN`9PioYB$p&paIq{1P&oLOPwx12mY#d;xgcpbUuJ{XAJ6CtHAe_ibyK3MI-G!~WY}gx!jfvM9J_X;8RI?#{oge)~;}oK;=O#QU4-~j~ghvt;F}L}<b4z?lvv0=1#q?b`dtCS_a8=&NR}*hT5&i_~W|LRW>0UWkUp1yBDBfpFF*yKvyi+QQSyzPxf0loi0E6@m%eFtWw^QxrBR~~H*@;_*z}xCtpNF(de7$#2s`QYfz;t3ru8Wgvv<Jd?+j7Dy%m}zcek7xtwpty=ZLxi2MDwulmvTEwWte8haO8UU16yI;<KBznhux`EwVov_i0u0(3V7itA5(p7OZVtB(m$p5Gi!T^dEmQ>CJHc^NY28v<j<ZWc9{M!<jb2vce6kEag`n&UCr|2j6|!-Nm`T;WX}n@l4&m0iN9v*H>|I1DrDTQL<tmm5dgutn_i&byblI349DShQ-&x2&YBhLe*<@TLF!u%!-0XCdOJsv(Hp@@xryi1d<=DK7ui=awLU1`2?mAed-W$%t6@3zB!PK`J1jClz~wB3jmf*eMUL>CEP}$B0geM|0t2x#-!Pc$$rTj8oXjCN*`KbF(#82}p+!6Kx%4D_@;cFFFHQUZ(+5JHG==Y*l?k?qk!!FG{lez_xA`?Oq6t(M8IznYRbl|lN$~Jou9&?m$P*Im;VWH#
yt(tYU!*P4NoeuZT6dn=8!l{WAPFBo9G->qTliHPIib4e$d)6EIlZ?qT!n5gu^eSZmfCk_8_dPr#P3nSjDD5KNxlha!}Y|56t#?SZa%l0NFizhWr*}f&^y!wxjE}uY3AB)yzn&M0UCVGq_6xpD|Q8zKa>NQl>8ytgw5anfcd;WZDFYuC1Ka2VGxc9%D72v>Y%qc1nE8KBX=UE=iD5mPw5d%9R8kDweM_L#UhM~`4BXNt~tj<f-w7JR#Ye#{+XA8Ns7_Fhg-L1Qqjqtuo&q$amdVnNEHTp=r8cE?TKUewrUq4t3vg3U>f;FM-XwDb2M07!x?F6J}B4{_7%*}Fk2SnVNR29mdTbk6A6AVSE4@YS{|bYGMWHuy*rm*lTN8bWUPlFL?Lh5VeoD)Kt-#&V-LamYL2RMSiSkU`mK}Cp@klZFUm<qcVE1FCkv^BIwpvhFXN+!**}&R)0z^>Uv_Tv^Q8Dr90@h;`a-H%HloF1HRJ@xj1k$))=m4O%$~sN5b&k9(XL$*X~6xSL#D~s#JvG&(3ZevAUdEC*rSlRm#xqW3(DI56&*7|n0;R4OI*w_`$B+#HeS~2=uj6!BaeMiv!Y{7!*gw#LzUCgY<4N~C+XyEpnWzDTpse(;2+Pamxc+r<aZ5FJgJ^T&kHpfJE=0ASyTTSq5oJ0Y0C1g7ni+X&hx4#_9Kc-wu*Ci*i0bM7&2>(I6U?f$%D1=9w=*PVf>M#
A{_GZ*I6yz%vOEA>IZr2EecqrZ(#N$iXs`LDw8{&<CU6fJFW3dzMYT-H;N89-R$vb9AH#S39cLkM27*n?D^_~iHr+xx9fw~8f)>&SCQ6LvJQ;+Xk#4CyxhDpCI7}cyvAo?E-nf7Dip#^#;m9}X-mCgkCzW#yXT3CIpG$B3BA1M&#%pR9;f_Ggnp?lF-WbxP)>vkmmNtCjdNH&3TDd(eIsuz7!xfGdEhFAHB{G*-~}kQ{4KCW#L?QafQu9Iqc0O&=2ey#m`fdj3=pabJai&EF9|ZMzw~|%IuZc-1&6%>r3TYbM7-ag+UW>FZ6jn+r{y?Uu_j=UCsea?b`-}r`zbvK<*^^prpYAwL8-f({Lo}5&1pI`aVQ>ezZ<!CIq;bK)hGPrsLZerZ>JXpMK|1k-{ny<jceoOZgl*C$z{~wTn&p3%D5Q$ywO9W`R}*P1w19+%vD2f9B3J@rze@FT{L2p(@U&mc6XuV9CtpHo8JI+G(LHr(gGH@*P}Zg7CyCC?AV!ya{{j{M(PYZ!%UrgF3Uw7!t2(NBU3vQ9){STk0U(>JXIIG4nuSPjq5qqU+-wkE7<Kd?boxB$h}#u*-0bWb1Vwlo;uIQwp(qLy@gytw=HnlG3e@<OWh=?t(kOtcFYE}-!pk*(qzFj*6r#C+aKmdUpS~<NA*=i1ukREd{HPjARLr7PAXIQxKtbrE_!b$;djl`%ojRJ!U`~KE-_Y~m6~#F
AQN0*tQcGb<W~&|If??hrA`sNU<A3pH)oyPp-b6ZrX(A3GrT=cZ)3kao-tu)5P#?jP_T-`g^k!iZ%UtQTGCrdV<XvuKRX#YJ+r20r*is3n$EFx?4-!hEI`7Er>k%#w+)+68gqJ8<JhDwqOuZv?cCkI?6RZc?Opxjwz64sK5N~p2s87=lRTQ^LzxaTUiUxJJJBjy+{%ilof?0)Qx!xQZ*I0-N2!qDb4EFf)~L@Fco=FJF7ug~EdO?<35K`X5|HoLkFRM6Fl*=HvgP>vwxCbKDb(%m%b>HZiad0t%Zdnt3bm(t;<$L2=ADeN?kd*J7{6qLbZH{)5c|`ehG{hTpv#o~G3C5vxT{Cy{&4<N&=_sDDB>s6;t2*wL+~Oe>2EJJ873w!A)nf(c|G9U%Y*w3in6EL4*xl29?{ZmH!v5_+RO|^3Gm%8N)N!KdG@P%SkgBy!QufQ5GejCR92dR<sp8->t%?HkzQvyd!h5?SSk$5bMn=(A8DN8UC>mIuF_6h8NH5QvS4K>JXZI`aLEVZD|ooj2uzNs5eG`@bRDpXgS-~&cE_}Wi+-c8?5dvhUz9O88)<jZ%|gCcLJIjbU7v=<-xOb^tM{s)8I`G-RLGBj6`2{RIA`R)%eh0K%?bge^Tu-3Bpuh2{)(7T<q#Ln7=v2boHY?WUo7+NGT*dlh*O)e4lf?)Ib@e1zNoQ?u({kB-m4!Y(8wT#EPSEB@t0tp74sPl
bVW^a<aE*XkrF(;K$MC9FfnHOn~Z;nqTp!le`G)zj0<UI>#Om#<nR1rM8MUB{LI^xsMexqT_@FjG$PeOE*E<#_71I1=lc+bEO%V`&gVDRfvvMoYKY&p2+vfrKY%4pF3O=2t6Jo{L#DAbSnPeRO8|@*PCLb<0S=vyiI(Dho?gdsHu7wY-Rf-PQB{r3Yw)3hA(>Azw)oH-PFkLHw*^-%@0~3aispHhk?du<P)<`Mm^9mO=5`PcM37vQ*|)Nb^R<$m=7tI#zvIN9zlpcmFYB{?LczU@iWDCmRbAa;$6(*L36OQA!@OoQZ7w`UEtmg0yiA_!%Ue5-WXvkCopL|@3H9Wd=0To<#tK9N+D~E}&DF3BqTyL(aE1v1kWbhM*tFMXy4=j;7B3;|ukNPgLH~2gl#Lz~n$gPGFLemuqt=9QiB*Ww5XVz52=SgG;F#@yv3p{Ei&Fn_!J>Mg)bd2qRab0+&{?t3!Of){$O}fr17?(H*46biWjs}j7b~ay!xZU1!$AYh>dCcAmT?`~ie>q0`pD?|yarYENo)K*h6?EAW#&5i-k5E-TCpTXTpoV;J4W(O49b8H1w6|9vP*!v=&<hMD@(EJq)|q3IzgIYDrG?{-OmZFYVIKr<gOH-9Tc82GW(1OcV1UkfUhQVx7tVeeG$|U%@ZjSnxg%7r`zzv2TtpikIsl8)2ff#+(-5gBV`?8(8OH2<$abtmS_OK*PCOct6`_{
ht50-0GQC_IqG>Z0T13Ma>^&BrgZ^}>|6aclHb@OcOi?2p9=`Y9M<mb%#U0H*<(iYXVnCETsR;Am?s4OV0PeW_EM@7_l^~ZOSPQ;lBAOphB7dKC~Jo1Xc}lpd8In0GU)gauzZ?+JmEh@F48TzsMk|D*7T=F-V=K^K-uO3%W!%-<IFp5ls)n1^&jFnEJ#xuziH5c5Kv$P3N%^yn9-m?>(&DE>-Y)tXS`n?>kj#TJt9bCB_Ri6-}+RC{Dzzqc71@=8pZ(qrP}L_zrlWYNk>?D8(bNkI4osd6Xl%BeYBjAJYnG^#@RGjEvV3Gd49p$FoUK}SX*yLc4V$~;@&)!i#dFocfdjyle?i&D-SD&4ak0kw%M#H-i@v@Dfp66<7khPVEzX?O~o<z!W-6%)3`rkLkts9^m1bGX>patL;qxL0D@#_Rm+qq=sYZWH%r;XmS3fl67$}7OoeO*!@TvFG82PzdX08;BQx0K-&g5);i_{!W4xp~pm595Td=L&jkjV!kw1|~V*OotIORv!CODd7ixYsZPoXUz6jv!iGa6?G)?1`p-2xp}*%@ZZu}T!$_yG1==Eh!EhRtnhx0C~E;p!D%V{kbOwQ7ywMfdieKO%v?V=`_(TFLWyVOja!I#IUulj2h;IZVy#*A&ZxKRVY#ERz*`kN)#Ji7iozDhr@rs~JphgN2Lb-)~;##Yz+@XMqDNtjf6HTHH6bXGJg+3HKVkR~V=?
+r%miLgi+uT~{#B7o8W54pQfWPw~Xc{54CN)K4#w_VC;C*@4Sva@LPI&2VA)6)Dx{=~F{!Q~!ja0E8H_q^J`pzqt+($KeE=8$x1jeiCY-f=#D+_aJ^)OW!Gv7(o1o_2z_`#7cjl-CXbhEOD8;pxUK%P;(5^Z_JSbI3f+aP^w%|<|*3mJD*K^4p313z+^W`v1|E_Di}^>S}j_nzqU0G;i82ukdWNaLNn!31;{ZcF-<|m0-006M4#r9ch*FFY3T3lR%1i#<VURZ`7R}jHRmSSX5?{+#6snQnsD6|C-lv;xZQoXu+~71ud7|vai+)PIQ(anKkr1Bj;+7cj6|Ih@!`G*3@g(HonE^LAH2#w@u1sAl$XlVTj1xQ*;#su^JSe!IsD}WwH7K%^=_8li5~XZzQmOA&EaC6?@&t`#B>i@MY*f^-8*zN#&y}>7X}9JU?R%qKyq-%6b=Wl(pvs>vwv6x!TcM|OBi*49p{7Ba*zOrW7>Vzn)xOFC7`~_Di_wo9##$<jazw!h3YE+fs<kUlv$DUxkx>&&EyHFJbvgZTu3*OAXghW%`oPWB`#K0!E%Syq`YDKf>Kx7oSHF3G30EagZ5jR*Uv~%-vg5L8-#iP!BuJAk|`M*Z4}J!MIo0*4CG{DeCV~q73su9YHsgwE2gtn#j2H)z6Q3+!a+EagAZ5?>kqs%pxiKKW)Dm-jVqh2mbcWTK4@W}INWnAKM}QdWQ8i=
Z3QkR$~kIfLF>E1F_vyOx9ST^ZcIbth*gtYV0poZH#RH9bWLc+=t7U%esapHS!_UB7|2*sKT8miP6t+J>cYX_Pyp??Y@kUL#yAr;ulyK=<-&j2@-No+tFcWSJf@q$li@}$xK<kqttn!-0R4b7&K#w+me4=-Lu78^FB2YVd1^bA^cW$Xb1l1Eek(;e2F$>f`Pm6YZhd89|BD&u3qxCFQR3G3j{ga&D7x65rKn@9QF)ZGG&kBzc<IOU?124DH_QP6G23dD7o8cXq(Vt!ZN9w_lw#-F%gT)1wb(FMYp1NP>j)n`waF1yzw5)4=yd%(;H2S=kPag#78b7#b@dqlit%^$NA^?@u3HyTF-R^)M<FxDjs-2BE-7m$Xvkk!15K3)&2mF2r&#!T;^=rY9f=dxT?0Rp>HjA>hOGk<1QLbm&4_EPh;*vs&anTW+hfm?++e>{M5sq|#MGd_$>^9>#|5qXn9mtCs0`vx7_P9Jq2b!Zpr1y@9Z1i9Rv97)mIpV{ZMdlpgVZb9@h+$OHz&0||6fI2>iyvB!_N=Pjvt9);oNUvl~q}^1*tO#A$2q5TzsZ@+)Juu2OMCKdMrT3=fdV!U92=@^6mTs{`1y`>+(0Tv^^b@OsZlk`GTb-p88u`V|DO~oeY~A?!}rOnBG1tZ2ZbCU(d-DYxmo@4=~{NJF{ovi>f2l<`t@|q4M}h*AfHWN4QA(!012U3l0+cY?s*Ndj$kC
s=>sQQeW{ai1g{`ORSN|tDV7+>QV`t5$9PK0Q+53ZM49Ia0vdUjN?lxfkyZNyx#8&L*hXcoox50<g#OxN>^rNz`=s<?`Zr5r*xawt40uT1=Jqs8+=XuX|0Df=$2>W*AN&P{&ydY!+;em-qut)H`pbzOo92k$TolX5??H@=gcdEi6sqtj5W?FI5F;hAOkM>6MaB#$Br;^Wq-pc)r)G?8n3PLb_4smEj$MiuU3(j&sz7YA`_fm^j_x3iHYt*f)jiq6n_B$U~fx)V=Cq-Qzqilu<xMyGl_`Z9zOZ)H^XbPrS=w|;HjUb`dqz1Y7sE4&9r@(B1VHr*i!cb+;d>jYnTB#+IVV;S~zzAz{ZHXhTDSR?Umd((h4{YLiTs6pL7hNz-YFb{}*zxiuo&<x=Ls(s?vdB`wYw~ya`=?Rh5$7B~;)!yOj@E&?lVX&sFNy3wgixb+M#OlU8DE1M^I4AMd~|`+vkZ5Y(^i<%mYMY!tyRXPuCB8-mFGe0HdCC%zaCHmPOLO#Vn(VyZO9YtU5i2(I^^BotrjBdG}HSbKJJ+-4e-ym4PZIxj_&uOy--4Fnp&kQvDli$K%h9D~m=U*}d*LK{+gkwLpJf9TDf%C+LC*N^NLb39}r(H7`c5Brdbl~B3wiZ?w1^l}Y@Ft=;3o}_o#-O9q_3KWCBT_lK7|7=HZE&R%9x0IQ)C6YtX-0pO5;q})LvZp-4T^r*h2}i3{{}z1H
tG(dIR5e3Zsv|;8P{}cBW>D=xE(~N_H+aRi&Y+t`_;UQ2c^M}-J0R4JsF6qpcOE*30z0KYM_f#2h6BM$zcr<tyw6lS?O5QapqeCyT~TeNwoX=lVXyrJH4m<u>YTMHC+E8!R3<G;v^Bb+;zE1};cp9wNz3#OjmEs9hynY;EJV>yV3KXI;s~d$DY1RS#Jdf{6LB*V7qL38Q|6Y3(H|J%Y|<MZtJc!Eq1Naz6sqVT92^0c26#DPx8dM=Aa?hJZYlPn<V8U~1>Y%nS}fwQ79BDH*`9Y9z#I45+I<<MO0z^G*A+2)rFx{Dkb?ZCXBhh(QcSufPkp^Vv?-4Zs9XjbG5Qv<Zq<&A_`I{;b-?2Ox)T2qvwRt%Gwup$T&l@G5g?)@qVlqtN?SA=@$NWKP`az2?uTE*n<e&coq;L6^hpgHgagiL1zJs69t`ioli#0T`V}nHW`sztbSC!VeATQV5}^Ls`CLjg8hHo7WR!dLw9Zn=d``9BH7DBLj)xB!2TBw?btz>Yzd~b-XC|kPAcKiC^z4v3BZV^rld2OCrmuchi+EADmT<#tdTE`2U^RzW;wy{;)KK@Sn&NT1+<tLoxGk`}R-yHsBp<mwljOcVL{)`xl*O<l<VCz^$ewDI=x5X{?|$e<uTnH!9gA?lYv!RF%lfKpMmWNHna~(O9D_kNM#h9x(6!dAmR3OHH>TuZWrf*6)SDyWUsLDk)?r!?w&v*ITBW=Q
dF7bH2gS4<>LcVlO66BB?++yU{A{^(B8yM5ghv!d0+o?L3X83CdOti@z|iMFSl8y0MmDl!hI!I(JRe=k)7_JF7uszMo{hu4$#GME$Un_bZCj0jmQv12x~d-nLkL};Wk0<4QT``sgRY#eNN_A63N!iWQ&o45nF}`^C>X372Us{E9k!Z)ptu($AiFwI!x1GhVt3MD@OTt;f>le<F2hi5<HS;~7IQ^Q&L0+y&OSzwD(-NTFb{A%bFgWf&GN&F%yuJpcTgNP&@e;r=JZtdc4{WkJ}jPUc)1Wk?xPyoTo#)92<tAG!EvQlWH$(&GBUM{f4Z*s%JTN|3h9z<&yO?qxrb)s_ff@Mk}IRf<uZyxMGQaio%2ES<>y=St#kGju{Na)P{Lc}LRo8MV8*})bbt?!#QR(mqV&FAPK-+5FJ_0^P<V}^*@pBMs<sAsN*N#)B9=21a(3(~P+SZOSrFl-JkH{XiexMI_C5?nDp??0lq`iszfc>Ca81Vf#KRQuLGNSyhIE+#H~8v`6B_sgF>#7$LpvZe4x&&$EzxFulQBDavkP124}f?HkJKg@E+(y$QY6P|4vi0z?fFXnUeQ*L5s4_aCT4u2<YfDNFHw<g%IqV&CzOojblyXhHfvE^q(K1|I^a&cj*ST@2ZC7e&F@RmFFb95<gUR2Snqf9YW~v0O@2|!6Ur~gA;G-cjgs$9d}3$`y;fMbDJ6t8zRI3ZF+(xSy5fFC
+OMXzdNvNHqk8_*R20FbK}~bcFA)I!TneMcb@|Op_O_D5>I-A>Iuc|dm1SOQYH8c?X8hw1O#4i3-3SnXx~Wa-JVJ<Y#Q~4ZWMWf8t@*63HM!e8y{-TSx-6nP-_2s@*GtssGU=y{jMznXY6_;%*}xAX4g?5pzzp8i=!Pe(HjY)|)ehVvif*`Hjk3{5&ms<`<v4wZJ_HV|xv<(e-r=K9UqzInI1<N<ef4;@*gq4DuCJ%Uj6-YeC{p%43UK|)Zm0+nq^kcZ8Pj(V3~Nz3XWs(hiDI?egFOzX*6wKAX%>ttzmlRQCJm#L14g-+95jlkNPKVAPKvW#_qCx>KU+{pmKHLhS>-Xo#feC3#F#_gGhlF?;NZaMsY`35h#{II#8iDC3MSdGi_YSS&}DC7{L}6^-uSZ9LX7!(rqqxC4$y%C^5q+C%yZj~(7HH_aw$p#bd=|ml%c}YoJXEGuLh2@?T7$d7aon=h_LJ+%Ni-D=bCa^_<2<oY&kGcM=c6)VK~7JOkq=n6j`5>!pDS`Rymn@<#<H6t2rMFRSKdt50`KtR)INSc~Gz3&}6>s*2aPy9&Kd}gPu3I58<J-%48@f)g%y)SxAd5RN@KgLFAS>GFGZO0`-e9rlNQZSIeLYx)$QPii<OQqFz=@LUzRJF1U{jB~k;wI)1`{NMVm9R-<y*H!=HNI)m>kMKwUt>?H$DF^thw>6qJy3-x497OC9`f^1Et<V7{^
_QGiQ<Xty{6PZ1^_xF)PFAu<F{yuDlRQDcoHQ~BZU^RyP+ZmB$#-VTmdDo-nEl-EbbAD$*=v5O?on{x&WP~%g_t6<p?j9kaEhZ3<3m=I{h9bt83l!#0BFX+dDFOZ}KwyW_v_{dLu$KLSdUPNUxMl}NTm|E8bDWlY2lMmVcH1`$bi?PDI+w3Jkr$*^cv(X?9VvNdYhZ~rsD*2^NMO=hb`hWAdkohc$m!;Z<ltF&`Q@>GMm{VHZs781O$^;Eb;+Xw5B9fpy9TrOrrmUlCGK<#Qm(^barV!vuQ!{P`d$_|-5+D=ji+5uB?zm210~XvPOb3SqXv(Q{ka8ugc@W~f`H_(8xxxTQ<G$~2E}&B(D{kP!bNl7@PH7#CW)iihjRu9LykU`{nn|Q=O$BoWxXS@xb(e`aA@!rIK(r!zsMtZ?%@kPes@qRyzb|#u=?=6NuE|W)$E|Hpn>1+`oh#XrO%sr6uGANm+f7B@TCwf1(&x}0X`KeJB9{|+|pME9Ts}`mD@6xy%{px%~_|WTELj<h#NpeGG|_;?^b<M;&GcX??KQ---$fg;P*=IP=eZ!LL|sH_L~rDDG|rs<p2Lm%e9RY+VMUC5}@(`*%S8?8hQMaRnwuVyEkzE-oJ=STlJE<7)!k=OwZVThB{CvL6^<0c(^X-p(!`<1$jakCJ!X^6|y@w0@sC*G+(dhjt_?yRzS9ew^kFeHl_ShUJy;NS6-_&XO(;H
vD;7Nu`bThz*FC+LVOLOS<<@Ub8EiX<r}tL!o{p;OR=&2f39Cw`AagBK4TW#RzVuAOKwYYzGkj77oX!oaOEo4&>}1I1Jf4|Qo{bowtpgza^CxyS;xnes|_Rd9bjC!g{JL&m5sVHDBHigLMV;XV3So!t|@2*JF4E1bN1FgAKNlj`!3JSQWvO~qtv5@(|FIM9|gFOol27;|J!coElr142JRXbC}PlCp)?0Ba+<b&uQ!&`{Q<rmWN1oWA`!fd1IUn8<&#WAR1tCaqA<uDIVS|Uzz5E&L2T&u&{&iDx^Sew%;njsG)=uLFqK-}1+-lh0?C!#P7FNGqwpGZkBNP}n(P9m)uC~nP&|f&l7(e4V9DtSZ~CY@gp#YzNCoK#+5>N<6NCR4TvZv{R(ap3ab`9_ApB9&DC=78V4%n5C><p#dl^7>!%vd!7dSg#3;Vl_|B`YlWBo|H6353ANhT#X3pr2^!iMxUBf5Lhce1RYYtBDVj^lt3+k#uLOWTd6LX-d^R9ysotT-7gFxo|l9C0uKXbBFyIY6amml<IhjHzhdRAf0L1Q)^%|13HV49U^?M+Ae98@;rqOMBLcx9v~x4Dw7A9a%4`SjwEv)?bF#M!MoDV2)+_5W-cxQ_ewOLn{&LRR2;F{O9_yv;JA@H$K~=AN~RmLZSVRzW*nU06OGs-}gejesp#V`#A!7C(0ATM(@Ik4Mh2iE_R^Qtuw`84#Hf(&QMI>
r#+YN@0;ycitf7nK`wTfJ$MAuiARFB<!Ta$ScwryK_I<m`P4cofn!-@knx<}a5jWDTrvmer{LEJ$+{ysXz%N|^`OTmQ?mRJt!Ax5v*IZJZd`=$>rZ};Rc5-&jzGF0?n9ecQ-v-Fv)s07%42K5lsbH~h~YIt6AU7x>xh?{#kI7Ia|UHX>rMg~J#CGvWsI6r9>Y^JR@1-kaG)~!RqV5v4h8zj1x9F)2#{K)qsP3XNWFNPg{<$lt_ApBWCI7oRK2)ea251Z<BIE~Ovb>!Q3cEr4ERA{2#Kzz5nxU7hLDHUn<@L`i+^t^8oo#~tr@9(Esgp3QUwZ8l3*#~@cD#G<#UCr2liXJKeY4nT{K)cHXs_PuM)Q^rJ%hX<szHFsKFQed+JG|XEQhxt9Xgp28T<HToP2m#ap#d$HxSdO0J)Av@=a{F|Z%gF~ASXV{sL%TL941#D;yxK@$;@G{`9rR4>O5uuG?V(N<NG;W`|U+72R8La+#$P}TD=>S5I&R`ivxSbI9x5oQN+LXShTOm7!yE=q>AYiM7dSRz_l2fA@p-<My_8~*6lJPyiV!$NRd&hLkNz+eUsY|!ApRVId|VqKE-iJSOPi5am-aU*=De=@DUX;ApjJlzH`yJB)DJvv#Ll}zFjKj62vZd$MGi+mxG7jfR2F;%bY8lSFGAiZvdm1b&k1~dJy>K*OQrEr+J2@-|U@2fV`TNa(=lRyl4nE!j0LeA2I
VlPDBP)XIEO$j$i{klDLj>AIJQ^u{#2DB1`C6@W0n_1H|J3k;_JTI84;L6I9Px3S=A6isTHyYd?uFME~0_4E?BvsK!A27e)Ik;A!dG}WT*!jq4<Mg3vcOm505Km5)F50-4D-g+bb!`oG*0JmH540bZz81U4lu~Y#wP&J(k&M@vE1O+d1lEjG@!}A&rr<&J7h%1h&W*~2)c}=?<hcN>>=UUh{hansp4UR33ns{PVUdSfKcyP*o*XdF-DR{(r%U)Nv}quCYIE8Dj*=!-wjk>${hq+YfKAmkR&^51gCuncWN}$!%H@1TD;@5T=~twTPLT!Z^>Rwn6c~5h_lZ?<+-~wuGP6wF4M=<^?K0q}ZRz;o!F#1cp0dadcP9Kaa*E0|R|5xMb)BX_9xZMpEGXcqL#A^sH6zPt%|%)m%BzoDKK2c}3;s70u1Is}PWFXrIv~KFX*-4=`dA$jQhFfuFOCCJ*_Se$d4p>)m(yO!`fOg`laop_WSbsv`PxC`te$<O*$!?=4FdZ|zOgQXOIHdqdLv-TEEJ&<6Fgj92-~t2!Owe7qk)jXt|3qXl-V3(0=;W3_SaKhiG<C=TK-bd23`c<+SvV+qv6uoC7e2%0ZZmL*Mo~Z5s(4mNSd;-)AXtT>CphfD4uW#n+{Jk1=&crSJBUHA+i2@ruK;VDM4JTc&VQR-goD50cjAR=?v}EE6ogW*&W#rl5WeB%3;FBFd;iCI2QEI
mu_Z)nk~jA(GGREcJ~K4XxjW|>VeC&cjfW_7sT{)uic;_vrG6W!&5`0DZU|W$38H5HpS%V6~PyXvd&|wqqm%p;iqfqjhQ2*UCl6=iKf_!5?fc6&Fu%##*-Qq0Ijvty^_ZdL$b?Nxqc@Ng#+brf6dJ9;u7T}v+9(g!dsa}WFm!a!6t#A(Mg-tXXh`52{L`TO^Y@&QFPC*2xMqAfCMLn>3@?s%Y%>(Ge*#g(>$-%KZOX!ElPUV<&0_SD)H9jv74n5z`1bjN-RcL>+e;eq?BQ*X4)Ub$&7nG5~q}d5iMo{Bd<GuS3Q1dUdV?avIk$@w=;VQKLX3=6BAV$fb!~l8ce-Q*Kt~Gr_$*p^T5=f3#1%LhDTZXM7uA&pFncLeRn<fl09;#|E86Vg9D8V*F@h@j{Bs|UQYUj9)xt<%%2JQuDI?XK9*92Ls}enI`N!>E-~z>_@kKg0?$#dxB3_bUbD%)A>ZP#pS9RL{6-41r7^@KQm!QGQHfYV$ZZ=!PPqId^o#ARw4E3wtrUsw)3K~Aq!Rp<c7Lk@q-9RhEJCK5Mvh=#C6hn}k<6T3sxx2MBP|YYirlgst|+=*g-4XXlt0PHean7~-tHl3jbE4d(75sJL^&f>8Cm}is}yeF2&w&`LuuqOd|~?MD!_VIvsmDsUrbPeZPtXlI^Q7|kojwZczqpJi~d{xB~ln#o<%l_vz_|VykNoYXu19XbXe0;vz48!r>BSG
3ixaEeDwi?qF*<YQ2E4X*Upshqo_ParLE}`QoHI3d@4jZAfL)}TQYlwz9dg&|JWyDMUBZsTM3hFQmpB8!;?a~->LTK&5#Q}8fp=wUO-=ZTAbZ1E^-hoytI?}!0QcLaqOfQduD+&#(as=wy=yTmNMB}se;_2W&iFbGZurG^ct+Q$KlzeH+WjCXPL|`?O!t+G>6x&hnnN#hOE04`)^rw1kKAJ;A>husjKX2rp6US2B*uFY>@noR?cUuRB-2ZP#AvXe_BN6Wr*+p1|UJvHdE+&%#w-^o>!`PkKpBg$7?%2f=laF61~a&%7oFA>jGny)F^0Nm{6#VTF}TYyh$+)P3Vl0bUJY&koY&hW6tq8@)l!mr~$lsMAB?*+78aAG3Sv@dcwe*|7^C}@ac>dt@J@MJfBl8d{g((L>jKa&uG^omW#j(VMJ!@-4t(}Nrzlo#Mk6d!u}E}UOIrODL}Q5CWKVD6zOkW_SpsmXIl;MNlC(t#ru_zBzSjR&Mvb*k2EJ8ntqR)IeeYd*%kMy85NxrfEly?M*{)FAUdRv`5GfV!XPbSGI8FPuxg}evat}KBe(h+ix3oc;@rs1L7}gb{q)^jSkoc5hnwLJHJ(lZ!J1j4V>6SoipG>VDyA6VJ+Qt~FF<mW^fPGKT2#uV^5tcJecx?{-~t|R(Fih&d;ywkf;9klllAs7Mt_@q(I0?}<pLs&6VBJhB<S>)v~PrKf70_0SZPi5
8bMzV|DZg4TOPjyYZy$KIPM|#6*!}{FWgB0z`*GipxNbFRVJ<c{WjoaDur&q@p-R!RBM``?(NmR-4L1RxU9??tvi|^4L1#<lZ>$lHs*9)JfiC$r9nx9w@{i=4J1L%`|F^F{eapAHwc|ft*xM$Mf~%Q=}Ukb=q;TUKkBXD<sV@b2aT`~F$uD>6@1)ZI(t8?*jXCDI9l?<W-f}l`IrQ<S|;)aI?nZtsHli`&e<V>Xp(;F@|xI4|3d&CbQ-ggO8En8?vKfFA_hIglb&frF{Q@)S*GO1oofr2Q{&)9$`{u>uk~}up75FnuwPkC%9d<Q+GT7ZY|uCbF6|mzW4&S8kqKAxt+8+evG0e@-6=r-1q9mK?yd!;a&*;NMV|a0W$9%HLnX3lL=S9UeMl`RNHoZMl~^rPR`Kxs2WE6*L~w<|n!@q5RQAE=8qz3z+bE*VA4E827d4W8VG8M(_MxU@&z??e_%~N7?zGr`Gex6nY3V21_Eq#hR&0VhH#;znujGS;g((L04!MaGmN&+^s(cs2{RcEP+m$^mGWAbPNbkfWv7Nd)u>Z9=rUja%(<ccVp9KEEmlEo6I5GN1ms3ENMPD)B1ykagM}wQGsARc`S<aNc<#}g7abpE|YS2L=2y*W55$$C=TJ3@-?Ii_e0#F=*_~hHUVlQ@M{da?TQwr-IrG`1*pSPn~1hT6^$q&V|Cg%8C8cOODkUu-&EMu+j193P-_jaz7
*cq2#t*RYxU%~FzOA>rEubF_4MDgkxonb8}>yo*&$|5I$9F;54L}kkmB7{2s8svpaKPH4Ay`v5{q<Jo{MmU9YIyLvvGhXJ|%l#|RD}DsiiWOBLf1MQ=h_Ft*qaH=3r0FGdUXif)NHl26lJ3bz4iO4$XwrNdyf1dNh{{~p@hmbIz3}AnRy<gswiJD1I*>2%({DGz2@<5#FzeLJgRGl<CL>J1mHQ9bt(SF@Om;+pb}66|=ZR6+N9}fDlZ?@I8m$o{F0ei@id#aQAVAkV=ofKsq(*qIS?Vc%*2MZPu3j~e$aX_@Ka^KhED_KL136~g+J*)?iusy_m2*<^u<o7c?znJNWF}+^p^zdvoBqTZ+0OwpIE`K6+B=7?=9<dU+(z@8&!IEb6>a8Jz3ZY4#kf?1s)}RvuEQAgQ)@h0qr`26Z<Lq*`cEGtv4cTlWW7V)%<7^#JO*Yw;E4Hpf}8&#5OsMGGXh*~_oITVsk<Z#4ncdp)-Qy!?GlzExSq>PI;Ak5p_+*mrtD#9nfG4$FQi7916QGsmF`fO(3PqbbS$=k90R5KbR9-B0F4j;=18HnvMOC+FWCED0O9pT0&sVbzBM8uDjK&1DlTrEo;l&IEy0hVJmhm1DZ?vJB4;^Ko1HD*UD9CTeLM+kDY63nl+dR1jE&;JI2I3Whk<67_5n&}SEz+dZ2McK<f)w&vwVVhu>i7LjsH#F$=CQKT8vY0W!F32KP{m{
;OeD3^v7p=f2oGYgU(g5yn`Gj9LG{x(6_VMo`*u?D1&!|H+k%4SS^oH6EM^jwolin+s3G5k)0p!v>Z!jw5+Ae^FzQjHY>n(1RvQG#^(L3;gA#_LLhe;VlFT&Uw6VFbW!K6SHf5KUzJA5@L43$X(Gj<9%<Urw=_O(o~P*YzCCDP!z+7XxQlKzX@dn?_P)U?Hi~-mhz3Tk_2kqH0iBzDJ0xjEy9<je&dlM+Y<=n-?-syOeG*liacfN;bA9|5Ss)@Vvt*b=9S_N%rrOa}Q%qW=n%;C?-AVG{2bqfnXaD_*=^$<+J2vP7@#n-j^`)E0C2dUEB+|rj@f>%KFTFdZa#k21JA?^{0iEnN9Ikx;JSo;@?B{Rb&QpQV{o?K=-;KT=#}6|4?w6oAeBY|&4Gv!>X(VDlP48y4Lu6O0`})5t>I1kbQj-oxo};f_y#xhJyO7#c4Ze8#MwMUQO10T%n!(}?y~QmW6?QhA@wTn#yic5*aVkL8NnpBth_p1_FJXOc5)Po6%)R(l%wnpi+k1wzM{*pwE+ZM^>q6vgxp0?())&w+EkM51JT@eKI~7YfS`ot~R@NmGm795o&33sW%J^Tf&r4zHcLgat`17UZ$NM}{SQ-UA06sh^`h0x|{LE4<VF}gO{&N^!9|ALD$cexno&M9Tt(lXVJGvx8jx6?SZMJW`Gou_;VlMCl4j#Zrv3Kokx}+i%CU{j5lVxHxffru|Ejdhd
?>^uGcni(C5^71gfVTGZloGUFcGPk_MGzn?!qkCf`c9i=*e^F~{$Fp^s-KQ2U<KqOYP8fLZh(yV{5DJ@avL<ly1;$Ctr~K_nJGI=j#)vAGpG;9X6%q)M@8)V5?dR#!)xWuD0Pk>9Xamkko;t}C+HM?TiQUaf|(q8E*Tjxd5M@gS!irQ+<+n<1B|Br90iKtsN`D)tW=whfAztf($FFrPU7m<G>tDSmLR+iC7YR7&q}R@jS0=NhGx=#SUgn<DB6s8Oq$#Ba}vb?e=Zu=AzkkRzo3lo@)N(E8znlY<hzw}%g$&b@;o>XYPxBqoMY*FW!!V&^@Buybk7{2vZZi28c2ZVV05_zYM|RR|4vdRpoC*)>XXcz_(R)#Lx#f-7Zs2+>}W9ktA+$B1XpdI-13qW+1I{Ljg$HF2uRYt;f7S+ivIeILh)Gyc2JWtb(C=`eArQ&hq;I5<KUB$;%ees9$o8xFeY)F(*l95KoHs)+?q+Au0zL2zBK4Uztl$=#Uw7Jkb-S3-9~Fh`fyFVrq5X>IF6QUQlfb(k<>UGASXBuH6<fvC;vmUg*_4!_C-Cy?z{F<2xLxZhiGiA%m&>J^*g=Ga=_K#8DO%X5cv=hHM`WA3#;YVuY>svXV@0GM12yd7_ods&}t&8(n>wnlJpmFMs}Aio9_J8ocsg#XGlwS!Jyd?#%D64V{%@|mw$o}`jjn6V*CZBM`7}Uic)W*B@1_qYNEn^
Jn6@_e$>;C_DEU&J-$KQ329f_hLbjBkY<~IwP3TkpC}SndZcx<3G?@YQ)mtzrWx~74h^kPhs|JegzM(U8^NYp(r)^iUDS4d&2kyHv3$z~x4|q!$)24v{q=}=#;6`<_k)q&2c()}p7~43xjq0xX_IbjjLWqYMP6VIhxr?vbV+8Rk(~6rwH1HXBtBb*+yAOJSe}2nL(WAs?^tk~9*hWQ*yfZwg|S^T7m_Cre(-{f)b7pWS-8CT<eNck{sCP=fZ&ta45K|3|6w;VO_-w7S6AjV_yLXwB^EnhL~mSpsl0;HLwk)OvxW{RH0mJl%4#roGyGt={O$Icg}9J;BQ2?PExi`<_+c387P34y<&j7f$h;kZsK~x;=Dv`!N>H77t#`?2*iQM1xOx}WXB1`0o}Wxk5|gs6a*KWPK5wLRQh|kpgFD8;|DKc<uip=#%gailt$#L_l1np^5o2PBNjzoc6)ZZ>rvl3xsI1Chf1X?Jsk6_f5*k;G!>nl22y?d7GVv64yQ~J2p$Qzp5i5^MrXs3*K+`tvo1KxXSJMh_1T2ddurygF8PQoaIiFgvkbj8on|>r}6H<ibtxhJra!t>WPpLB0plo<OlQOq>+NNY{!*UkXa#>~X1$Cs{7u{_juw9PA{u<+MoSDtdWOdO9tteFj*73$QpTX&wdRc~RGVj*gV83NP%09@TmanZ&aCiK2!`adGZA47E^2#GH3>a)vX>Lb&4dDJR
E33jipV?xVyfNfA52WJyl!zGudwJmNxKna$w3Tj)$apKSrvx~Hq$k`Ake{MzKU?Sfpi|u4p}IvEjH}!ELWKB@<a&vX(O;u|$^W)hP?f62iqK2B^s}6}1p^l`r}{bJMZ+tNC#HcAHZv?~RIH1M0Sgddz|HPP3#VLvHbWKUEa{%~|Ed$dYuGcN?U{SabXvf?*JWvXl%i47XbA@AH`L9Jhq^6U7)@JxJ5~{@f?`*;e4P8EYj{~3vhyVBTXPyv%xK}rTocfgxr$<;_}JiO3+-}ikJeRr4oX@5?YFM`;J1@3&4tbA0E8zQbO;$%5QLX$y>pA2+vYE=)!co%h8*j;o#$i%Q8y#efb$F*@x>ucy8n<Zh>nnc>ePdUAD8)dQ9U;L8v21Jd*&9z4Ok@`&shx4nG?iL(E=KT)-Q<XXLTGu1iJ3hBCr~IIX`O6%MtgxLuSIFL=IDxhx}aq!)mcXc|>ZGY~tyO^o*mz_}NM#6&Aw_765bQ!VL%7tSX@)84*TP^Hf9V=>5Y<*AVpOlqYO8CSM4ZC~3|XKw%A_uu(n<vD7$?LW*z%^hxm5dtaV(jU?#%Yf2z7skO}J!-RRb{Ec=5Ns(g0{Sgrn_lTJlOX~vESbR##?;@0UtLCMSBC<(-k>?i^&Z>rs{;$$ATttqH!U9&Wp?Nps`x;TpS;tPr=sWY7eP~3FtUJZ2?h$zUvO<Y*y4{}0IhzBp59jnPI7*vKZ^hu-
vf{9+-nO|%^*|Hdn6i)??NXHnotgt>=yQm2TL>%H7k+(K3Qadmm{hUP#!S72YZD=H;PP#|D-*4T{;L$^QRmJ$WVjU>K6yUeRZK=eDa`UN$NDxVi=Bp(-?^niq?=^!q_d%^FE6A5DcI~HfjM`oP0x(6^^$-_m@sH260N<H7++#w$8^<n3iNcvb3?a~!4Pe_lx!{b<OKXu(M5N>&vXJ@sN7F4O*UekXGw@=2ZtRcKjNru&*fZYG{3+gw!K{QHke7a_aq0mSp>I{izs4Cno&*TJW)MN4TAf*J@`I^GyAo~`dy#M73gDi7bi@Lzw;c_Sv~#13=?y9zkv}QD$rMfW=a4Gom84j$LSbfv(<YJUO>L})oLD+`ETO7Nop3H6E-9wX_qAPX_LiR!tu`M2G1mvxeO^rXt&honNvd@!0R9=j{tgjXE^VyL)G^!P#o)2XVtgw%L9EFKd!sdk;k6NGWkeFMxbe~Y(I^TKDUF)2Czu@bW8Be|MY8OlS?5Yt91FV@lLr;gD_X+EvFPp5Xaxjs@oG=^sDqsZW8R30UbN`lOdl4#AkBFwlGxo<)Tn_??}Nq8AqMcKFa4LB9)rCxfxH4paBygeYAlm+@RJRA-Yv|=&UH*4!Hdd#$u-F4zZ7HP`uLUKl2yFY34XT0DZiUgw=2*a#_mSWm0-peKp5_l`#*&FqTs3bW4I~8JHy&o^v~U-~Z>81ZlpL+GrN84#au)h`W&?
D)0G0;9APX*r#;Vjsb_-20zNd27mA1XQey~(8gX1Fd<y**3V#2D&!YJHU^VJb>*iTEt@Qv0g=M;gHu*OBtM6j;{0e?9ylkF*QOuI*2%1TXeW1<<ciViYq>ix*x}!Jn+@s>8d2&Mz*PdGE_l{CZ^TT!(YC`BPJZ;I3H-Z?!n?AqJ9=X3DBE{5=@DaoaSXuJ2g`FCMl*wUl2nbAYsC`pitby-y=kIxivpkiEMTqC;D;F81#6n+`jhU(NuTUweLp@O9a>c80a?IbMHqa7Lv%c`q8^$P^0W(Xn7<rcZx`-cVx3_y8qE(=5s_MoXP3N}5pyg%xN~bHcYj%}YpB<iZtq*QER+p%$m`BbY=a&*qRm--GZl90q1Jfws3dJM=uNsLR87f|(!SqQZyG8SI|RjicoL#-+aA>L-U7(6Pqr1jB%Jb!`6dZ&pfPEt>^G7$o*sJR>wDpA-rH;?;opzYM;bEby(LD>F9rAo1g^ZO_}Pe9r>%204f#tO5CZbm-fswps7HrlCP`yrA8JyJygU!Qb!f07hCO`uv=(L{!{fPg?Z+boZTuX>8oAR#vkLdWy494m6B36+Nu=zsDyE2x1IIIojcCb!7&$8s3c4~1LuaiE_Y~d2+^s9$zj-*r`DLAm&r99<7r-1mvBSm-ju~-G627#qXj-fW8TwHQN(3GuFVru74m;976(aTay+ez%la@w2S{YI`EloXm14N_Ttk^o+nXYpJ
WPo(1wn5{*NtIdO<N3<QYa;p;r&e=02rO~;S~MiIFjELy7w?n~?Q`1$F_kgelNc4}>k-$*NX=mBdEL0<G{6(+mDx;HBJ8L4HY3L9%CEJCv<RYxZJfUHuUcoH+~<}fJBjyWs|n|F3h{f;9$kppC*yOG2?usIAKDvq{MU;V$t4k<^fMWHZ!+b%OK2~aelO}m92OL9C<&T=Z^*N?KT9F31hwOxX;^Pua{n98WDknS+|Nlt5xfR|E8_1CNwri#8T-dN6(=wYl3gbnmWsk>ejhkk$Da|)mEbSTsTuvQ_*Fy?8JE6b7e6s4S`lR7(`P@F$L5pO(B%#^(;|Y8sP;|z4g&G{goj^Qn3!S5fxn>VMydD}i$Kca#W=U0i%fAWR1UgiOJANkbr_~;*j=Q9ctJ2G59C?6REB-?Z#9ISgpfpkd-UIn_C?zL(J4XYn0RB2{Z86ge3_sV8d?Dy71qnd@0HU3a&jaWLH2!Ddqh=|3!&@4vy0b3sDn}dlp!yCQ@(;vmqsB$JJ#Z8R;QIM2cT1ANxgys1SK|_C`839IZHc~h6YW3A3ZybSbA0ZczJ6HPyj1n91mzUJi$pWGFxipF@JN1bu^ThBzCrP&K?ypOWh2v`S#*$!|okf5+5SMPyB~?wAm>;3t&B~jo)mk>l&u*joB|;elX=Q5qVZwu!D+%qWv@bK|vUb7}@9g4wD#TGtu%B1LAJd@k-F$6{WP-sBzx)DeM$5
SJHO1A-FlkS7W5da{1!wmHfj6gQ!u1KEmTTd-Sf~%X1}1v^ZWvArr_+L1phlKR`oKQ|9;6u=@gkTW97<X5l7xfvNp#6~B?OoVU6sb~-+h%j~irML}n2)4P9j0QZlf^J1Sx2=Ys_BuMs&X_uymS4*d%z<PpqJ4A<My@<l4rPB+t$_C}aznd*7q+fnNx-jw=W<1gNcsK-ca}Oh*Zt}fIp@s8~((ROgCJFq(xL76LIIUT!2;O&TFaC3(*%?7T5;eaWeGtoES?J@E9q`@FIzYpbV2l7Q?201V*<4?_{^LqG;#S2h>zT@lArS<{Y6d|#Pg7X<>e#{3s}aQ)FJV1G)kK)^Sz2zdMgs%Hng)9;<CP9QsGAoC6^saix<B)#O>pIr<nDY6lOyG;6^n1QW#|o%It66pt-mmq{;)4=?RZmw8RdGzDKy%X@e5qDoL;OiBn^ETOz<1EcQQfbk5mU@GmPcD73e1fruSQzN<9n{kLZ`!q5F(5v3-D5vTNWSevy_22bs9|mUJ;SXEr%7xlxVu;Pfd|fw>^(>v+@%A2t31?(60d`tz_J-U3b06d^R3X`*ECS{Ev>u&>6iG%nG5P_#>I9(gYd35o_QrATpG#(9zW9!tuouVgV!%y}+XJ`H*wwnql#*g^~##jWX%A#9KOVk+zj%lPwq9ve)jj7`yWE0SW6-@&bt<_fTL5rG%<rPpE8_~T4#MnmbR`&jd3(^PAzJQ1PM
R<(vAjI!hr7Q?qk>hno`Y1Q&tK`Is<@WF4uJC*1W2Z=V*_iJl7&*1dT&Su0aD{iqQ6B9l}G&T%XLA;nhgNc`}o0>b4vl=LpU88k4ONwav5OsF^B-^>0Xg*ocO5tq;{l7+V+u=wBp{>tOdBdYwtv1!)0|h^Xw|_>O3lFo+2;~~-eWroVKZ%gGNZW$5qn^>p64`HuW?Gw~`a(~Y;PISnGe8vDq^BDlQ%&kiK5F(X#xU%HoZFGpL#0n;^b57K>FW>H2oW1D5gk@cZaBbr_EM?at8RtOmv(YC{ps=4cL}}XNogrrdr9CJNT=ukfVxBcEM=1fT103(`vMF8pC`>X|4;J$=C>`<aBX3<(d|BT>lkO1t);*=C<M#cv0w9|%^-OF-jW==mVHCh^-V{e{@@E4v`f*V0@f~^bq$J}FS9>dAxQ-wQ;~?R0Fc}A#jM10Hx?gr+P2(}dKo!Z|F<Kx6Xh2oudm-Fwi)>O@?>Sw$gn>9dgFx1QWlwAqMqh_BLSFG13096>*QzjXL-2X)ClM(RWfiySCDAR%YL~{`?a0&cJ-gW8I!V!z~}eH0GXy+OWiHtkB#wS$92zM3OGWQUjJFL$ADs(Psw@)oagPs4TNb{VuegIv`=T7F~8u(;rEE~Tcd!%y0TLmFr-z7sxsM|%KfU6u5DAKlP91KmvT3^&DZ9DSKb3yOVh71zblaHEl`zW?MMz8U!J@ZA~gK+N7E9PL>A0~
Mr(V0l^@kTyA;zd33fyw;GMDxeuDBkE_j?Dd;VgN16>QdN$l<W^#55Z`HWbRu*l}#9#%+?75p4w7ZSl<zIp!?6ENeMsw&NcKaep`XYRlrslh!d+I)`Vcs@K#nUoIfdtL_`Q8m@rlg<)BUw;sKFF`hiSwAqu*$tPh!ADZ_pIF6{F>dXXX;%FC<RMqQYK^)9t1K>cPCflC<d#jIsoAB8UbjNTkLD6rA}>)SI}K0dr(QD2i(A1ey%@-nBBq(HE<Y71HfuM04iGxUG-j}G9csMjbn8f13PfR7QrD|rfH@z2il$i2k3Nv$rhW@#_kSL6rmQ~RmjQypLWiwFqoI#?);i`0zVD%fTo?cgm@c_R{|qf)?yg}9D5Uoo;8l2>A3T*l_Yd49sePmQ_e<=?UZ}K{D#Rt>!|DJGSnjzuiV2adW&=Wz)|(LSmZFI|2;g|bfS2(V*ePfW65@jkcrcOylOfT?abhmZOOC6Sn?MHm!Q8mgl&^^cpC5D`dpBn)U^J#j%i4o3&*!8=co`Lk*XPeGsu<c(6+L_HoJ1fSL?OQ4D4F^CZkTJ{UUl>rPT=FLJ)Zp)!~YB$)g{y`ewuTpC!bpM1K6sVYLGgBLI2=s9daOAPUcx@Cf|VdZM{#*x&Cw)vxf&B;VprAbJyH+I*|YBQ}7!{1|O7cY_UWI{sqjGXR;@nx8YnEaYxI)5fjX|`%L1}=yUvB!NX!i<T2Y(XVX2SVz|K_
nCAkg%&WaJir~c3uM2r{q`EXSU!+52z?_~Fg9558w-F>fhZm2Hxt=C`?xm|=u<XQJ#0<~SQpG*iw%Uia2q7&PQeKG!o&}B_J8u}6Q(a%jM;L^Pm4bIdv#_<G$n*9ag~I|Obx-zPglCYT^A`%hN-3h)%7+TTT%|2y^}U;$=yeJrf6yK_&RMsSzmn_bS6DZ{Rkhj9O`U=2{s)r{@;Tw;DZ;GD{q_ujyaGOmkD%wVdHjE`?sCzg4o#YkLz_PgB*ouoamEmwTIJ}|ux3d7teAbZ>Tls`e~gp@m76c_tibL5L`FDu*udLfr3u*F6-wDRB@QPg?JIiGRp!SYnHW|pJN7nH&U6WApD^$aau$L>f3(SpU|o)cIA;U2*45lyIA!AlJ1di$8d{ZC0P2V?;$uZi$T~I?n#-TCYQiuj$Kh$gsxUIG>MqAUJ<&&*?=tm7E6TF>!vv+KrlVN^m{iC1gZNDjrzO_8I`fcVa(=FZQ+GWyv$QP8+`mc1;>4m2>W3_BV&dQovXJ5PM#UnAKZcP+SEI<?txFsj4OX!Vff^a`>o1XJXno)*=CH%(%m7xs^F3HIS^2vsiBFV^RC7+xQY_Z7jH|gi^u=05#G}1fr&DQK5)R#fOEO4I89jAMYViGW`YZF4Y>O(?g-rY!uzVE=IERlChq|dvdGDuosvm-_4wP)5M%?M&`>B-)r`ROY#)u~(dqQg28X+^aB)~~hDV3HHJOu-7
<GwgFcd_JPs3EVZj(+%3x}C{CeqR<N;lG7*VGSW}9FTVcu!e^|OvM`7$olpSGx0jS!}dF0q)NAifLAUKHN0WGCW-$|l?Wb8gdmmF9KGq53#;!_OobdOPb8S20FxhMqWM<!ld7lB>k1=)iYw-4Sv|=aao4nkHu}Q2LB|KSx=CbC*1qFInq|G`aQMgaTqajlVl!5VlFf20wZ{ejBCtHEd4sZFlA}QHw)(XsE9U+C+N3Xk=viF_bk&D`Uj@L9_Myk%gRs0Fqf_xL5<$IRGdmu2iY54SI+f8(40!+2S_R!6miW{=OnUYQUyo_Q-^j#tnd=q!{uk^k3}rS-&<&U>zTMhRg=wCncq_{zAHNk$c)cj&CY~_ibSJX5qO6ID3>wi~*iZ^@>X-yFF$berO^hKJTAv<@|1~%QH4o8&H{99nvBnRi6kto(2v#45AAxkZYH0FtEfjee^4H`Z%_9Mj@%K<1imP8Cs}JVyz#hs)#U0<Os|`a<#{)q1^T{9ZIdQL%t+(&Z7UoONLdjGi41GOm%K-6Iz}@fi7q(x?XyzxqzdLgCCXY5wLu!<BmIA`ag>%WaS;7=ZYhVk3Q5UF~PV}&9!02e#x$69Cr;1EjMtt0yGDG;G4IZfK{QtbzsDxiM6XNsh*$>|>_kx^wk*~EOf=!p`3$&bu-dah&dbK256{c%!?)Y!W@16ab%+wqf4G0o9bh>`Y&AngT+KMgemKy|70ns>R
HL#q!w9xP#vU3~`qZ5TVp4<!x+VtH|cTcES;tmET^;$V&C&|ba6BmWq(B=9H6y>$@bDFpy2FHK)(5!dlZug6e>3kh_E_@Jtv3`#jW{s}Ly|WN=oMPAa;TtA?QcA)|PT~V#E!o^HpBTMe)E$@VT6)F8WqHG2Df4yW#oYwC?P)W9L4h%w2vteu(kY)M*qge$2`+v$PMRmMW*@#0Hn<vt;yUEqzco}HWU?mqOwZcBcoO6w(3QJ}&|YHu_a0lcQB*Oc<bqtwEzRZ{R(;<Z%Fz@GbJUv9Us0?o@f8;fH#YoV9yf=}daBcDr7n}N{CV*gR=G!#78!5E-U7Y_O(YgB3eVYN4c=G?L{<QXr%CU0(ffHvFKU6Xj;7(x)F?Y?Bp2RmS|*wA<lRy&S;jC-9SZOJ3tX6&YOGdmgWVo7q@6Bp^N!f1D2%Z7@1$v-tWk;DhHD?oK<8vuDNd0C0+gYqY~5{LQB#E87J`IfXF)2~h$sc;G?W4RA)H%(f(w=iKE8$5WLivGvV@V&+{r8xze;T6aO!FnPBtAO+t9k$savM0QojA%K2@mYuN|3skr*f|njlV)7}c#_tu|I<Vr4;#0X3vc)Ws6w9)<?a?J|4^?>bPKWm)9lOSdWpu^gHqEVG&VV=gHlcg%lkT;E)HMo68aNp2Bl)3=udx$vJzeL~4!O2sY)ASRX9V<^<C5?_zVtcYVVwE8j;9k^T!)FPo}CQ-km{C~xW
(%XY{vN{%bn)zedf|RelkO!BKm;i<jPhkBL7-Z4POvSnE#4GsoUL&JCkTjxALAez92dQxR30|WXFy8=_R#1+Xuw(4hGI0O6aCe?6uLB#9-1Fz_`$+_A%0XqW#cD~NA3_QCut~Cd(J<G1FCUd^i>Kg6^R$BhUz89KAqBj+&>QxUOks!)&RI${Hqu=LNF|PHmUp0xE`6WgvYr>-BE#`zYL=$l_I;~hmeqo~cZt3haO54<PV(At+y8is@}+2o?U*>Qk8*wiCWU?w1%<JXwu`CuJ&7buk13$Z=0nj9sMYYL@s?;f?(OBtP&AP@)~!zPv4}U#An?7Xn^J%2$TW|fX17#SoxiGY+L!di3Mnxlr6FtrdA?e9e?03sxHvLI#<ao+t)+s%CEFGoDd;|5?7>7xw#PQd-46^=aIn{|sDU+llq~Td+QRey!P0HJ`PSUhHN0O##?TAf*0po2E<kpjf?&!seJF@qY@?#^Mb>R*t|W6ZiHVFwfB8pbs1axsx$H@b*P3KYfqkQ7vF9K5zBO+?rNX7vyp)_dUtMxbYawMwwN&1cgyd?Gme@`(rJ3GRVr-#BPKFYfP}dL<qDaPU68k|I9{O0PG}mTIT?5NSkPHo!ZOF30?$5fdZWP>tx`|t1$aZrbA}P<{MflG+mha#!*QQo4+quQG)5^-5XWbV=$>`ExSWRW%l~5#&B;1A6EC0nPWzfH>6iAc6D=sE9*mBP)#EI3&
ExKuq-{hT5VBk~mP`c@JF$apEF}+thQFS*#yx|9ax(Rgy-6^;c$vGpRA0hp%dOvmJ`kcmA*Fi=+V~ZAPc}O2Al`VH0Q(8S@(r`M&>sgO~_*a1BpH0vZs8@ax0FS7aZ}v14kwuf0OP~yEA->TTc?iULYBDfF7ol%+v_?yo4ZY_9yY{jLH8uHh%6W|;EWEL}vu8s<MNs8*jYyvE<(0I`_jb8R2*70vl4db4Se1XER1OtfqHX{>(gl0IyA3*E6D9DW$+&mwzR@3|5Jwj%`J+#)WklLou*6iEv1Ftf@Fty@V_+UyOJm?N@>L%&QnWQ4ODCsXU_;K5epe%ULmrNzr3R_i5hEed{<y*#hJa!Q(+f~k5*YrE=JAx}EU30<Bm!7OPSvZHcPV}Qp0W|zp<Nh%kXrSV)%Xu?VN1A9@AFtBQ$$Kze&n1W9wrHZ!Q#Pq(&f5C3`XpOgI|F@5Hp?+MIp$&m>qFh)+HQy!yVEIMuD`WyCz&f`Ek_%ndG|WyRU2Bi~ZCWLNe|kJF*{FRV*&nNHoI*zHPf}x^P##%kNrMSd$d#GN<kSem@p5OmDd{^waSX=5uXAjf|LpX0+<4yr#Hv4-Y6?9-9NN%r`x&QCkT+X-WWwu~WB)YOtz%>7gMWs07=!{?D$CW=MFsfg!Nhyy5&mM`Mpbe2dpIF<cf1Z7A^8uI~jOB-<Xp*?2PgfE?5GQJ}S;J%(PKZtlpVwaK}*%r2Ji
RA%ihNK1PhE3^t`7RV8L7L@BLSqwFYm<(w72{Y1$dPS|dAZiH+Z<yep@*Q0n%=!gz&TdXdJiCSNxe=EhSM3ZWz!sMVx2UU?T>Aa=bgYst!5fI)mu2I%lc%W^$Ge>I$THk0@R*AWtXUetd`R!X^}Bj_DUKzdK>}yWkO@OdKCyQR8=|QQJ7R10smy2)G!N44hN#0pu2ZKBM-rDrYD7ooFROqAaH-%byO<=PH1hWo+NxnuHpTS5nQ|jJNHYT^*SLVyAU9a-3r}4AL!c|!9!pUO&~V%rr*i@G&cuw1r2hL8V6<{ZaIYn3+~|DUT=2}t;n`?Zo2WA?cLZGXL>!*`$`#CWS5TL*inwi=w1B_HeEU+9Is99$?bu(@5oHLqlTnNWlt-vR*mp~<xq}V`q|_MZnF)QIfAJ_l8&dTKg2V2$NErG+BJrwx!)plBh4UP(^yOC;@0@L60r8#xqEk3`%yZkEKKnkBO?yI=+IA~U5FFt;WyTpQORtAZL)8fq>)F=*I+;65B*w3}^@IHmX9AE1c<h`^)+?MqY9?ZT057Z;!zu;b9C8@kXbhd7f0{H+DIpXe%z+8{3iQvw7XEYjz(ewN32wjYO+QwDbbYdzN~|8Kyl^ybmat_54j`e|aZdp@u2K$HQfrqPHKc_Nm77S@n+cMyHCSc*CXwwn%+?DBq7{SheI<ve!JoMQ$aGcekx-~6Y6a-Y<+lr4*J|VQ5E7q=kL{J-
cf7MUIqAe*sJM`6+f`xGI94cgv1#9oyNc6!qj~UdH&@JgD?4Gd5IY0NJGPlL|9b!Jt3gORW2WFbcb`=7uK_<CQCMGaaLn@C1Vj?(t!?_?o6St9g`|-T>E<}t-}PPo>Wmk4@v(t%jY3`IfC{5)l2N_D;gC>$h?XH+b+uuj$z2?^`fC@>jXvB=A&a5xbQA`T{1XpYqiQYN8dWL2Z`eKB^cL@2DFY(_M6&0_roJQ<8&khI2VaPOI;ftTa9&e1*pad)4%yP#6<?<it5)V2#lVW~P^bhwT<hv9ZNcsOOvl6Z$fblPk?!$w#H9!mJ@%rIx@drI?Z&{;h>!q$L$p)Ns#u=#bAmv8zqc<7p~?Rug_x@%$4f1_!~Uj9kH0%LXzf@oU6M|dS1YJ+MPL&QN#mwBdWRs-XSzo<G!+T$Le6P9L76HijASv1ntNBuNCezB7J#`0q31(&DaD1Xy=5h}$Mveqel(nN%*IMK5QeB1P#iO=PqRVu#mu(t7#vSyx^_yABNy8cOp=ONX?<%M8#Uy6JQ!dW1VsyEYOVSgd+zYohb2-7)Gsl=ZAds6CAT>}+a9+RfZH~n#^<O$<ZvhAl!waMk6588Jl_?0pdo+J@l9g^7@|^|1KDr50l3v(5NnwvdhF~fYm;%T6$~7kOKj7NPGxB918lYzWgOfoJ<K*y4IQVnCAE}%<zPNNpP=g7|BXm;=CdZjw3fuhYiEn){PpNQo*9*~
v);9$2LRq$aS2L(62h4py4CzS1>;h4$p2EB6`EK*|AO07&6hTGbG?;d6ciNzsnVc%-r8;i%RC{BiO1*c#cbvKV;w~q+(CwyCu7h`Th&X%fZ?jvSG?ZkfaTt#v=9x;Ke$Ev3{efizK(Qs`!Fyl?W7&pZ8w7K!KE>mYr{f)TP_@ZTToSlH8MV8Pc5%7dI3rj45^Lw1ai(<rjZNTMOgZCotR$n_hWT%qdaj{)h%p_5PL%3?J)4Y7eN5?)zf`5An*frOiDdHM;LB*or|96Y=xuoV}KpR-i!rk<{r6N3F)`b$JBK`LQp$@c*3*jnX9>3cL%2FrT__$RqYi`!GAO4>p^aqBSxMjB?@fB1^a4E<{b&!>)Z2rEw!7C`lYycFCNPP-o7{CR+wTKFfa_pbq=S5XoS`4Q{25;xZNGg4l-^l)}ogvCK(ClcIeeH^uvRh2>4J$?!a<VZ>I0^MhQ22DPq|NyASM(SDXdTc&X-g5yHEb=j<psE2bhGmnGJOuwX(|Xy0)q8BOVh2yyy9-1`hUtid-G>D)hDMdZtJ=i|Uv1RI$0qF3y~WhDn5^mJ!#9aoI!4@?8hyNb#1PA*>WO@-TNi$G3B8mF4vRVp;TMo*Rq;CJ1m8|{!MC5eo1v5@B(E1BLfVX~+#K^;zUYx-$Nb$))vlrrK_wXsCsk!gZxK~DLKWQrwkoli~H3Ap|-Rm7fpYLXapMHk2m%qc>>IU@#Gr`NsZ
VP=?qKGd(S5>-<#TlqJ8QNV6fo9fii*%{zZLRl2$$i|}%RjwHG00!Tk%lpE_ZcfB~q=E0q;eNQgp&2$Wz!$shB4{F@bNINh%Fv`l_9k8HR8MWK8T(B6gwScGfo&=-SaxKg5^q_j!`0R%FJif-s_qHZWdez)23`+%TIJtHcpc3XDfnU7*0e8t79FfLTt|%|CiftqavkeV&*FNBUYje~1qS-cI(0_mknXOCyp&Mu84?CLP&hl=jy#8A8CEP`evH6t|FDRMo2Bmxbo+<Xl{cdo=D+oR>qtKCrx#}sP`zlt&1mXQ1yt|J<w|n|HS!gaL!&;JdffqI*k_`B5LcnCE%vR8?0@I*LFz51ZXKPummjstZK_a{3_{7735aa1NW>XA$?-qU=X<kLU;*CIE&v%zGRr&rxyr-fEi5O>Ie|qR_77Pef5v%#i`RVer~D0_0Y;mA1O=GwO;#6(36;PJl0vx@wlQX;1eD~|E)oPI{es1Fy-`^~bt%8vCx7f7{{|a1$S3%bgRKZ;o+1^;To%@saWx2!@3--$$QZ&`0I~gsMJ^W<E*E-B{o#N{cEoWMHx7Cchj}9HfMOG9d)m2<U&gKkXETxQZ9m{gd}&b7Ol++>2co0a>(0G8;E@1#2Q#IvK#r#6rLP2Dy7OL9EI0-?NL)DbpR=-Zj?MN^yor+70!XO6&)<G-1pkuGv89ft?_st)15h`|;EX1Weij>lOb7V;Q6SfY
O;L=mtN1}Nw;$%jG;0a(%9W}$P5H7kqDc+;^qmsJuH4cGq<cW*^7N*a7aqmiOieuNgdX%w%wTw>p^x2aV;EOkq%hC|bPHg7y%i|q9Q?mURgh3(S=0FGZQ_ohf8Z2XC+e;o2KZWW4fQqjeSY`p%fet?YoK}7hJ_m!S*AsyTYYjaV|3kk@1`trweJ6$XkCQ4k_04DAoxnbZayoyc!FO=N$2|5!(4>%9VhU-KFaAXpQS6sR2a1B53i-15Zur1l+U_HqG+L4Ov72xHZ|?)HKUhA3a~0>lfZaYZwD}X8+$wPG78l%cU^3X0{g6V3BAkiJtvq^9gzfWHF_I@1Fd+}sLVx7xU*?}NgA@Sa}%|Q1XDMI9P(ZP7Dm(w<v|dQeH+&R!pV7<CEBLdYXjP2g%~gK<S<;W8OEP9q^PSl4i5BhO`JAWXl@cZXKm%D8mRWNLuW|?4_B-bgj^t0kEYvnqQw)dV~%&xyaltKeK!bicslSe(;l-y+Q=I%i9W=?s;;l7g*ICq?MPzmAS}%&sf-n-1drlBI8?SADpxE)odB*7I{VxrY7CWjWdjOK;Pz=}IMVNQf$e@LrY-%1@oi>8fNrZ^*dM%TeSO@hrv2h>){ccJ&l!8xjq}zvjqA<G`<k5+Y%)!-!Q%W#JA4ytf;U4(4aA-1>g@cyb<bGk`(P@ecnRJ1rZ<M4o{%56d7qh4B8`;TpPV3X3H~{0!i}hR*u9Sl6xQD^
^}=;YXet*KaR3R}2y2KX@E8OkpGt{!vMXR92uk7pFkp0}12y05l^Z_vpAt3^!C|r*upeXp+UszS#uQA`u?`P%1B6k>KOs}XlT`cMS0L(+<j@WM7+Xq$o>b#}(k{i@ei?GjN;}9(WG2Ph1A<f!MVF1|TwVDjqx*anZ{kpQt?&8Hm|R$ko{=_2tg{PO1hHNrs>0*%X=fI5<K#B=Q5(WzK0iW!yVV$1F%8gR)*ssjsqc4Xuq6uCTrl)Nan@C}oG3LM51^jNrWc-p)Z6-{z-aF`1dmB{@PzxeLA&^Hr%bzH1@e4@*DaI2YzTG9FaoT+Zv;QqJ*7R*GaoER_1Tv#iyh`A;#j|_dM_K#%0F0DdhhF2XQbDaaeo+48HIcyr4^oy$nJYvB5h6H%1Si0i5CWtVE|jol@uVn=XsJ|$(lJ5;y-qT0{D)uJW%W#j0KA+4pjY3Ph`YB*@Nw4t!W>?!2*j;SR^F6>~MRoTx*nsVFKnG{6oOuE`x0hAABG;>~W4Yq%%G{ivZ(sm-KlbPBh8|1jzoZj<W5zcpZ3%^f&iGU)Vr@nA8}7|94!Khucz5SPlO*5HR$cpSU*jG{p6;<&Ch9QJP0AF5hv7w9TGNVeUk)&F~GigYcQy2<enjW(+@Tx0p!IJOyo#TRk$tyNvhC0HP!%;Zcn5AizpmXETUDys$y-A)o5kz_4n42NMUK4=pSD(*wdZV(ST(QUKsc-7>Pxv`S=F
f-QY%afK|<ym|$7RE-UHz3_DgG5a)zt7n1g1*f1_<f2rBzOX?B^W;iY%;sZFj=zhH@jwkfDWIoEj<X=e<vn1j`Z~=gEEy|aT7(@^DzC#P&!8OAy($-9kacyXsewyAX4RWtN9tK`7QF@3@5t{oo5N)B&Qx*X!D}boe~{^ciX_Y6UcpN+cjP4slIE3B|ItVB_^*A&^S8FUT~RdcvwOY~<qu80omt)0faE2&_RaIjki*859QgK%i^?k7AahruPOFCjyWeZ1UMLi`SYC0E_1f}qXmHq)UjxP1MA@?)+LA@LDs|t0ze6~<y^<-wVA>Q!&!|?#*-{iTV6<pGP9pU3`+!%cp|BZ50^8U1qeL`}JL_-yCpoOGN;X=mA`K};Km6w|UKV*$u59X>YsT&^8v>sg5|QXE^MES~jQ*^=(YU9%3VZ|)7U6o`k`KbGvGxgA)$>&ySDO?X?{hKJ7J3%ReBmNdE)*k-a)%p5BIiY>j%<<e8!c!TOg5S5@I3-zX~k9zIb@vc3}}u#zl%L!Z%!LnVZtw*kASeKn{WUC@#rHZo8|iItYZFAkoD{@mNFy<T6hLAP!eodv206d$tKG^g*&N$d_1aM(jQZyZczjN<?ohWEti(vqVL3vr9U}!))4rP0Fd8M!6|kG+;*sm^LrPXolT7A{>7SVgQ@ZbbkVow3uHvU23Jf)%WQmG!I59>Zz;sh^^IxzIt!pwqR}ue*(Q?=U$&dC
;YY%jGgh5|vqZow1M1?HM?VEQ;B<5}%Sjog<zdXOC#55&#0jX%t5}LnS@ek%;qk<mH|tbv@K$3%PN<4C43L7K?R<F7kMm^L$e_YIdH>8V+yZT74nZ%k`7^NvOF${eQnDx9ZpQ4up|YH;qy;;xh5)D{E*SsfRYTM1_^}R|W3Vxn_~5B~eN9LfV*+u!>f#NLAjSJS)~Xp!QVzwN-tuHJ*c^WoOErH{ONs#R$!O?aK_HGzf_g}NZz1)Wsl)qpy7GdB0MUZ#gO*nW87zUep%XcohqiF_`9l-`qS4|at-RW~ABOY!&EcV<aAKv9coUvA1khCd)FurYke`OJfLhAn62l>uwr*>k`YUln$rWMS*ai?kQ*^s13r>ETd|4zt6>(5;Fy5719!S;;x`z!;woxksg)r|+pn)n>z1&?=ejfi;H6fE<$1at}`n0bbV%3y!hRfg<JTq}CQfwW$gD@Yaw4!sG&aLD5+33=k?n|dC1{Yej#n`$y+ufdJ^n4LPQDj<;Fs3j-kxMy8e)-O(`CUM!UIqMJ0v|IDWTYjM1D?yM8%&QalcSC(hU*jzX0lfzUB^6n8xcr5&Wt4{gd9}IYeSY0*8bZnNuLI*K1!f$f+m{>rK8LOpGNdDBiC(seb?O9rp6TRa#2k~7t`?x)CcuB2V07PU;!2^lu8rqKwn{J)Vd~NLO|#hdncwaQPll2$RQqnl8<Rl5XH{)KxdU|JbL}@xoLi5
6tad~BEzRjA!c_Qy%<5`2io3iZ+CcuK%znQqZ3nspK5MyZaDeMF{KLMSE@df+!3K_`JETEoynoL25}S*@!+c?P|{1n%m+%lh20)hk5!3OM2Gdg(&Z;+VrOu*E~1=cQ+gpX>!8G31qwY&;ikh^%mLr`P<IJn0H(=hEud73-*1-Mj>W|>Z`?n)L4%Ov+I`E5H|V4k!(=XB(Cmo6c{dCZ7U+hr-GBsf+6P#nn&NA2YUWPX0Nrv7p=R;FLWOJ)D|Xdx`@(_MTkdq0^<*1ELum&Gi+EHP=lU*}57I87t-PU@i`)}bD9s!Hc|^%TT&d4~U;AC2IeJbJl4wEd;T!>8T3Ebr)6H&8Z5jQW^A;btvsHFm$%2f@_W0QDp|ZIM3nHsoz4T&NGY?4PYivx%k+2H^#Dijz%&J;FynwdCOZCkDyFQz@K+W)hQeKZ!BzV}`ewbCyO86#R>b}oa{9_wjwIGk@aQ=2S1zK*E?jv<B;bK8*niAB{iE#uZL~zYOa?!NrabPG8<PsIQ(gas!<ap5ucz@C7B!I<wNW47=0i>E%0}u+>wfx;^!sHEub-qT^&J&AED?(*(CX+c8!U26|SN;LggQeMyi916U%IXw7Oz?3-UIKtN0W3cdhI`Zc9Uy(aaW~nCad>Zh61a}Es{lm8FXSV{-0t7Lvc5Q(L4ZwO^IK8p5*U$na3mnSkb^UjXnAW)Mr@U^5hj3bfsgn7Z25B-I&k^j
i&PbNb*MrfcWtRj_?b=LglQ`rwQl)<9`GnPJm3t}vSZid;*+PWEY>v8Gk?|Le(94KmiwxnHU@9|PaO(ANoKEhWt5bq_I|*Ra@YfoGH3_jl+4lRCI>Bh!Q|f&w)+hog3HWlitB=^HGF0?%z({c3~Twsh__J~qDc%P|KJg;MbljWAA4MdrR;z(lrjtaKG7uJkXH8)1p&E1-fpMfT1#tdMUzv-$-x4=?3HzeETPnKIGbVyj=Ch$45$!e(-%Gf@5ggVbRMF0O-w6*oa5F0|8-%mPF!Z55=!k7Vi%Hq*Qr~Rd4ziIU$xXJjJT-(osr7_xm@iAurz9T(TV3;cmQ|0GkruSNDF8UUdw0A&R1gIW|0>&F$?S$J@$x<T4^q^;=3PD-K3D(cSB(W$Z`_4a8jo^`-=FSyY|BuU@WIRa|l!EhR^+%;sW0t5=A_n@(%CIKstWq$1+^4!vCw1ppok)sl^(>rI(^@i!2%1V4G9I8_U@{cRiPa8dzrRG*Wjz*>(IlbD>v5ZiVlmkkvs|sXNfjIDVZ}Ikxv_Q}U}hH#xA0_cgg^qUr+H(hQA==dw0G241K_sX8y6MVqnNj8L`j)2^e#Y@)5ICo>t*Z>U<l_ixqB%v?M^0n|U*$h%_yWER?>Lu%|z?G0MDgTfQ$JOU-Zf^}@hF~kpTr61+3I`Uf$6YW&p_0p7!!nGvUN~jL@+A8Ib$$M#bf|TeZi6teJt}BPX4(MS~
7sHmAodb@MlD=!ZMO7qnVeBZ8NX%^!{LxE$*8mFi&R|)*8K24H%+#+=*GL(HncQw)TKWiZ^JrA@dkF5Hh?jiNGfa~o+|)Y1BQO3v>EK!QQA+(QlcOZG`q$ndSW*fJvS@6s&?IdH81emfnxMlPb8ar4nD(T{nS4cXv5T~3j^KY`fm1hC!m6-F(!Fv{7X<JMujh4sFk*N|xla2c+IPI=jNOk?J<?wLja_p%u6mSTTmxq=A#6|486w;<!$*8k-$9Iz6$j#r{Z&4`kHd}8C>kPx?i_k5Ogh#Wk+8b3NM0?!MAUAjUgaTa3((Pqx6yM=hND`<V3bWVBngjCyFZre015FTpCPZAlXI_%6^KD(3bLpAtJLA{m4s;EIX|Jed1_4#z_}l$i8OF@1e5e)8V3%04RsqX^e1yoh$eT`aJIenn-5xYnPKzz@F>8r+4-^}j6ihmaSB`M$jWz-w1Vue%*>P>%AMRY35}u=flB~X76o;DQ&{BhO82`Hepb~nS|@R<hvd`f5`H=M^P*&O#l+Q&GE#quS&O9<481g5GidseSMfk9`J~f$QB5V{VkJsPRRmHG^=4eoAX^%TYUdF!D+AvBLa~v>lzciSG-waU?EOuwim_E!gZEn%;06A6*0+!u^pN8-eW$bev9V-a(Lg*5Zg_>(cKdTQPXS&(*P1k<q!mh5z!5#6;A6&zL0sh;TLs?x>EAUOd|NChgRZWs2ef9<meASM
Cxwen(>Mm?l>Tz*mO_T0ssIVE%6Mj8Cq_%J(Y-0>*Up>!s1*Qo^1N91u-5pQ$3Bc>dGRVPoClZsq*jO_=s(cGUm3yG!jug9Rh*=Tf5sgIR8O<B?Cv>gad)9%F#3uSra0(@Rfam|2(0AuF4jMe#{%d~Ih`MvDgnN1;umIQbwXa$Ca`~betY5xMI(MsQ|Xs0kR8clSA$N_1)iVrfaG!B>e*jppcdmhAjEKN`2u3>pguW9Z!-gM831d~S`Rbvi2-d)R+38y8K_e)|GifRatd;L)Ds{qk)~kqUjK?&omuwO&2v2v$Z`AFu|`a$O~_>3UgodYVOMQCGEu6n8*AtxK-6DVM5)Np(i$IIkw}G#Y+_87fjf9$q)1L7MSe;<rJe@q>H2|eY9vT53Gt^`0>(&Lpd#Mc4Km{u?ZcRdEhQR7YcGp!Ri+ohc=xd!4`SIswC#yXN)3RJxWjcquTndOu@?xZEpol7cz_eNDRo9Xd)lq)u$WOI)-NF%Hg)?{Jr%~h3%Xr`)6=lh_{ufWDV#0*ReWU1Kc6)pu)ICsi3FZJ7<9teJvH3s;KiO`*{g{xBfn3H;pTU4AX#8xy!f%BS*Mbqok-Y|7W+QUq(ay%e#JAoH8%(EKTGj#;4oqSNPiY<fkS@<kfIzZxbf!BS)5O(pUcuV!abA<v#)+ue%5WgG5ffN%~;%&V$y}XfoaPn048wopZA95(b0?&y>iNh9sk8j32NKK
(ud@I|DmbH*|VI(W6R@9Qb1X=9)Co-R~EX_5kQ>sQ|?t#$M*E?*E?}%ZU*iu{;0dNnX{P#te!y!Ge|XrH5>7N(3F;wC^tjs6H1*VG_yC79SIf!LWx}MCt8WtS}uq)u0Zi7@hFKI9rl+#1q^fm8013_sC<IFV$u^rYjveNQ{SXP!y!>zqp;_n&R0N>r6@I7tVc37DAtqIpGHv+AK;^qLle?F*Eirg%(`2MJF33B?8h1SwORU(JoybP_vDgL#T$5z+xVZmaG|`q`9hG|ED?O77OztB0%GSNWeE}|scR<7285?fdG1jj4}j{2g?9f;ua^>S;*@JPvZW@Gn|tb;1}|Rii+0kY?TN(Faj&nF@84nTfHmOQ8+ZUTDnnJ36KXTGt;qb0vl>Lm*dB2zW~Rx#(;<g>BkEn3J`)`VH8=6Sf%^6OM!ZBF7A53<>xA&ltAx)VKr$kfrGDX=2i_=OeWOT_GJ|fhsY@o$Cey+0<A;+@s)3AoH<8?TPYQB${G5Aebqm1j!lyXvgP-~Hf@xvNsG62f-{07y8LOM5Esp?6A3T3fNFO?wG%zn~ve(Z2{|Who5;W+12F@t?EM3h&imPBWS3Rbis4+MHINo8ai=JNRR9t7oFj#OFMX^O~)sIG^3v!!%2eEUGLofWqEW~N{FI_99N2h2{v@^;i7Kf=Xy_Pn>oNn}tCP-aE!rY8x0KqieVb*?m7!*#NQ!3A0dv6IYRL!&{
&~mi$N->&zp(RAjYYu#Tx?VnHPsf%g(2pl0r+^USh|jqQ^og90e`tcK{rhnYTW8^U-$%6TQ3o2fjlpQ}MJ(=a<&-fow@qoT8vJ*3dvP(9#q&uDg<miau~l;mHMccdPO+zew>8YhzLGy{2w7Ui+ZkpsCL-x|<Kk3gqgou;=V<Sd8g<Igoc>*;jLXAUnu#0uV8_0gQ@iUVv72@{J-UBdsVS61Mj4sb-}sgVN8Y4;v-*+K`lJKKF7RX9_Bv12iMpAgx|575VbppHTw`#zgRw9C;l!va96Vjn>uy|5O1bN@s&chmbzALWKaRVM)(5sO4r$Ra3Ot7iNNiMI_{M})!g`hTXbSa}kCS{$ZhixBOjJ9OU=;A2+u>`CmsP#uEas|VmaBGJR0ARH0{@Z-st~6+?;nNS{fw~I`oN46G=O}vOt~!vDksXva=u87U)Vf?KE1jNF^QS=5w(}}iDXDA|6!(^M`qi?7)~s^;K5eFN|?JRcbA{eE-Nx|VtDk6WNh^SZp#7(s5-UMFK9TE9pW^0E$xBX3jNQaj@hqCqr$pDb<S{lYp;410&er>&X~3;jW#w=uxq^ic@<^f>|IlK9Lf_;BnSc`{TO8iG03v&VfI#-EO@Z2jF?Zl`I0^X<HwN1i|8ld8jV3UsWBX)aJt*L&pUju0JcPcw|mXQ2^JamsSK!_lPX7)g@?hZ5pR!r+UYt9@A4<-k(c^78WI|b`e!lZUsQ$`
z+`7YUT&qE+wDhh09wCSh;*+IwVB>iJ9cU;i_RWdZ7_W&HPNdwW@deaW!l;gqw(qe452h=hM+kTkJvB23}Wi-xQ0F-;{3dsxms5*LjZtdhz&vk_;4bC1-s7+%$$fC1Uud~`haN+hTca`^d!iJR3rk{UCQJ&9433<96?68<l5d-lMnc@A&N(S8^O&XxzUZxlI;NLZ<ZT?fwm5<8!E7D=8=QrOz+s@;XG-(;P;GtfVA@!h}-ctl|gl-;4o*g=B{w(eLn9Js_MR?tkiLBZHfabxl{BCFq}{@&SY1e-V7lC7N59AHpZ=hqnYaLKrK3Fx4qJtn(NP6raH2;!nk5|lFdOXW0LpEi7ht8niw`f)WN-=j15$);4`%)V_qiyyWk1tPllGWrfwA$d=?h2fN49)(r>^2YAir}v@0mfLVE|{-FX--vr8gAzYA>(<lO`F{vs+-V%z!BS=kTWUj|kGx#Xzlk%il8e=XQs$i*Wy(j3+53g(Pc`C>1SAb>DgU$dTL^nZBX3-EEB{AlUu`LjN`y&Jk>u2EDs6~~#xvU0s!N8a%ToUJAF$aO(RK2IHoM#$Qa!JOh7lsU=<<&cs6FL`y`C*V=&Dm&CB{h$aV!`e$vi7*sNwlt`bj4rtA3vW>)0bGj&0p>_9kK_QVXp&Y%l9n;(wQ?U&>8Snn&ZnMji*wZF*)?ss>?JiaD$fFYbW(ubT%}Y0VaF{I1$yOvMr}$nRtQ4t
${A^cf4<U&w<&KL?P6cAxW)(_VK9t@A(CTLQ2w>;S2P^!pEI<y7NnC%%wM+4bp0109GsqdshFfygs*f@+tA8pw-L^c^*+9eJ&~t3;;v^~6B+1fGUxa;T4EZC<1j|SiU=+4fIkbRg9~LbJ+1g$R?9VTfi?Vk38G;?NC%EWR(Sl#iz`{h6sryE8!ftv)%Sfp!hAffMgBmg1}(uCE3*MW_=)$tU_`mK)tC^21-Sf`AEXiGD6YF$)h+ap89=Wa;yjsk>wD89*X84ykfjM7R;74d<Su$XUqee*)BVuU-jxMskcX{4rjn#$y+w+}JKPUxbXQOEbL9~pX~Ys4SI>kV@)h)}b`2X%Qu+a6or=$xR_BMM*cqUQhq<_KIOHc;2km&ziyJ1sxZ;s<8SekxY6*q@g6t!gPvkBe3T#FTyJN?yTB@GZ?rDDm%9j(U*aXmyx&f`4DWr9^H4nfDNN|ghU;f~RoXf3#OoRMs@`UvyMy%k)@L4wA%!%O4ZGdsTzY>@*e<$2iES#z1=d!Kn@>g#K0khO@FYa&|H@@S>5z!Ff_C^2pR2scIsfBTVveWzb#8RCYIG>hfu11=;M^@l)YFcLv^E4C?Vw+o?Y;<EDq<-cQ6KxVYX};tBIxVj67wo)p$_f5J*oH|V@=+c9g)L0jztco~uF|d2!iVgu$0Q-@Y)pfr3S=;!=so~_{Aode@(1h_3KuQa_*Wg^eV}`CtmCY#XZdj1
!Y_r)QX)dD9gsht5lzLSR4nzursIc<LXsFM=T7Eb4!+Y1o2cM2`<Gi;nvu8RbyhbX0X5hH^4Q?RR`?!rxj)>Ox%dt)2|sb3TvbEcbZrHlI_Ar+q1@18q8#bd6|RwQM<YS2S+)T!<qZsMCb1HCqP9A>8@@^{607Rp)u==}O#+tVp|~Lvzp7!=LDfnG^U6<+xOA(SkfMV9$nu=jn%4bi<@6zXh<pc5dl0W(FTG0f%0kj+2Rf{Velg5sHMio&Rt;^_`wM8o@Qj?VOt9Em7v_7DB~HlCwJ=zNH`>?2yVz$4O4`uXdW<V~@Pg`ENxW5Wxkr-a#)Lm*00l23WVJ!4+XvtRJiJW%PR`nwS%fMZK^CZ}rJkM%#ea5Vll<ZPB&H~O;r#%!N+Od*oI}}RT69R(y_za@vJLWBExOjSVO^Q30MhuH`dlZ<>ZOU__`l-?u^kxZPHO?V)Bv4FqrK~sEtZ>dUDA6j#YBE$VuOF+_UCvz<+;s2zC-`kA|7{!owKpn0e)0CFohJ)JcIJAd{^acN%#6}#0IWKkqRw1<Z?&y^>k!M2^`2`9P<?CUaHPm7DpRO%(;#3w(;xp-KtG(N$IMXt->AoGLms@#6~ed*ztVpGf*r~cwzgu{5pe#U>~c0M8XmFhCSJpgf}d%nsTZ9Y4N02x-~2r_vm)pOe!#*w2gAvUa90TBlxRl64f6V==fbRP~+M-;5V;-wgc%l(yIZ1C(x^c
fkzNw1_rxJEjR(({HLERaP%JtHgI4CVi=s)>$qpH+`{1S9Thoa)TR7Ntsv`84Ao<1;FEfP5usM;J7h{io%Cq>P#wY%Tj2#@XWdIsm-tIy5U6=|Tg*Poaj8}MM?uHgM{xVWgObfTkw3y|5htL8)%9WcSTJf?+&#**j;cps=$>St&ZCD08^X#kg=o|H25aiCkny|_LvW^Ejj9-iS28s?V#9~WOmpA)hfdeAn_MQhp2E{=I~J1eL#i0x6e*c%eN-A^?l+##1d;;C`R)Vtq%i}%=GYA{>YF`30>siQ>h)oGeX}+Hd#BPn30%dtq|DySF^n|pTVhq!(E^stuBjrhVkds6p&t_sPhPb<C?>zv^hBZrect5%r3^8IXi7CT&k+9}ZBd`DIaWlnk3Y&v`Up}&s7S^0=8yrEx<70iw2gAGa3Cv4%L^0=;BwmGX~*1m95J?#FY-bhh`-cf`C82gP9h(Ga0+=TR}QS^Vaz9TrXYH?;YSjhWT$=;9<j)4w8~dN(IA~h4t(rvVan`hd|yV~2*qRYLb`@?FR-a1kgvT8C*X3n))eU-Q>&ez+>h6ZPF(A>z5InPX*%G)XpqlLZxa$IkB28Z^5zsycAk8v$dv7`PLNX}R_4jpivxe&vZc~UtrL>^ZAoFQ-oZaDn>0Z-E6J{B6oz{xtYQf#tq2>^pFsl!^BxRXRfL_S70iHfwOEAA$7a9-^DSHYFK+lG;|I&6b>nW$
4NhwNjikpZLX?8_1UXU9^zNQO$AsnUhZWa%cmp`}YNQC2cE-tpY5+kRhuv)vV%93Gcggso7lhRObIodO@hia8DMO)CXrU<zCt*sT&2iHH<FJ<5iBe@6jT_nzU4t?>RE(bG+;GL4EaVivOOvC}&vrFLC(^oMsgFdqCd2KKUGHV3F?ru)>MEUs4G5H?oL~K$hRyifpm%8IHwx<!tz|$8Hq5)I4qz~iTBM>=24-jHbHwh=iECrPU-nRv@&N@m&oVY000=>wBd3!ay^qLj*FQ-J-iR+$Lov9g`%x=#o6BR$oLv5dsk0%)v+4@e`%jnc(-FuN>?;~UEobt3w>GjIa@y@j+qJJmtX%YFaz!{(Fe23Q@#(Ov!o<avD5K(PT%+Wk>wAfM2-f8ODBK#9Mc@sGDKzR3uApc>M`S`P{TVWacqtZ7l@?hoqvjUX`J$tF)J*}O9H&tCN}I~^T!;1&TuuyATqnNB!_ucQ*UQZB$WylC=8Q8o&|>AEJ9@UTC~&HsxWn?KbC_iZ^n9I$4j<VHmyql*p8u>3!T@fb8Fr0$<yXT7b5HFXD67@i6{W8}MY<=x)(YUpKc_`zi5qO21PgE5i^8&(2<$2!4ETD<v*#=|t(0=IL;WoxtDxMJj4^E%s^SuTWhVxCameJ<3@XyJ=7gB-{-X4q-}hQj3`y-gjNn4o*u)wdQ`A)7bKWT@k8%@_Eu`gRn&m(iP>Gs5rVaxB!O_PN
aYV3*NKAGG>o7Bto1aO}KI3&^29g!n8-`wpJ&RozRv%BODKxz&?Sz#J55Qi_F4e5v*Q+5rsvdCj{ml+Ykuw`Fup3KHd18>h@=ij6BKQ?-hBoUFqh54H0l}YhOXgz2nG?ZllMn&HH5n89#~SptMg0AGpec1vwHz_eR;zw3`>8&9fSSCBoS+QC)On)H<NY>oL4-m9ol)1Z+kOH-iU=^hSyB3FG|}Ge^U&{h@`c9i@vE?t&+^~XdMRDAEI5glA6Kf;tD^KNpAwBMCkHww`KUl?Js#gu1=18=*2NFt_aCPr*BJZB3_qz86g?$g^eb$K6&F`*#sZO@X&YSKvzi{p*mReRhqzASS`IRonUlJWc&OY`V9NqTx(R)Hbt3@(<Fb|fGr`|y%{`Sg93#{vQ-*k%CGfG#;ny5yNx-6CMi>@`Qp(Tpp=O5!dt#uN#v{BD+U;|gtOeEd_JPvyl32>BWjVa)9qjJ$<m@^w(0n@gT_1ORP(fARA|^SW8E@!?Q(8Ld6Z%o3K+|F#n_Qw%B*aVqzmzWl{;TJ8P{9#9L$FKO*(lhVzf#8n8GN>RuOVhuekb3fm5?)2r(>$tz~EB_gHp`A78|iQ3EYZPTHXSUXYg-X%f+VA;V?qOy{;&Az)yL%y)@xDo1E7Ns5k|B(S}JjR3GjO3>9|9e8_s=^yg^XWR`1$HQ-lP(ULuN@<%iQ-aI;R0cJiz*&&ZSPk3FI%97M@sm_}8
JJeH5*pS&RkZqx9(*j5$%H_PxQw9B2L<fu@;hVo<4|QUSAaV=QQYL|0JI=Ch@*Us6-&iUr8rS2p3ds?xoTn}SRyBmm0eK$Jkqy<<8}zQ+ec=ILeK0+i!4XNz{Na<7Thn9+$m?3kwRmQrq7FFgpEcb^Pr(1tMijMYt%-+itfY)>#(W0cPor<--$tq68FkN)h5F*HEZjSH-mM+U?4^GwT*aS`i2qF&-JWkPRw!v=f{TkP?qnj&(vuPUz?-3zjlvf)B%1cx1$ZB5a15A7u1D8hWrxX=;dbVX4^7Y;>TMFt%*xuXGJYu#H5M|jnHOD)th^uQX%_@m#|T?FXcMDua(03%ZLe`A*C3g^Ldg_P?DI&`5TtLSSc=y|!Uim{+!u_Z2bt?C5*g$QMIGLGx)}HKI)}lWXP9r^ivS0n?zLO2bI6@?g0BY*`l(3m87qii<gh*;{%o%PNJ6+1F=oJI%GdO@07DI`21zXBO!9_fyBk8@v;g>n#2{B-U$aQd+P-7lHb<M}eI=3XzMM7ymBtLHj4bll)5-~Wsli2L{OM0+qtoZ#o98-z4_z01cWA;!Jjc|1Q$|HDq$?VsE0X`#{pP-%#L~iUleBE*mp@seMs*%tGsZ;Wc<Q|ANbXTF%lRdL!Q*fzT!+~zFhj_L*bLda+4*rU7y69pWS(wM_Gd{Kaq@-(2J5B^dso(utrrLl^YzSE6#3!s4{6DWqGZL(#HrtQd{UfX
^4sam=zX-Uc2&Cb`X|9uBaFHS8pb;8X)x7Xwyc60s?U1<?L^pNtqy+5dWkPvrbPEN0D2Lrr%~~s${0Nuq+KyfGeiaNEnnm+{+7@$k`LGPyd-B^)xPJ0Xc8h;?Ac9D@1HR-omer=b!OUc00^{TX_m-U%fEy5xV{6-V@L@g3U3G*odCqv+gZGA3qqb>-$PliSzEeY-+oR_$@TjqG@%+q#v98{YmLSR?l_Pn!+PFEK2=Bt<1|{*Tw@BYIK0qoIz?M$DRC-qZJ04YcPMrP+6!oNQe9V|AAJQoYHR-R4<F#gF~x*b?Dh$`n+ITgiF039-kg|X7B=xr><D!~QT$tcM=0Se)&<za;!sQAP%=DQP{gmz2yYSQ6zQAg2_FEm3M=z+%%<{JH=F}GEQp@eWOk)^cR75LhKCH|8<JiL1>v|j|N8eL3J-AAB=A+4Q50+?IcYfswpFSP5)<u{C}lH%GhApxa}3e?Zn@8Js4C9GiOMJ_nf-f%#{rrBpV>;=Po)2V76Y?~MRpyT$Nb^;x}jYZRMsv7zks6EiO4S*3I--mbGgoUSo^jA--=akJ`hgc;?&BBQF3Fz2s`wOL4vNEya7wCRNZU=6$ne`0=VS(^`?XLP`B-TZPBR`GENQG#Kmfn9?|&>>1=aP!AHZ?R9BGTzGt@OvM~k5;eVS`7Y>kbC<9F?PHFWg13L9zf1s61&6tR}2!MKa%xojvA$lXcq$Oo2&NKFW
Gy6O!w^8sRztR;`|LebDoS6FkR0)B?Br1)Us#U&Gf-Rp*f%{3UP<<L&i|QzDOfcTm)wLiMt(k&31lkD};HkoLX_CewvJSl$EYu1??zjRnC#ha7*e$g<HPc1TM{ZCmyXV1xFXh`NNuqKpcWUe%h&A=+={%gYX$5U9fqw98;O(L3b{f(fqwhw6nrptq$2L20`yuvSlUEGb#vb9Wkjz|Wu_LjGuf(NTDNMw0i?sR}(NR!2L04czsB&p<r`r-Yi7O~eOIP?81?mSuc@EUPaeSd4i8!2Q$MIMbkI%5bF{E5Cg?|Xx9E#j|+qT=ZxS-!y#HF;}Zn+>pW>J22uD6P0J%MO7QC}oELO%UQ{c$~z!*I!^(j=cxdtx>N1doSo*e|%;>BZ+msItJ}J4EbZp7c%_<}B>ORent9=TDg~dJl(FHsEbggHV&ePFG&xlg+46p;h0qWyA|R>pXh#UK`bbFDIY1^8p_Gy<aT{Yjz}{F)bLgk6F);C2zNe`JFV3i$B<+Hi?2~bT~5FtgcdLRnuablc1sq$U_BJi;B?N*VbstqzQDv%96d~Yy%j>^ce(}(G#VQVYug1gQ7;SXO|kaf{d_07gMY0K?Jy~y2pgP$@GSe-;t^=6=(oQa;WB?^Kr~@HB`i<m6;~k`CqWO$joc3cpx2REF6>k$`46HI-cz9WGA$*QPaQ4RVzD^nBq~2dm7QfL)7TV9b0iQQ8-5V;ut2^9GqBt
jxet<?i3%pq#gO51oHk!v9TW1%_edPdjtyz7>FlFpU)LD-)8@9t{4JCW-MEs!R~EOkXb{bES+5~M-(C<cQ2pG%jhY(Wv?O;vg^kVP=;%f&5?cT$O6onc)8oLd;&BUNcxrwRat6ea4Egc>uUP=)kDS=aBt&lf}q=ry4yT}xIGuE*0JgyHik4)jI6XEZtTEzWH`>Mw>WJv6%1EF#4AscHdkN1gF~i6ly=CD>E(>s(w);&wTIP!xD1Y(*ho3(O2X#~v4}WL7yf3xgv$ye<dj!)L&zS#3o*=XkU=y?yso4GC7e30TgFvDsxq(N9{$iRMWV7IT0*TCeA>dBP2QIJ9g?@Q_v)yYsDGfFnKlIaL!!0x_~~N9##^x7d#T$u)*0$S;<qQ$xFI7+aK>=>qeA*o!P)<v_*a`>r1*p-9t<lf?`Ysy6FM9w**lrCeKYImfXuTc)?hHi@t>>wjUy$UWvDq9)|73y6~EOL!_PN4{Az5JDsS!Cf8);n>x%RTX7<F&EgM(c>#${S1B!k(PplBiGXxqwDbK+uDRECc{#sD>3~<(#W)OX!O#X+s9_Ons3NV3nb3{}~Ic&e=VBX8)Zo&KMj~5(?65`DhTn1*LOgTe)?jD*Hl6(2^xfO~;GoUijbF6OvA(82o4FYNFH01&3eNv;gPzXHOh!(kmWVw}gA$40f(1Sz_htYL@Ie|giPptzgECO$hEt$L1b-V&$_SFj*OogP`
Afz(yJt$9nh-%%Gy-g%uHPB`0CwMz9aK}(?K+@qPe-}n2Dyu$!N>LMcV5WnXSyaThc*NI#v)%=jm@PDrvJnniY2z>&Xb*7yyXW6Oct39O)RH%Im6UfSR0Kg7V)$d`dXXc=C^F|`T5KkApZqRfXmh8<O5o}xx;R%(;<|{byT{B48M&Q?g388qkEfcnA(*%r-=aDxmb5zr25sPz0i>0VkO5T%t!zC_5Lwc(A7{Db^RVHR%8r{RdRrwPUYo|&v^<R$pT9e(5wCXRB457QYJx&eF1=HRZ;xSNP{r=y;{-ICb-IzY=^HU2Um9Mo$+>PZ&_c`UW)Miwb_BzY|LJ~js}7jpM@4tv>(}Y>#=+z9K1d9{x<*X<3JdF`QG^N#MzKyZJ_BMq=7H=38-XU1p+poKp_UtOe%+_N6^j-22RiJ5B|1y|abs29TLZ)zTZ7wQ<=>z7s3np&Hxd0iPxj20<N8Fh6-u>`cDN2_Fi)ODbVi_GnOx$ZVDmWj{g!aC`~HMnk<xjwN?98ysJRDmuReVbV**5FS7YFG5z(1(p7nu~a$jJ_0@wKbct*xAm;Z2OSX5#NJ@qx6xIP0ai2+%V9gMJYnsGgNDq=k8#A?qrpWg*61IGRAC05MCq0z5IvzhI$$Sm%*>_@v`aha1NFvc<Nxua!CIIm3Vl6IC(H)`7mPL3nmAp`A()s;^?lDTcZp@Nc$!xGw2sX2aT=d(;@4Qhg94{46=
kFS&Qa_Nw4t7*T7dT5iX#@U%3Cga@A5D=7OHw}hUW)$|h#gw`yb6gELciQ`*M%dHIG(&i^;pYlee|p+r7K^jZm$h8rOT?wf!NeLpP&G)x8illc1?L>#5m5Z3O;J%l@E#O5tYg#=J0;SD|HQsa)*U2F|BzNIh}<w{M$ZFG{lj!|$xn#2b6a!9-CoZ-752R2oV1-ApAoRQfKW8K0<A9@lB9M(Kx5qv>k}`GjwIgP;od=~%kVemH~fTP#lBB_PcAo)>^$9{J{$A=qxj@fwzNOBRT`DG#EAe31;~D0c`+nnD-Yi^(9ijIX$LIU*!b|knmz{WnDl^DgDkKt2Xm5{AoVbr{zUiX8SkXw!Lb+EeU980|9(g}>v`^zTh!<9G|JXokh#Dk{ILWW%ZfVK6ez1b!=8=*FXgQZ(v5bGy<g|Y2P?OQ_*Yk;2=na!{d24665cBBxn!;57=)>rDODRT_kMjcp$YZ43x|n_?xUc3U!PW3QbPAWuH8xd>mJqy{Xr0c)lFMn+dcv8TQ48s!7^TUBuM<b1Kmj|VLQOOyqCR3MwlCX?Z;U>eOopLlrB-sl4<rgy^1bC1%?xE|D27R6_HgEr#J^ov^N&lq%;Z^J*_<u$kB1bW7v4@S}DVy6&xrrounlsZ2n^iq#6V_J69X39QJ5r*u(lC-t(x}SYa$i&q+2j3CfDm77Oc-@N^&5iQ!5X(Vmr@8v7~yJM`6JF2{5zSoov$
h@FN)b^50dORLK#&C3voFig~eo(RH5<8D&}lOFro{5FZV@+A8e#3AVs{RFt6i=Ut3`sD<*j^lppgAKocV|nd_Q=_n#xix~IvInzF=qU7&72*BCRu(|jBjMYj9Lr~Ah-r+d2z|V#YeveJ)06U3=Z)lqTlW+A0VxwEcqKatCgQm+R3i;RE@zmtSkLN`L;CdSu9B1T<99-o<@Yk@X+N9^`&jSRrz?@7`V^n}Cv6U5{LX1DE43OH&IY%b@`Kn4+g3RO$+gTd#Ko+%VV!@RwzR%V!=DQSnXtm_w>dZl!VRo?*J4zX=xbY(%mjl^@vhe8kLUo)xV+33K_4kqY{mfar|-xY5-hv#oaOa;Z7+y_Anwhh(IL1H+<m4kD6Z}dH*P;Iij=h2Q+O#}jpe9z7ML7>j4P2X2H-QCvJf@NH~2^3DMFye*L*ll)5cvEJ|fY2kdP2`Uz%gKa|-HdE6dSQK0ZHf@ZDPss6)B}83$yndYiyZm8Z{Vi30F;Yz~w1^QJPnb=_fsmj7n5dGicC|D0nW4uJ2D=M@8pMx3e<(#;{`e;dcowL5${Ew=_oDBNpqA&5y`!1A_I4lFS#De(K@Lx%S5lM*`5$f!AOSvdr!S6?{+JOYr8YY3SQlc4^LK|7B^^mQg#NNg!3i<8LJk*nz!%)jbdNc#=a9wNQ9><iW16UKN?TP_-B<ByD1nvx8P-z^xhGJNbY29VqotfmxtL!o=A?Pb%v
iu}F;pPAo2Cppnc$6Ip!&-S5IY-}3)zIIu`QjyYhb@S`#?^Kikr=<8Q>@!|9)(Xb@UpV-}jtEUS3GL1Y(;e=FV~oAaV#Pe*DMKB`a0@xio@W2E&3>mnVMyOE;$74N!jLWXJ=ql%GT!O{Dj5!w%yUc~6$Hm(LnuO%-YEdJ@h<Q`RL|V1*YRn{bq5}1!gs+{4V8h7=Q@{dXnckdYwb;?KVGUg>O}ER`6x$c-M_9vQspS&32<FFIP?O|ZA+Ru)iotHniSO?5mG}?u9I!W3k#Y{lQT~B5~Q3uU)AYHTL2}DBrBnR8*|3z>Coc)^o^ppZ;AuW@KONwmY#glPaYX8q98%Ha*9)(F4y>yc#7dSXIpZ;y*vM@O3ZDe)1zY7&E_3rXBm2mV(0refl;(5GDs?uwjRT+V5QQ(Jb2tow)p!tE7YD#IIgACpyQoG_bPXhcvrMEb6bM1M-o%egf$BbGI`^U*$Wsaz;3oJYbf6?(Tj12V^91&LXgr4hq*bo)k0s4yK3?BhY}>rS*V)!ssOnRWD=xy=5$%X{3;kaev2}GK%xBkOJz1%!}|oCE$s=y)O%-LwR~wDT!0imEs^n;833w+sh}xDwGdJe?lxR@JH|{%v`}=tqOoUBXsF%RtG89*P-cS%*688nx~do4r}nvAO;}cStB@d60CHjfLYOh2jx9`1y*+F;iaKwZAr{gjy4_#qcK%C>ekF1Y5beKIiF6dXg<$gl
&LoPe)lmynK6_(UA}QGPaQ?xLjeWH>Dt}Z_?j}s9SK{e|SOBC(^#_r>JIL63WC!X9<nUUlNQd_c`Gd00Os2knG3ySOiyYz7p}<t+*R6gm%HVQ9g)JH)M%Arb<%CNeQCRf>?z_BB-lP*RTo(77jkrRF`xCpHlTSlO88@!6=_oXn43$Z(F;Tob_+ANv0Ahw(0_jjxR<=Pa`}IsRVapek0TJ^B9pOe@m(ph)n*p<#zWHBLF4iJP+}~jJo$gK??pFxNLoho6hQ(y-rV>|`7^Tfer^}orkS?1FVg9${MT;`Hul=n@1}q&(uWP-gQCZB)pBZ-GRW!!MoH>2@Whk1J;Hk3t6?S1P2pz0H(qQnJ4LyV|{;D~&S?dTRd(WG#wpAht#{)0@Cr4~bS^gssI;u#XuM#K#P<(>G+aov2$cQO`K#gd|aG%IJ@dwte6Ww?isCU%ocMuap(mIlI{&0qV&(%Nu<<)v=&OaD(72K2OgYN{}Gh7J9m=qO8u1#<eJEfacQVx&rsNq7Twuyq4@wxN}8M4dOMqQR6M77`5`F|LLzp%<0=VZd#x?$*uBDFLG;0^zU;M^2mZpujr7J#lpLNJ!fX|rbb^3Vx~e&0vE)-QP^J!)VrwNF&Ye#F%d-h=6*#=Ubafa4#rYx~D)%KNUyYO_fv)tjmwE2uAY#r^JB%k8IQs^Pn%eoi@xvTc^w$~#9upN})xphD-R-U%J#>!L-4(9>E1
#RIlc?*m%90}Zpa9-{`%W%FUi-O#&$j3cHV`95wr(uGirqzLHcY?~{Xw9?`^?i#B+_HiRVf`#rXZNahcs&iUiYf8H{6eh%<pNb#crJ)OuOClSlzoAmNQg-lzvbbejU^w8T%W?z++slAvEdxV7Op5f%M(cO5Tq|C~?eapjdK=<RRVma-B@<%V(3{Y0fY1s$<$pmZk(xoE?GtY53r0@j4`X|nZ$1=2+H!rp52lD8FEJ}}7vLS!L^F{g<U6%pLjDvsg?5H<tyYRuX}K*A*QW|K=@cij4vo?&*W;sc--79Io?R{H`<xxLFtp0|*?!x&rWAQq7SiOtnJ<{G6h5pcxpluD0PRLY!_-Pvgm<!r!v2nwHgMu4oICxNylra$NhBuncMD5AcBVWhq1o7Yo!=x;F!1}M=vYy0lXi(+*adr*lqVPPT<mseNs>&P>kyz~_tW82!~sS!$o4rVhK}?q!rk~gzMbE};3<~JH?1D+c)<eaDeSfwctjY~jlF9ELh<}Iu#oJHlR?BRW=M&qsx<LY_1OlA^!M;s4Wf((cUb6V%~D-+0BI&<Fdd^&4x^1qJP#>9&}up=gU}xDAgRPxK=nrhk+-|DT^^En8f&i<VBMK;hhXKWjI_=9wlI+7<4i7(-rRa{)ur+KF_f*dW{<vHxzI!qb)!vhm95`iJ{J}H>*j0s=%%JssoS&dX=EWYvM@(*6i^f;WxH>ivJQlC|6BFNZAh4r
e6bs7%F23hiZ+|3IclxG$oESF{)y<7EMogaY>d-IjCnq`*l&Mq5r!;$L!j1!LAXGPxBe^#^>~N`_k+E+?L<K$$2vbQ=#aP5YcTuz<4v>4pTGOA6KAuFJjPVirh^Pm=N#@r<)(SW`}O_Yl^xk7<%FF3M5z|SvT7eS3tX((5cx=-dtTrhcD#nj>C;nc!YRsn%715%hm$_R0;+V^feSTJ+W<|WBIm;}4g3j@c9N4P|L}D>9Q}<4J$nX-=zJ>s<QFH@b`fPfvN=ck|Db76?K13?2@-AMn_!eWGX>>8Xj_N{1x&RUl36!Tyfn$^a})6A)s$WXmR>s4R7hM;aL2uYAP~O?mr#;sG_ri?gQYg)N4uroM~U(}!<ZZ&5jSb`<bBi-lzYbWp=>QV`^B7ir9&iQzRxN?u{NjRPcA#)83VsP--|R^>D3Y(j^COFIT!xBTQD9PM$tRXy%0Mb5k@#~pAH~y#a~tq?HY6fY;wL=4&Fr(0whHRqoep0!wI#v2o6TE$Ng>D@3{5dp1jij7}IxzdJ{gK`ZS(Cu|e>+)G$U}$M|zSXfOeG%~dS$fOh{Jj-UPVXw$gM#7l4wjhB0@;{zj8HLb#7ZHB;?+9nM$nf^Fa(i@zOXR%&Y1)1jqa)Bft5*b&|%a>21R9)*9EL=x7di34zgXT8S&LclgdeH;9at0A6PEU&34-I@~u}#ct;-MaG-Cv<_s+iu~VeV6HC#O0Zd_0t-
brF&G>C_(?@`+U&Y)RXD#N4Vs#aDSmoS}uAUw8Nw%|xO<Vx+%ASe_N-GD67s5Qrbe4wtHJVoQ=V?L|h2VX<$4io)czic-kmnPjDGU4s`dvtblc7?oT_%`xi%03ed9#9D%S&n1V8ONtZJwA;jke9gI~RBPKhB<D-S6&_ET5OT}Nyq|8^TFKe6pFbJG^{`3=MiCGimW-4Prw(RJ<9WI(-arajK%n#!%<mB6SWF3aEevHf$`#IoTk9I{fywt!q2Qa3FUU<mi+b7x9|3Pz)Geq0Y$g_i1nIVIAMWF`k8=97kH_Tct>qLdN0Dy@npFu2&W31r%gj%*m*=gKBWN-BXpE;ca;AmMYHsOQ7!?~r0hF2)QH>_8Fm#q^1_Yibg}PyqW*z?-&pV}c5k$>BwZ${wzUgm5nA?ru^zsG&ZmWMZiSJcu=^aN<R1x|ym8(VsV=M_G?&8eMBu6Nwz73JyO%%)p+pm0UtRP&tI3JGG?si?|rVp<D{7Dmks=wJ!`oAB>C})iMiHdGiY$<$p|DwL;5PjAVBbou)&kny`ad2^rU^5lJ_eZr1n57*g&3{C<+Pz>ZMg?)sYfF9s>gGF0Z-O6G($^<qdGgDPl?vlO9%pPOQ7>O6J*k($B&+bcAHo&jev2tu&GcnN{4g{sQh!6D7ZJ5i{gK$;baHEk3I01L!5*iNhlce1l0}2?HX=mSMW<n`=^#{dc@w&=bKC0e5MhK^)ab$E
XrNEFn3oc%u0Ql^N&u@;N);Cj%tmg=8lr#g4*Z1<Zl1HAUOYe4y-kLP4>j6V^qEN<JFgIOHlAwS<zk2<s(08*w;#a|ozVg(queXBDxTQ8N3-qBCC?=Ib_`8U_Z`cFW9BJ2$)`QFBGj7=N_L~Y#io?jOd@r$3|5gB<6_QLR`POdcyq9?oBe7{m~I{>TrKthrkT4l&TrU=xuw3m)v^0s><PzrJigA>m<Hzwr71um@z~V%^Z?6=Z0_V-mCkJfr!AtPo4Ej(BhsXAj^K&yoKl=)Vo4M@xk;ZV@Ga%Z?VCi}rPcBB*Ns8{LtN~hO=d<afg|<~E_3?M5qq(^M@O8BKfpWQL%y$~J!7I;11&-r+}DkGp@9XzD=T<vX^0%wSbzk5zV(4ak{&=;A3O+!jJ5%$A1VPgQMy7CWTC~~!8vqHKo}ez9vBi$V!i*Y3R*8)`jjKowMB41GrD?WSL2HLWlk`ps&I=8SyM>Lf25j9y<GncWj3k6e9R=*npi{TgzEHYN?122+9Cn$ty$wQ%h@<^i*WBABXkT|?lc*O%CagKtVHtn&W@gi26G8!Fn0O5!8X~}IqLl$rA6HF8|qTZ3+nh}7c1M9Lp@p2XmILC625tJWz8bwB+$4f#S*6!Wd*GM#n}nTG&hHI*=|g_!mVSwHsczT_FMJXXL`H*>ufiPrxY)uIhab_k4nc$(;5-Pc%{~Ao%g*w#d7EdKe6Z|-6bm4Ki?~i
Fv(w+4Am0<?~3*e)~ji?Gmx&o_BR4)T`Zy(T*0W%@<sBWmPT=l{%(^%DTP!pP&wwjxcn5>N3E4bhMwk`m>f4r;BU*1TLlX+eE4W`3e*D*1_W&+<sKW4_{RI|9Ai8s4}phU<kxX9Pp7u#Xv;Tx@Sk8RRbCq$_%C~mn5&Uw+OUpk!P5EAft%0vgJZ=>OBy7u49$Y16FUN{Ea)<u^Ob?(1lF-H{6&LKdW-##*TyT<l?0E=eDA2wR*iw)n*=Fbib;uFSgUl7OGb5w>-Vg6FCGgXt|a2N7R^*Y@{<uQlR?>^zj{BUQ(<1HUzb+LQkA_r7tzhBT@li``M&+;TsuE!-&%s__djD?(9)wk?nNyTRb98Skh~ZcdTg=R*ZKmvK-NxUUfrpvbi}7QPLcyharwd9mhV<}YN@Oz(*~^`k=?MET!S^D8;~XgS`RIS4*3@<yV!SI)>*^Q)yc?st815w^lelt5`dLy-eZ#)Bp;f}HF1i+UI{OHl7J3woXhBCizQQo)Y#ZiK^OnS@(&HjBDN@yXJ4H^Z|*{V^rNPb6jy>DS%kD;#wGM@4O!<h#sMtGX=<RG(SnE?pq4IW>`)%ooif5!*wPl?ugTn~nB|Inlo~^jjR#feVh-}}AwgrCE@{!@X}mk`NwJs^gb-s#_n;F7JnBJ4$KqL7w89QI_|<B`&G>gWbijwhQH+r;NjD^!ISS%hFsp4OM9SgmGSB;G3y|YlpsYDb
tb8(cvNaqMSuq3V%#u}u$KUA?b1%&5=SmlEXF|Hd4WDI7KUbZa%}on-`qVctZCgd#rQs{LSQL!a^BVBu86S}G{odobWgn}8%Am}5NqETn2g;kI*cRrMpUa9!sNP?<y<@~-xu)b$cf8zsnPb~W2t^BhqvEA3SJk1L@?7_Gspm*rs#bzWQK+*3^m_8|dGGtU&HD}Hb3ClvKn}vMLyVB}P$M9{2&`jmn&yF)2>;-ZT5%Dr56ce=OJ*ZX({%vH<DDZ(Y_mQgb3T$flMt$Aa2lelJkaNUs|<a#kBC&p*Q4H@z%jJRDqs}I*z8Y@JlCH$WB&6|%mN%;+MhY@Ns}I$Bs{0U-N4nn*`qHl_^?c0&1`k{7B}qQ!3^G&ort+yc1K<unk)k9eJI8<MHS)lQ)voI(trVV%m`LA*FNR$PM#EYWak>BO5TsRGb*<6{UB2^C&&pYLt)c(7*`Y@cTA2%VWI`?ei!GXo!P#`=!c5^4HA9FCpx4dqi5Pv%L3O7Z>7$nFS;Qbn}uqn3InV{><7N4O9uH>6$)|+ZgmgH)kgpvATiM;rN?x1b6C9GX*^}WQYlgLBT!{mymF$S>P$jHqwC)nZZS~{jPNH8Tf>qlphD1jpr}J<uQv}EUONQwSQp)rFp;toWI!DVd6Bf^$hnHXM0E1sDAA%0nIL@5p&a>8UXVwW+sWoN?DLn_cCmBF8$UA==&TS+{O`)|R*K2qphzB9+6-^I
A>|~D-Du<HQ}C9_Fnm+e-(6nTn$PI{l6q*Sc__7cy)F}xXBb1@%4gN@;nS}n2!pza0aZ(THxZKcX89fR(NgG%B(0<WMX0GZY~*b6S4dVmET*V8IDoEtGLc$!9_p^;68(X!rXq2m>-!IgHHW8Is07n|6`ggu`F#=b*dkK}W?o*HY}FP7hHh{}4@VUuj%kD0fQeJWBDra1Peh`e4OdK^evmX6z#$o>-7H{RSc@ndEnregc)+hjpQ*@cPwkeC#7lmdk<$UqAe$yUi1O+lM32MCkJd~OSlPbOe&J-TGfc;jV!vVHGu0&HBF^L$`ibGksUExYCFI@*G8m-GYf;H#Bua<web0EGP}+^TlR3PHb?~w%x6{D>aBb1tsMH+cIc;<0Ql#J?&~w*OsD9w&){&z%0;!)Q!+C%F_UmJ?-r93`B19hK`_n4y4<=d!A{Y3O_WP=wapEMSj1iXhn5YhROfd8Q2U$UqtbWNQ8W)tC+B(YLs-SEZD!B9h&B|rw8(!kM1dx+zA$|)bX*+$m;h9)m{LvLM@rra6Te|1*$*iUY=YZ#P7)=~el4Phjm<-?sRItI+V`~#Xi~uQ8j)k1hfG&W1+Hj1TzA|bN!&g6Y7XdP)Z0=&hrS(k4^$Kib(WyrL06GD&_e!rxdt&>!T_W~%cB)9qwl-O{dDt6ZCqRp$g4_^COUGu-P;VkuukiH4x;+SOr3FP291N=k#oh86&&kkH(tvqs
YSXFFZNqst;DlKuEgD>Ae-?u_&k5-@@yzz&tF`b1!%g+#Koz12YnA*Tp^t>v`iR7^5_fe1(?QvHc{J7ne!)pE3{y%7RFdR=W(XD|S7KD+w>t0iTWTQR<i-8s2M|D8scyjTgEr?|AFx%AJfx#KCxTj*ez3g9J<cW-S4%(AB=M``X%7ZUh|)d90O4CGE*n3=FpUXPT)0ZdcEl?zb8EQ<<?UvNLw1maZ$Jg*>V$|Uwh6vEMWG(pBkmgS@?UY7I!9v%k9&+L%@42BxkntG(Mag$DBfI}enSQEgL<DDj*`8t);;gfYzn<&7c$?o@n2zKsul^=Q6nmOfg7Z)%bTw-!)NH7#z+O13N16G<M=LC3n-g8!>yK$`56>>GI&y@ZV?74ITe=d^lYfCkv}DQajB}UbV=&PuJm_(-R0cgztae&rY5V;P{~&<5eCpK$C#4Scj8jIcv<xw4o1`OJA66BTQQHH(eUBkBMMoBNG1N1Rk2vVX#XEhr-X0C3-)7RQ@Gs1wFhA6V-R-3IH!>WL9Hc6^wcCQ^)lSHhT^0BS>s-=^WY4SUstD;iV9e6>_8#5w~j&peG&R&*+=)vCo#SoEIQv=`jx|je)x3!i%cqCJPK@)s>MYA5fQm~awR;n=6Tye$p&l8jYTk&-kk`XVd_eB_szF}&Wd$~Yl-+Yw)#PaW9N2+IM5$JN`=*Zcr&q2;v3;l-MHHmZ|gtIr@lmv+OLRJ&Jn8h
)X<QoVlt<#+yWY{Q(uvdKmqPz?w07%eFbbX#N4ppbc8QP(Ud#5mWu}GDnfB11n{n50Bz;V+1bqSd*oo0+PU|4!nGj}C0rA>!YQ6JF%6hfZ$AkMubQeWjQkq?3CB5Ffj-rw9%Az^$=U8pT9r1t4$W50s8UZ-zqv;O&kD^a5M*A|<n`ToTh1oDZKm3`pUp{f3w7=qHMHVge=CY|g^xf-^7i(FT9MG?rTptMhli=QQKv}jQOfXFMHq3UeW(e52l(6iB28|->~Db&2Ah_zhn&5j3YJGgRZU^)VtW~c6B3(3WpR1Y8A$Y7O#iTTD#u)uuT6286N@MgU?U%5rZhy*A0j9_p91TmelhN+Bgo)mqV7?JcxQ+|9XrE8v=NG)E!^F5u29X!)<y*GuANeiYAMvzCxz;pqp5@YBit%Cw8u_)(cG+p6Ng-3OC+J|wlUZl+%gnQEa+7Mr^OVfuW3(?ds##OCVWVCmp;c3a9;V0BB>0<yC}$~;PTfN3ZOhZPn^>-3Kxx*NvFm7Z~e<XB}gU^(hjl|<<}*gAwzoMWPCH@l@r2+`u7mofu%ivNtr~Oq%pD@{wZ62AMQzvWE4I%I%2D$|2cerS<lnEiJ}eg0fC16;Ok{x3n}L@-nDMkI@hR^iTfi)Z<I;VU%TK-V8WckUZQvh3GhmBkdI`pX(m7J&na8NSwFkA7|OW;M5wPP`GpFS&J2$AZuSbG@mmS0fl9m0PyYcx
B7g%s_=8f}aFd_|8AB<&`MD6btwS83^TUx!0A_8tSU6CZI*`vqHyV%TEE6##Zw7im2jP`rL)*%<wxFxbOE-B;YnVxLwJPxlIu^+{)uFAdI2_B1Mh$Q*T;ve9S%Le<?gDf;Nl@Ld@Q+a|`!?6Z4{4zkc4pT(qD&UMYbLz^{N6fK;Y&BX@yCY8XZms1bK9=rLmEs6^4XBZLNqLAT`gPycaYpmZyC=C7-A7dreWr^xhe0DmGFm=*dKDH9I&g$kGzXo=6G4zjt&PBk)VZ(ybu5dxN|#syVn5p1foc`%$#F6QT#w_h?}Hckx9uiE+dQZjPa~VjP*Vpr2KVa^@AQ)A9K^(?s>}k*r1ITtGdNVGG^gNdG&^e`1ihl<|*_JNYNd@O~^|wpcEENoSRr?BQ%Mcv`J&bL>iI?x?d=pS0es6AHC?KH4DMVr>}^Ly&#{iue0>j5PbhKi71gIW1S9}Q>f7COo5DDc_UcA=8tC&^2XlIO#&tW+~%@*W}5F5Rmu07E&4Y<iU&9tj#p|jXbEw<DDlT=m8}MT1&alZJhnWYQPr~BbAA-0xRGD{?-~7oM>X9VnhHk$SQLZ_?5>CcqSks(76Xd1eQ_!Uu~+77*w_2>h^ex3LjVe>j3)Pd8jZArF{%+-@vD8IYGVay2leShdrWH)GFE7lE1PRdBPvUZK0(Nm>2>oKX7Fn5lC*PAgg^JW15~kLR;&zh+`Z8YK=;udpjSx|
Qn)axRqj7v&#~C=s`NgwgOR%cWQY*uKRGFh`@!$e*-t<iToIb>mUzQ)_~w#J1#7!982?rgP8lksWYq8h)aL8RXy#AzeRUANh^xq^CoCS`D^DH&h(8dDAT$MB#WE%QUgyxR&#dNFkk9K1%L&O|4XNe9$(|EiCxy3_vN5RVHn}=P=08Nw4sR@5D71xSwjt`lxi4v=<_EHPz7{7|eACn2Abb<cr|be^%aZA|eU$eKkRxuB@HG0)rl5psnBu}JL+II$xb3X@6qYNKWUxvC*I$c>S!-dAlUbWTV2{wfP;}rFTGG#gC>^RaN?w=uA2`C@*_a}~Tpfbi5Y+nC0mF)J2UL8|nv`H>MTvxMrTKnM+LjtC*nQdhV{5{;m`DaGyiyMehBB2}>1p0+jDQuTWhgs(Wp)0RC;PUBQRZPHCtR#tSvlic*0WoO)!^Y$^JPAeYI6=Bh`F!{Oa&{w0AmuvfQI|?BK=$dJ_Tz%iX0@vFjIdU>01oiPbOPaXssgwf$g_}{C1^!I1A#ou(@=cKfNQ6e{AL^9XS^NrtDFyKy{E57bjv@m?uQ=9B2}4dR8t7Le6)j-Wi0kA6!PiQ+;#w{>X9M3|C;PPM+uwdPuw3@5GMJf;j7DI9R;JIco=hLI-^=H#gqA3U+iThmZ(n5CVkkfygY)(T%z$FQAyeJMAzZm$H9C(Y5r6lk)Bw+|2)>opa)u(v6ilwI9HJEQ~>xefhK63`34j
t|igz0^faFYggKt=DABn>g}s$<j{;^8T9yu(eM}S{QsUFDo%!HEM~(ZBy{E3_{P9sGG?mG$p=;T0wWPyXL7D)4VQ#@R|^B)L1n1zB-J5NgaZZOzNwgiz*1Cg1>Vo{Q5wfd=4rd3EzzVD_zh3tLNDbHTf`BgQiM;Qlxs#HAe;Z#D{LRzd{(*Ai(hbv#7DW>Pa^JNs1$orisU*&bzw*oNI1d`#@%W~>SoBRy*dm_Soj%Kg9#?;d}SW4f_j+7l9~pe<<e{KGd^=a$VQ*6;Lxa<MIF}_DA|p`q`+lY*KLO_Ef*E=?-f(;>y@yvd?997=5Z?2aCER<5(?W1S$G^+2tC=z9(v!7Imh23f$v7Gijhrz`af`bZGV2(E=w{8`+?le)d<!}CGHxVUzf`)NQyb<fbROU^153)LxS&khd<%em<U2ZvOT7FC{9`luvsi<E?jmTjmBCPqF76UNjBqoM7@0W%bs0<$tL!;C3Gq1bEOZpL}M3%U`j)SguWhW!{XfP`t3sW9{iZ(IS)z)?+4!8^NT|LD~F;cmyjnr=bsLUL|71`9tv?bP*vM~Myeu_%Lft=1a`b#9q5tIsEyO@Pmq&ATl(ts7UHY`<*V2#={)Q%^(1q0Y7_e%Sd%EG>IS;oWi~JBihdN3VsK#yGp<!O<d?xl`Ny0DL}J~!a+`L@T6{}u@qNv;gQ&l@Q<Fl2zE$3ku;&j2fS^Scn82Ag2aVKj+rCCR
N+<NEW9;9Jd(k2)1K6{99*K>}6kI29Wiq_>3PdR?Um@36Cq#4MD5}L{@@!4R#AP#|UR7%2;H=)N({IrL185hH{^v5DuWRms!+8Tv8{u<!9;E8Eij*aPEyT+n&@Lij&Bb-z{MO0sBKuR~fgMnMLO#f*qRX0#o*4$ZcHB%wQ@*bqE+CmPJM4Sxzd+2)2VF#H5va@ghTJlqCZuVE6hA6Ep57*QW3Cb$EYES*#I&2%tVX7&D)`XUO~ogTI~jctOh;tF$|5Wzk@2*ou1{zp<&j~@Cfe|iOZUWyzdlezjF3{?Nr2sGB3Mq&zfF6_8WW?;r+`*P+h+UzPz29#RjO1w|F6-@CV_6d79CXf@AMKvA~d0DP)c7~mK}jJSmZ(XH53JPZ%Lx&b3@66l4@p&ps+5KRuOns+YeRMyoIAJficD;XK2cQX;|`=eH(>0cc2PtbC`P)0U4Jl2o4vF0nsbydCFunBzb7OW^Pa~y8;XIdB@eiEUh8w@}vqU*@Cee6OATF9!~p9-&H%n76!0eRH-70S;sc{*yOvu2glf9G#S|Y^{cYOx3=L*Ik42!PFj<$qrKr(ObC;7g}UKiohO!Vz>E7Ub1A3B`U#!#I|_iJh!Z5gl-<dJAo?l?JM!QN5{sGA;lmipFfD%GcBFmD)M`h$xD8`&tC<&*GGp!~Qfo0(*l)h%%-|x;i>@Rz`wzghJgGj=rJklnVGHnsI-V75F*PR7PO;<2
@@5YYz)KC4+Q?%dS==9Ih|qfq5_5D>(1I28r1-~kP}yN1Tp5qehC_Y$8QrM~4ctaa2tYB^S|8{`WKkn_5z9|D?<<fM>_zfn?M*YDKCZ2Xac^`R$mO{ea(YCyLUKlqFP{&>@Xa_9W)e#wwAa#26$D^b?Ub{?l=+9wipPi73s8%1l>`~gX&$C#z~4TDiQ+`RV9c$EIty(W?s0J#&TNjSmp2g%$1-8qnMuXiX;~YL0qz}r3}|0ouTO|^C#P&O3T=nHOk~}@IZ)slV?&x=|7<-h|0H}3JhsNOI*`4LW;?@KJEy)~3(W^3d8N_o&jdOOMLg`~9_9;Cp%6bru9MhOe(t!(ovJDyuBl74heU33jCMzdo*eb}md~JdO7A#*40*c>q#1q<5SFdHU+iIq=>KBFrcOJp6CoqE=R7l{)A;Aau$_cz@Jj^Xogq{(vhTA-u5mC3#FA%oGiK-R{PRt1Yjvmjim*<w<%ML)sr#D#E=zKshE=yiGm9e-mK$w<W)MjN>bxLc6sppOo#K9k6yjOTFo96%W^MQ0#mXC{Qc0Id;n!ho`m#FNHCC0W<~6C~`r|i^isOk!(=*y0rzI?N02%)XoSzk}Ie0kULEsc${REfaU@cq*CR2e-GF%fX^?nz^ejt0zO9rdJHPW^Mo`*fIHI_DD%4M=MEn)H%II%k^v@^7@68uq+K;PaT=2N>)IT6RG1j0FUmxGa`bI0^uE?w=ETAGUi
%-WNeN0X(4+M-&rPD#cU+DI_s-=4r<tR$nNKiFLKKnP{gB(ZT-!Z+?4q?O&c;w30-6C^L;ebEbKyVCE;H+&Wnbj)B0vc4mdHA8hjmb_6D;3W0c9$dLOq0!QH6CmNE=_DiH59v=GL!By8=2<9HxK2+Q;<}+Yi{&I*cre1KHks9HQ}Gzi1YhHIv23CJ^BGkR<#qJ*rnSy~uNIm>^?K`k!ALkpT026=nzxFY%xW=zr4A?Do&gM%{vZkX*6jW>zjlg)UCU|C?*7<`kTd^HYUk+;GLAJKfE0Soexf6>TNWsamTJE`pd!d>jVfL5sICLi&V7&=wm(-eY^rQYU4yqd{L$TuhC<%+u~38ai<0N1$jDh6gjq-%uO{zos>h8aB4!qABq4cN#O_|12KV<&HL?hS2dYoW0!E|ZNa0E&`TxmWstv^NFBSjGnrS03`Sm@V2iif`=SkNQv#(_{UyN6YWZ#9=aFJU=auCeU$Y&y_dp79BVM|$EuzXr0NO*dRL^bc$FIR&)M#^aeN8^JF{3Ac2HJI@3mh6l?e@Em_D#Fo0ty)JI_gVA3Bk3vskROf&mJ4t9vK6eVUx*Xb?nP!qDcJRjH9~E6H@f#hD13@$gPp{UxTF#LdbDP3v)ubL;N`+z#x$pi_=gN$xCgQ-!S;Zl3kwfiGS6#Kl$txS^U>LOomr0<0ZoxA4rVRtmo>I*UZKfzD<>tt+~6}xBMv;Lq%syVmWh(l
K#+^v-);Wjp|cYc{8?q@>OyJF%+T%7G{9mw>#M;ldz<P{4BlkYBzcWZKkg-jw91tM0{c3+bm(^LWw-?y9-aP}Y;)+CbX#&VHrDGEIs-OYFboB+q-+z6pn2^luB>?YGvR@>ntryhR^MCepBx?rkbNW@@X8BJp8LDmmy`9}B9YWQPak20bx}7&mYOI6d0wt|l`JkEi_~2Vy04*1WZxd1{3r$nfIUi|+7p0IkNh-E5C?V+>@f%()+JgLis<1ZKcN`I8Ca{!K->pJK43iCex!$F^-#+Y1~veK2B=>a60uTDS9few{@o^8y#boO2NCXQX8$PZs?gu*@^6jlS*5ErLRU8yIaE;ar{tg`J-51SkwYoSy1z1`Ol}AE$`LbT#{(EtsfgVjVn2YH8vwt1V$<I2AylEYh8N2@W4|n!0x5@k#ynVwE9T4pG-SAjU!}68VujWLLn!g=abA=S9w<_o-_l;9){RSsvDK{|ByDwnW{_|Yq20ld$r=cYy8*csY|n@f%7gARP0;5)>De(pI{kXf>(|zDFw)gODj3!8X-B0qMtO`;R@eYYS^jDP5|Kckbz6lBr&`Cux~O~1!gq>;0L-6D3B-Gwyg@v?Beo(@Ehpi=kwDPQ0S#Z&l;)p9U(I`XKyUl*EKP4_PuRh*X`t`lR`|J&$jQo&;hcu59|(PRFHa{=v2&iZsEnYE8dsb_{QIfx8$N~?1%(z6DOVi*;9c}v{(-eK
T0uU5Zh(Ze=m;YJ<X7|kr!YqhvzYSGtTQ56XkrRfwESGZ8VqX*gl(>~EGCq-z;RMQtU(LbF-SHZ6-1eGm#YIs!4qQ*@nUXExQ`q%t2EaJdAUXRK~+Dy80c?kmQv%<NB_~a85R9WI})2<4k7L79%upi{FaSsfn<OP8oOIs-TZ1;KeenJ*#X0CqAn9y*QaaugVDcP11#6rI{Dh^Bu6!nWrx@Y`@-hX@!-_KOhx`$<g39fi^;5`>}<Js-ZX^VKZ$oN!27;T>9XO$QQBE3i>bNK@hBYuh2+S97US~E<HHG1=%^(aQ^~d!+gF%LIC-67l`uT7t9{s9$7LO&>{kBVtWnRs<v^@9z3B2T1MdYIFrJf$mOr>sWJ9zW<(n0UX!$E{RG>}39kj>|!LcUok8rLKTd43Fnfj6$C1UbUkSp}PF)e`9=k@oFkOUF2l$>-c5j9rE)`K*gox}iokPyF7kA=r3ee}XTF2M^MXYJ#fYe+#kIlrJaJrqQcZ3X_Z$1T}^*M6s+_54T$j+F@G8c55WaR6`B^GV>Zl5vmF74oOxI0(Ci%<l^;G9=F2R7-dmEq=IWt_@e3@N7EG>gbpge_GixJg6wNv`MlaZdXde!&_oLD7xTOjC~b4yE?SeY#I6*S1Z`{vChX(d3g}|w8^i}IPm|RwD5m9q}=}Xx3_nj>5SuQQK=A8Q}AWTO)OG;xv9FDIV?&v6MohcCP821iZh_YoaK-b
JTa+ndfz5unM<twG6CZb1yu=C>TS?)Q+us48Bx<z-FtErZw+LvB?;qICA98g&<g_id{u#ups==MkRDx%4P1Ie5Pn$eKs7<4!D+Cp9Pk9Fr1$ypeg+5B{vDk293VB2WY`fL*ZbO}3aMbFf$o!U?YYcdOj+)!JB}mHV`XN<UTne+jQ9zEXDsvH0-LduX+xmY%cBJW1EN_FgK{qe>j8o&*5<JFS6p)?o=XKl`&O+PN64ujQ~X499FCH(fD8$!B3}!UjOTuc5H%f~LpJSo<|FiyiH>V~HUl)isy>qp;VTl)$_W!EABevmLDbnPT|efPs$Bv!hU4KGrA?LjEelGkat_rjcWYa&8ljUqx%M$SX()V$s8WI4+U{Y><=dv`v0X_`+G!Qcj^@nF3(F?8S+a>n0)x=7p`n1<$=P{LTBNEQtT*}Mo#7JnD5J+D1|RbyYrzw+$Jc_pf`?ih)*#8Q{PC2J=+-M&7(toPe0-U{>L0pN5Daw|T!a~+4V3`1AT1OKjgonK*Wr0o*uRMvJda>?)bmCw(B9KrI<QCzRrXV(ht<K)CK)i#;hQi^nI|Udnk&6<k;vUS#~1<ep*Ztu`4`pR3eF_uW;|R9bGdR`SU70<)jdwYZfAHTq*~Lcb0SDY6x*!IV2nCOuru4P6W*CNK>{d27nm4?fnVLmtQHpmgvY{Y02Gmo-6SkLLuhrV8k%~n7CC9;PylG}VYaO%o`&2<TDC4p
X?x3{Ps6j~#u~9T(yx?H`yQFXkzv@GKIA>dr38gN{h`r(b<yd<Of7}~L{g>VjWMFKG3|@BGdjSIUUO(8Jhgy?dQZ-OOjxYAM%IENoC3%yf5_W#zwdVlv&W8($G}9i^%X(7HE8oQNXoQh<_yN~rNOHR!!vZ500%^3(bVu8e4JAqeZALD@T3zSW$7gqHTcgR%BZQ}M2u?kW4QS8bCc~4+;|@@PNN9u$mIr87lV0qA$znsac-d~WF5|bqQZt;ZMjekUOk#%|8QFx2;(0jI#Jff<&I<el9P43P7LUK(*6<7Yja2UziCZ1XaI(0-+p0FL+F<784y#SW@jYM*WY}cN+Tq=0Hy8Bt9&Z6nA1eZ@|c$;+#l8JqUTXFDu^mibH*y`7ATh;=QpU-j{Li=n^bcqQ-0!@1oxCw4cDmBX>%RRCDils%pf|hpc<jRm5K6zy7Tt9e0;nUr0H}?S7v`e)ew4#Y;HZ72V^m2?@Yu`n1^dq-KphiJeMCJHoi68lUNRWq!17jzt!c~>(UMI*DdGTbx^%IxiFm$({8LNMT^C#n7(yGy**O)Fg;GD$Kus~Uw2RWmloLH&fQ(whj@eS(f$dPT@x9p*X1g>()Cya4dgkGXe1o^f-`XQ0jQ?BU9Bcayg?MubFl=0Z_x)oscboFxcW}CD1D6U)Z2Oi+`q0poTw;)CFFuC11J-_P9YQ%nD`aS#HV-i)k%|*8?UyezOSxDP3%bV
-BBPf8D8va&FY9+Eq_uc`Bp3ZK_A8954ZB5==MOU?uX7k0CAKmE~WPeAmg{3n~4*9%t!rCd~ZgO(2tzywdb<Ch$px!8iv`QwO%d)C+$`-E*DOVlX?hRmgbCPRuqk4gwVDHf^h$Qs&q@%pYjt7c%_VIdb<0Ek_5+g^USjF6J4YE!4-zq&X?)!9Jg;!06PvEWN0DWx_pz{7bWO|OCtLEhX!Z>3+r$nq<dSR#B64wT7i7J<r526={(0_{7_1~c$dLB-4|5fe{Hw@v<m|>0Lv+`A_*G~>3=&P+X=gR1s!<#3h|@uz4CtQ^Mwub#CDjY6kN#^SN#TPV~b4IIl_ybyR1oaZF0}~D2XB8UCweUNXRN{RPup$JbWAJuJ27!4K+RAorxK=ncXh>I;ETWhSqtBIllvAyuL43m4_!RJ;iGWSamBQ4tVtQgtboV#lzR|`rNjY?`P;T$qi!ug<|#3AOWfyZITTPqA5D)i#}Z&W4T)p;&c3V3c+}SM(cjmi=Pm0fE8Hs>euoiEp%~v&qe{Ce2!X1U`#6$*;mN;Ti0sB<KC&wEpbGrF^F=8$;#fmfQ`e7Y_>;9*uZiRRsv!P&MC-k#lX?i8oPl`&^#(~lpJS_2XHPPtw^T&4n`3D(E@~dBpBh_Z-v4Mr~V>zq)j33JZ|ji9di~)1Rd@j#}7jI;f?pQsI1(pP#X8Sgy+%2urgFVKTu(fGa&?|O1tCfF^5F$54!f%
wIx^aBoKAGYnI7;%JCjYk!H3QzSp6MBQShgN$)E?+j)ONL`C5lC2Pxt|0nTK@<htj3#Yk&;P=Ur&6VH8h5}R8)2=u6&ypWqETwf%INd}Y_XputC5n>|s=aB3M={+Kw0Y5WwoZ90$qe@fpF+AZKlKUVmkQ@c>3OkuU+#tYt0n6A0h7kz4VCDZxwrW-h0n?4Qn6j@Jpp^Y`UFu@En@toV#G(6J#c+#i-|=XpU(|f)LddrMy;OM{zOB{B9wDJK<gMs)9E`f&HoclWzxV`%v<d^GZEF(e@S`Z<?8Z0N^ZapbvY*7mh4&L{{Wz5=4<+x7!fRupnZBAtM(v#1cJG(!%3*g1BpHVGajJ>@|++H_MD-%y)iK?csLNZFXxq4wXJ~4-MwL+zD&QV((Wog7qq~<fE$cgYp`?EYW&_+x5Y##brYWf3P4v{&VZ`e&ya874AZ;;wUesr%Eb2JKeibMf7QZ?{VOwS5r^epJL&rc64Ok|zBV^Eevep<Yk&S9blaWgM(<-RsQK>@H{^c396C6_%aQH==WI(7TTs-H9FFR{$e1#ohkWl&{4V{a!+d<{p*yYDnB*TR-ZsRM8IGf}eb#mU_F@)6e=i!pfU~!*ZD1BXBwgE*e+1%I=uU4jCAFBbCLA`OgLZsU&n$}msuu@1L4VTaDQ%PKbInRbr;>C)-O$8?*Irv{4nWmW%#!XjQ@Ue*XWzFo$h!c$jL#RRDDT@8r$094
K?Muyp0wHHh<H`Rnu^d^$+rUa6KCn?{X$cR{u@J?6GG>;oad6+w^XhQSELQ#dQ9$IoQFnp+vaH-_3#l08#7Q+?ln(FH|~G&NrWlxjwE`^JRozR7adi8J#j`FKrDXn$Z3zhZG<f-**z)XWEjt|YS}54V=3lzDUJkZtdoUAikH$nfot`Zli?XC#a(vZzauv+Fm}qh(vo>PU`gtZB|<Oqc2vqlvu6eXJo|CJwrIg};>?uaPk*_9s$AhlY7Dnyy5q)q@5zuK>MkKiSq5y0cJF)+HUV~7SR7$SL8=8nFRCXXq%)MWE-!1!V9O`HkhZggIjneyKae;x;S--l4^O|v#X;>KMecUX&CoQ@r#$Rc=Vy2HoJ(VGXsMFntYDBZj7HFoWsc%Am-0Otji;$gcZIMQ3=YQdCyThVujUBOWwN_!P}v(Pk~TerI)dAt0+G7S{?(Kkgelel^GD1hB$5ka*t|9a9{cU}bRF{$7aSO3%}<x)-~0Dv4r@r1X{k(oRxff0TZMW(dRj1r?I%c^uFFb&aH_dc*RuZa0mJUOt|3Xk3%_!7uj6|8d-ZV~6hp5jbN$N7J-%6)JF)nJB1F>mGC=3I7lUGpaLaCERwLWZP2i9Vo%HiWQUmou!8|zd4N-W}w$u(kSY+m|3pPh5?IQEHbGXEZAz5Xx%0qnOR_~heC6rsi^Fyh0^0==?Czb#hpG1kl)1%GNd@Hw@Q`(DDps*3;ZW|A4
<TA!BaQD^@dYW%}NOXm8`?&R47AbB6nSvGlyaP@li>c!ELsmt;QR7yj(!}E3i6($U$P);8#TDcdsV4RP2%9+%ReP5Gw*RyN2kYNKg1Ijn_*e8z+2(cBFOH|oN;uM?TA~30wwg}Gkj7vBP&Fh-<I~lQ-Qa@znL!vE@FTs?0S5@yOLJr%!chftbkbwJ@E$sMG8;h01Pz}`amrAi`0EpFLsd6nc<4=M^Y41Uv@=kVp8QANevujMCN*TMA>QrOMJCu?X=M{eNnPf_6sgt5)3J2c1#Tbo2Gpp!diJ3SSvbUu1fBAmjFa`c#76K%dUyE6Rs)Id7b`O;sW1~BXIOE3|4aVb@6hjmj!Za~Ux=rrljI5-cH<>*6liw&&!6h7Lc|xa>;M;J_~U%F3AKZP%*c_!QQn*o0D6->QiT|ZnrWi7oxIF>BC`tZSRl2V77;H|4plVTf|=i_QgvfgVvN6;6`m=3KPA$KpNE%+n^`sZHwaG)7c(X3`J15WhM{TxN+UwOai;Wq$~m3I8}ah2QahL)gVaA!v_WIq^k~8tnY0QAD7Bo7oWcjUW!9wt=MG0o>5IPk1crI&Tw|j%@qRnl11niXJS+PZGm|(*M%cJ|y8E;AA#tVomdT<XHpbV!%+m{*VTIx!PoLVV0{+Y4G`)%+;(oi~p&Gj+a4HXFS^pkZV9rjfL_COQ*&z(7kBl<kIjPN?Y%>m*e)#IGh_+PJU2Yt5AOJV}
eI4NC{>tZj#O`0filrm}y{+y33~Gj(_tR<$-bRmXR<lmJwRI*i#?gx}0OOapR>xOd^iqV?8Eo)#FK4hPZ`~TDP!r1`d{(*v>a6pZvmD3Gvz~$qk*E~PQ_Vxi35qe};e@i0av_TX4ojeoS=AjJ`t-!+{m-|Vz&e{m_zVqqO0<qI-`Kh^habK7Ol$<Un!ip-#&BpUa3JkZK|V!+xF>|b+a<<Ua@}_4#VN|Smtu*{4-pJo{Gi7wB%*#b2G7m|NMPJ&q^N3b^PGF8YFCOFKVcy$lP=3+m46W)s~c3A7>QBWPX1EWR4Jm2#FEE(;>JzQLx-z~yI7;7A9<Zyq6rJwmO=>;5+f6Phbw&3oX`SR!dHkt^ke|ictygOO6a3M1Mbe-gc=#h8Mio@MSJmcTcXGZ`0}Vb3-4(~pqVkv`?#ugsE7E2ywOs9w39_FKWdeB@;TzEXIK+aoB1=zbx+(f-!cV!vAZ!%@`MD?Pj&@MUGe>M%Gg(K1h4ca_=oxFzLpoy?n4)#?ix~}|Gd8SN$iX7aL&&bEaal{sPedOnpQY4@y9AA%fgF_>nSAQ1!!P&2?}H}sKbzYWH=ERX1H%N*$LuLSiK&mhkeqOe!b50tAo^fJnZ2YI*o6Ue+brd+F|p*ZZggRcMpad*UFsI*Dp6-yT)skBO~naLq0t3`~CrP^AN(liKm32>H)JYo)iPY9nue&Moy9n23`FT;V!HIJ${yrX-N;A
D(HS$AlDYVG^KdJ1o*6uEq_<^0pRd3&H@M@kfjxr=dCi~re@}G3S(cT{08usaf+XpF#CfV@az69l?xE9Zqv7D6t6Ptu}ofZ0d`uZrmkI>D+P^)WvYD?GfHJF_sTWZIJh{*$>3+F1oWm^4VJlcLIvC^JMH)>t+64_Wul)({%mvdFUlj%*2ZmT`QX3aP(PY#C0hliabrgO>&cW$q-BRw!fZZttOM9)0qP0Mrcf-8Qpi_zgLVaT-f%N@TpA7@w6LRCCcl%|*{-6yY-prO?BW@`E5!>0HxR-f4&?*&O3%$qmi|D_Qv1)`A=ndI!2ZdY-Xv|kF30sCNNTdkG-D`QPOfc>mN1qz52KoNLAo<ugl@XWo&P1U9>mQTEl#=4166vf511PK1Q=cWO>^5p{Doh~^YBVOR2~i`-|&876PB@Eg%m}Mc;J&=E=Rt2oVI;>Si7mvL<5Lw^d;f;6kM46iqJ?{Wevyf7H;ilb;>1@Mthupo{bQ8!Ve!7lh)Jdi_#i>ph+0#@9`73=t;#lrK|PWv03@+ca<47u=Y?)K^3FG!V2E)kj^dcMbiiq&&ud&hz|=Y_<qxpkWt^9@6T%afC?W^U1x@l?>B(0>&hUH9QgIf_w?rUPg>P2g*NttcX71MVT=~`BhYE3T5Yvc_n3B5xnBA^uyLF2U+oC)t%&wlqUE7o?&R1cGD!i1Ag0;<)|x~IDJCYIU$hb|z)=qf+g(bI_t0^a
nPWw;xoeaK=+NC8Q=y8W+@9Le|1bqS{LF&}l&D~bU}<{Y0{Py7*cr{K9MtZ}rj8icSx59dpgDCIiB@)b>D^W`(;E{!Jq=lea|g8sGBOG6iM3&Jc@Q2mnsmx;KxbX8yfVge-??mywN84qid@S#n3rj0?}$0t>3^Es)|T^~w{PY$pi1R|DpmuaZSH}GW1)z%kQatqQ6aXV5WIS-Ua3Jk?NaHPT-=+tfW#6V&316IOMK6|?$Hz<x0z<)1<ba?AqqiF8bj18lkRI~hZGUwl))P4Dgo!r?Sz4H^Vkzwr{;|ch2$s!gJfA9-|xhj0P4tZQEjO=`!>Oq9c0WkPhP7BH9tWGnDuVD{-BT_o?}3P;NqQw+8d<z+~2yUF?PBpBmKCqwU*yYoaBxj-trwo@+ovFr}UJHYjAcPWbKnpyH^_oJo(+{5nN0T#cXi%yxn=if~5WTC9(ldeo6_KuW+4!#Xj`@uw%B|xiI05Tta4NpZWf5R}%+2pnX@{_#if5eVu`aUbU*I5uQUMz7W(<%pYdJV?Y*%bf(8IUViM3q%`}^PaobZ#SXC&wMgd@5ZLOZ`8=mR>=8Y*5({6ezxGqgVK&Y-6hnCMp7U<lQX)zW30OJ3y(yH-WUqDD$yP2Ui);ZqO!EO`r(B{|P`IiFb&G^0S@M52E5^^q<`e5|gA&@vk5*>H`M^bb)xYYf9{>afaOi4YhB0}NTqP1_Cd{ay%A(6;PI{IT
o<bNevx~?q{x!518FnWZ_lp8jG)X6Sh{oJJ9{rfXxLpI7_<|Xa8De&x!vWl5CfdfOae&;sks>p2!3Bnw3zcF@NdB`-k~dE?`Wx-wO_7`$;lIt8yNo0WiU>U`EEx&i?DDqvfYst=x|rdGK9k}q)csgH#abbO+eQnV$@35p3Z)t8Dz2HkUnNp42q~VHFSkz2hw=@U9vAM>+6MvuNOHDtt?Ra+b01*Z_bONEiJ<MIoTaCDigP^qX@F2cM}xWuZP+My_~ouD%g4Do6EHG8&*>Jn0zVpxtEynw)UM^{P-61(n^JW}VTK2FQ@}fxAEoahM=+=zLnuv>okO4Mil$v7`+SgX83>4Ld^t2>8&pWeJbaUcVMzix6AL~8F=dCnR}+d!_m3CpdK8%D&Z9Lm0mygQLvCPrC~vniJF2l}>QNRKal*KdJDf#<h^~lAeeU$BI?YJQZ0H~g!veODJeU~u?Exz@6Cq&au?aU(a`E`6Hr#w=Gh?bxL``4ES<D;mtY~|yCTfezXpMEbH9StNY7A?0zBTP>g{?t`4*_CL$*9*aIci~|Zd?#(ah%`O!lu0c*L%K0KDniYV##+L#oXu1fLJtiQ|qv@Ss2BjTMKJ_Q<c1QA3<&jBbW2u=}!*2VW?6>ctu|Xo#k757Ve+5_+vFjcv!&77I?fD&XF&zIbBs>y(mz<J9$u8NWaDYb44P9EIM5sbKL{y$=+O$%E-vAShag4ZBSYS
{66k?Zs1KN7=GREKk1OhoM-gBH0N!7!FNlE8%W7zSMaEzZY>e+NXm9UlV9HM-MBHCjk7(;-T(*oK2ICGj$xo%?i{UZBb1vR_{LA*hN@AEOv;Wg@_PF-c7-}Q^dSIg&$9uJa!?i1WiSWu@o`c2_Y+rM=ZLMv5Bjxx&wB~&Z+p%W0Nh8vht&<qQxHcQLVdFF=#i$>bZr;!O7$+1g<?pJ!*JSvw}J>zW$>yeVq1{_gK#6N6&!rekCy$&g)Y`djrqZ&&9R_96$#Mgwc9b4${(59hnpquYb}HRC?W<6#4|sheN}M|=(p__+Sc>@YbCl{QWeyIg)4vPG4jUuiiGM>Id*}k32ftKO%!80L8jm(65qGia|;VdTVEfEo*tt)NPdgMYI+$)dYnlB`Q{e2^78)n`0<rL>un)j6r!+4Xt2&fv|$VUjddFd@jE?!ERE|m$|oEEeNb!$UyZ<dT~kVfS32_I``<R$ywcty&i4Q~y-9LwUkg??pli(hY0)l8q2H&aAP6}PM8$UCQrTJa7r8bbv~DJ-aPV<LjYdr9UI8ze{;c)`w%zE|(TvYOZ<N+i&HR|DnI0I#q9Imd17`Tspa=YM*%0Q;q=@bUAq5d3;%@VXHXPq4h9!LTcOfMm{NC<0_(V&g*nAAHAqhF4^K?aS58bi6%_?;PK+99Nu>W=E)eN{IL~74+xE6xYooFh3w;FrHvh8M1ORXPXD`1?o*lH*;F|2}?
ugucz@6!Co3WQ{`!aOO}Be<GJg_?9u%!$TmCbOBVC^wpbXYVx^@&?m`#0DMtJvz(EI4B^}MqkDO*`-rdUjN1{rwXTj@o4LjlYc&}hkLV@M5_xVd*muQyObC+xgJM+yO%?f#w3ew8miym0?5NEG!O!#4nWr96p8&KuRd$EgO+OlL2{5MRsQcU;aHJ~)C1+*dtqiJj4daP&asqSFAY^Jap4Xl4-_W^P=c!Duti+37R0Pk{FtpoYn_qP$|0P%E$G&@oxA6utyI=bq?C6la5i(a&?xL@HWrmhWt_A^7N7yUNQIv@OpAWNiCN^<^|HF(iSZ>Sr5u&%W`Fzk==hY*AYjkgA$#1S&Ze|=SGx`PVfv|1uU0!`voUvj#q&A#@uN*30W=7~T83u4K*t!WFT&bj?O`s7^o|XR2MeLigO>wL@u%FvGB<%eOh3=~d1E~}prlJ5?|u?jOyWUY&B+kZF6Z&y>}MRm<&RqXWPa?g(*q}-6F$C?r^_Med=Rpu%{*Q^DGh-hdB84MVY9o0EKAgOY&5tD7O@@E5U0kMMTF`*IRf1oVd_B4ot|u30OOhMF=d(L&^V&1X#);I+3&r6zZ@Y_pbU$s?^5GtfAWrzw%wyHp1A|Zme7nuvC7SeNSqnP`%Q8^`D!a)#P7a$$;94K=j{P-%u1G*RFB#J2*$I8liK8x-ZR}uH)4)EJi=-GE}9lLFNa4&yG|K1g~N6TaTQoJEcH-3
wm|^n?M<##5|<J6O>BDSnzn6H3#d%f`VU?uXv3Z;fxeOyErUlca78pwAUCt_QwaBvO{(n7{`|w9H?^;JOJ|0<8~UW&#ZhQg*-@7uh#*$mcKlnVoGU^FO2Ta8VH<SnWU@807Loh}-g24cQR*u6dz;+-5sj%T%>!={#MSXD4=G(A5fsqJr7X=i|74Uc!ju|)0{PjHfOc^$+r)HViA)q;ok15YD~hO!AkR6Lz5e{p4bMIujN`{oB<o7dDq1hlnv>zkBD$Fx(p_3BKQDA~|8N!M>`sv5cr!IEWri@iJdQVlf<p;x(w1(GAcP>o{=6(J!W;WAo&%pG-ng=A^{}=ey-`83E*PjY>@~w0%G|2PErL-0Iosi{K^o}0i}_NyhC^O?`(`@Z>Q|Ga02Z1nUZ#Ohvb~zBId|f41Y`CPDaB{QBU11`W0rf7oCS(HQi_5f$<UaMI-u#0rr+nUEGW<a);1S@RI(=|h_hXMV|382T5?fP*N%uV7EGVwwPN=hu6ckN1=gce$LJfIpi0DU*{!!(d+KB{UgxyHSe?5`gn!0u`kPBlAZjTa6>L0tZ$C&THmvFe#R*1B6d=wwZC&o|V+$mr!GYQA_8dJ8Pjg4u!p|7Mli^&Y8WR8!u8i5&Thf*h@e2*0`y0yRJXq|+{UrRnKB7)9;<yT%jx1MzzCF0m^f-Sy10Y;l>r<X0gJzA8uwn<QzfCdB%>u(>;SVb5K@R)m)qtrV
L6^Jh4j1LfqwOYn*<p2&j<*p#y`LB;**PX^l7cOAZA&<tfNv?@2<GsQr<w3GHwm&`pGe3{v~^xa*8YxG_cuF@OrTR)2+Rp;Jmq`MQ^%!$Hyphl`{iflFu)P5knV&jjHwG(39{`9qwIXZ{o*~xd3NK(VY&Ysf+T9k6K>`&rYd<fIQIuU4bg6L`%4)C()FIT8gnFaj1wSlV7c|$>EZ8!ITlm-)aM_Rb+sP_&9CXHJ`E{B96~~G)87l)&Q4S0eGZp(%xhzjPSeNA<EV`sVI{lR{`<U$E)hZeT?%L~m5>*V8F(+U1*?Q{(3FlX{VDAg^P<1hLB#^ElLU>0ouOkL)3^6VIZZgl1QZePiNHA|ge0K<w+i;s(osN-k6L0cp9lNEKcG(=8?u=rVr~=Dp%xIIZeabYspM`-j_gP0pI57(t&TgP8libvmGYc1M88iI55ZWI(}^I4&K%D$3eIGuY_6@{0m)j>yq+@CG3Cw4ewx>%Qbf~bH&m^HBKf=Lx!G5d_<R)Xl-FU%`cm!zEB0TSjsSD@&N!&78RC8F#!ehK;~1o<82T6B&gwViV|FrPvTG18y3|{7myNfUh8hFv#uyTZreAiJgy(Rm%L&+wOF>@b5qmSuO)C_9o#IzKiO9i`aO7z^4ZH#=>~Y|wX(aAmFOqA312T)O7v(QBs?iO?w>$K(4kVItqw2kWh7Ll;w>rYEq0fxu>6#Y|qp~!r6C6?JPS~eQ
HBqJ}v@5Ud&q^~yjrn&W+b8UFq=|2H4cfp(=}(!lZvm<qiXg#IuGJ*uafyQ8Kc%X^bFPzrfj`SWWBbZKC{`uk#fa|~scH4POW*ce$wkpR6TNg8WtaJQFNC&AF8bP*D=y%~xcdAeD4dP+45aSIjV7S^(kA3}cjTc?-`Ls{{F_Gj0U<nIy*5dnR__1V*vjJ%Ae%~oRn<R+(P5OXm+PiA!>qUK+yeN=qw$kBG|QN|0w_TDR6LZ*Lv*B^Pu!`0w6ik<H4q{dg|pEO%%se3$s8Om|IO&w18mnEEosh9g@h9Lz$Ql<p!%|r7CLj?A#Rv$p#25D<$5GL01<g6_I^zf#1z3b=xR_7D?g3vBfB(Jdnt1gtP)9Tsdf!{fqDlMHwU(4uEdZ<zrgo7qP-$O^Kwi|-dA+f{19z|;euj{C{Bgz*uzO}Q42`k!+^Cy!c|jXJr0=h3kHg;fV|Q{3xPmXD8wAwdVoYpB7VCv(C&RBgMe6IL}w>9t{>U_kNpd_&EE{a^c^EgIQ6yP^yI6SLA~=rTf(?|jvd;eQ*?5HSyU3b5#0!(5g;cV;1~O=2y0H-BZ7rU&;l5b-@c{+hl29hx@AVbQ@`+BdF6P|Xg_eKM(N?3q!5aG*fh?~k@AFY3xrT-shP``us!gDOlm=J<qPLnIwN*B7x1=GW5MmhY=&cg`U2B{y#YT+tmO5fo#J3)5$3f}!vC3<b9NnkAEERhrEK!~Q|!&u
5B;x3b`5Rb5d5Y{d>zm?L;pjeCUA|u)%#rT!qE*5bQq(o(gZoi`N-FD6sb5`<3MeMZ39=N&@md6i6&-N40$oJ8yp?4Q1~Jm_GvrU%bYREeQW?S<xdTr%Wx(WL0n4#ira^?aT+p~`SsL3NKGr^ZT~NX06#-<4M|p;OD&Xf?xMk<kYPZesjMu|JwmMYP#$8bPrh2zf+FT3Jfqhj(DN_k+(V~M+0MIs*80_PrelPrU*SQPk`a1*Iq=xBnksm6=n$V7Th=|zDVJJ??`HR{&8X@=V?#Ng|C|rtq^End;qLI%w_bK5`8GXizMWBfb<0c*0Wz0HQ!eN9Y!iRWpGmt`06DpbI>3flCeCvBJmxO5saF)8#ng0ZiD*8#Q{c_)wBb!SbB}W`P-3<Ss!c9mGqvPD(&1KRfvE5V&Px=d6NPk~WS(D1ztwr3xm9AtnO?!VqVLDRoe;+z_?x~^qRNw9^=nF5tG@MaUJ9}B%C-no_QWC!>{7giaPO~C3;>OlJg^J6+-XaBP{L9peei0s_3635xQIq$D{&mb*PImX{dI@|c2bLXxrdSXmi*Cem%m~KdfoRfEfDtQ)etuqsp<`N_$R1ODT}mvelY0+u3C;ZZ9?dkmcWmaB`<A@o(Cz|AF<_wLP2fy4J(_I3OD`v?jBGk16R4I8m0O?t}?olys9q@IaZXKOh6b|iI&HLj+17<xdwvewRsycT44|lVd4IvCs<V1n+|aw
Er#MHD|H~r^74Ai_s4R7S(2e`g7UD0rEULXh9SvkcX9>P)km=75M1#q)jG+m>^RA}rIuZ@bUy^&nmGR28Z4x+X`EfV(qsmpoIJvdspJ=##%K*o8`>%J-sUH~ma{F|`OGt-^}aDfH@3pZULLR&C0G(_k8dn=T@I`+`)1>Vq{tnl<~2UT**Q`MC$d{IBi-@N5W^&?tLmVV_M~U`AxKYezs{w!f)9kSR#g2lhdsoOwD+Z8Ui92E^-VG;AZFrESK8m2NCBSLftvEvMy^4Lj|Livm2?_Sj$|YPe7QQ5rQ;q2X~afE(O#Cf-J)uYOV9f>99>uIi&dw*bgK-_XJISPHLu)=fnX`x)LQPoJ(k<EUchuJBD5jA5jqz-e>z)c+^SoP>yCdFkZ#EyL?a1U0Z}Uzu_EKU+F4B05k@@PbUZP(zi<urvW{>-T_>)=qOvI!3`ePpkco3!74zj^Dn?^qlj#@<X7V}e(0B!a=4W$Hn=QnJ?A(LJ_B@As2;Z@u6k7VMD|_~G-zP@+yJFm3_FORoBf%CFz-d}{5-0?C$y;aylB!w8Ar~^~Rc)HeM!gvq(5oZ^hZPa#kxr`$1m-fVKx)@KmMZXIj*~_`BalY`&DZiEP|rP-jET1a0#VtG=bn(sJz{d&aJ9zj;@K-8JAXqE2{nhTVtyF6&TgHYbGiNmGin=&5}J}{>I6b_efM9&crIKOt_WAU5-Vpa!#fT0`9F%NH%Q!p
T>0(&;yu@Zz={xI2l`KEUT0VjMX6_WH*UzKNd-t7n$AE-5ZX6EiQMS(`)o*Saqzu7<`(<1wd=l&$+Bz%(qe2=vcKeOZjdw?2lfjhGqi$+wAcp7azVR$tN}zLga%86oYF@eZ?!zM<AT623o3HE6FMX=!XyDQIU`EIT9a*NGg0Z?KQ(!6P1i4yxI-|wXYdYmi0G?m#rw6OpeF4R*4xx<Q%h_o9vcx=i2ovq-8HVm860r70DG9xE!EVr_|EfHk3xNQ?}mX4H0il!w{&XE&6<oqa{U61!HA-_>Om}uYQrtV!K!%9pr42*l-p^!`Rl-(y-{QGNwuj<R~E_`^GJQ{PLuds!3CwO>~`zf=nukzq%a(TJ%HT$<6m^J4)tF@kPLLXPJ&QQ@ArOE=z{q(W?*HC?`S+7#K9y(c|~mBiksL1?XgxOL@uG*zf^4^+AD23F$OfH_GDG<xm9OJfD`PY-S%lT=uY)L&PL}4(ljfxjts}y*}wa{j<A#piJXOf#ehI`Q4Bbu`N#C#?kjf6bF<6+)3Ytzy9bSMql_4-6I+i|EYJ2)Dz#G}F0+1r&mK)8SX-ycOItJXd>IvhoG2nza2i7XJ{Ns|;@Qm+bZ(HMx=NB-H0t)~Ze-S<Z|<Y!7bW0t$23GH*-K#L4rqHaofEPD)Of26UNod?qw^SmR3W`lEjAgMk%uMn5a%|4wLg}l>x*vLL_gyQD_g6CRNLrXhWxu(SpjM5
QIq$I`#V~12Cdg^BWM9o9XpTaJu^UpYo2fl#HJ)Ski_oh+TzTwf*3q~L)M(9Ea(u~<e%|#5d<Q2Fu0Vvsl?!yNc_Oh{cQ?orPHQS*V(KYEbnF;#lfF$NHi{t(wQHRL|~tA=y#T-C&1I$qZwr6Zjbg`cP6?CZAmyj1ohxhEmi+`D9VYe{se`xV2S<IDgXgHTFzTI2vC(^xXZJyu_!z3sY4}@d<F4s<qA$%kp?oL59hpa7<*U$9e^C?fD2sDB?#!s^AqKvS*<kO-?SjL!a1zeEaXaJQ@3reqt)u1_}HJ-(YXvkEGQWNxGH(8JOrR3hUzDQG47d)FUNd1WV=54+Q>A&)B8NDID}UHq3j8cV{r`)@#^%1z`A&;PNl2^qTt43VW}4vzKm6cnvQVX-Htv5ffs;hO8L6LudDam%Ldzk@Vpe5=vAHUbKqxV8ogXY7Ac5?b{?Sw->S_yAEbu;B-mc!+XnPR@--qKXdBaG@$8F~GjejM@0K{p=pPJv9hIvzC;I`q5yDx_GFG|GKaIA+#4$Eh3RnlWl)*EW3n6zrYN6A4%5quJ`}ofw6c1`%*s_W@L`LD~tvk{<qno@WGsXG9*wM58%3bs+X60NQV^{{JJCR3%vfDeCjiO4dG<A|=ns-s+jR97=&eCq!G}>Gdv-rUoL$)P?=x!XS#%VzfLxCtZ^jtkRi!_<<kWVhB1*N9rQxxn&RH`BzUK1lz#>y5Zx4NwE
CMX0@^Jo%b7u1jidb7z1#yi`BWPmy57wn=4r#D;1!rMNbo&?mIH(<L=Ol(IBIaFmIJ;zaxf~{oQFUh>b260BIzg#+MI@t0BeRS10v*i>wwEJz}is=VE3Xi=fFFxm4?e^kY_-hxdooQ`Ca+`@slNbvTm3sg!Jlk7-(nBk?8nrvWc?Wl+7bauy5p=N%-FtED^_^8s+krRV1PgT5RRA7xD~qi@62tG_&~t5uMG?_Pm+cm(G#z%%leS^*;Ori;3`<c^z~uk;S)=!G&x;nRl$RmFR_fm)#W3O=S{24^O+3X*)FvLGfeb-Rp#B@uVKusL((AFA;ox#qADgxk6n$)Xu~+^=Xi4cdnRKIefoCL{J@jz6Mk3-3swwQ~rL;koq+~e32ymjHG~j~{cbJm`B?O!Lk1vakJBv25?!fz;V$4+~$0!dhNQ6}TH500%vP&0Zmv53FtJ#1^IT>F0i1-$4z(1&vzC?2E{%=LBxvQ=_eW^?RNC^Fe2P*BPwOpm*y_~@z&&J6Rb27g!FMiOQO<M)}q5L(q<mVm8NC88300Qtn>Rj}-kPZO8YNZW+#PKa?U;QO$ux5NZMCdY+WZmag0}e!>R>_(2F8e+8{Ggq14lfOK+wqCP<v+QAJ#$nqOc=l2?a`gk7#*+G3sy|2E<8yB>ue<o05CAlV;7sn@>zVO?hpwOpUni$o3LXMwQSiHb7E@VgJszO_mh!eWqc~AKR=@unkq*W
T>CZUF))4N3>)<A2(p^y%sqsI7_MTGL^c%h)_+@jdLDsgJVM6gy0)}<Xd))NK5$1l1e9^S{#3jFr1K%i&{x5xNTZ1MK;qvVXPp=5rQJZDrzPkkH;r(&z;k>9*70!wlXXz(j%MVru6jA)!@75WV$j8jRj}!mJDTqU7A;dcnrhH%<aPCW>T6aG4#l!xE4`ixFWoJaN=5u7jUg%V``*iO{Cu-bXsE`bA0=Pm-5yc`-Rouxh!DY9=^3|UimS+Ra=mt=J#ILaA=92o&Fo)8`L319;%k=$B(V}nc|=R628L2HiNa(ayx+b23sHpPPDDE;z^v9wdFU>E$OW2>1=h5Co~a#J%Fau>a>ovQih*DBsKC|QR9!Lf-LtpI%AR!mI(}?sdMUjA5U)pfikcp7y<E6J!hkb+AXx3q7z#oZ;0KYi2-TUwTh?)qr6igfge0L#HzbH7vW7?@&F{bR=gzE@eVbK&1nk+Ao8r&dTe9PMZXPa<o`7l2jUENzp8W(GGN~RYm)f!=;fA#Vu|K<KpNr`-g)dM3klt=i5PY8Lhr?d>QUcZ(k3r{`qUB(fpKy;qq(dIaKqJW-Eyq`N$U=_3dQl2E`=~<e?qoMdY|jo2SserNi+DiECIRszFyuw)z`>exJv;vJ$)M?wB;)&Z&(pe(hRf<FOmsH4?^B0pTH{HMX?Qu@3{#*&OJe#!jc}J2s3>xsD_61u7?Ym!*?lmnjx0CXedAkW
`o&t;@y8Y$PQSZrcxD^2K#(^ihU*LkuI?}c<yjM7aYOtBFacTs>mwnN7ClePAn8+7!6S;xca>MoN{nig9rgo)mgM;}MoA&LMSiKzX0vZA>z@7*Rrbey{DYVaT|t0?6}<UMn&owDOjJc8xJ1Hq2@>nVF7faD#2)eumMfXqND!c;;=yZuL?SC4ye-uRtqN3JFzi04hx5Gd!?2gW>}2-Y$`mrzN%lHtYS}A^y9mJA4cu~!y7K6YEOF+r@br`NkjNs&SjXArEsE;Chy;jB{f&f?0jAcpMupj=*`lwuJO_4n&RcpgNU*R68Ekbj@+hwj4Y6J4OD}<_2@dP~D;%tF`tcT(Mb%r0h1Fr9978q<P6BQ;b*||t%4lOl4%IH{O{PFCyfM>b$RC8URQ8)2Y)(<3d?6`PMRa2B+<+~%LZo6qkoBB+xL7LeK2LB5)|NMU_^(@x#ocwY&1h^HDnW<=iQWBN^4X&;-6C1zVaPd-_jsPx1k+^UCMEw9Xw*S1_AnG%*?x*vZU@x(Lsj@aPZDx>eXE0c^p!w|kz$b8iU=t<Lp;@$K|sWBl0|ocD_TPAZJ4m2S4nqErm^|crOQy+I$qwBFn#}^fg4$DQZol^z46ZJ(xlRLoHGfx$J<(YN)Fr7#KQiThc7WXy82DmULUEAlRX#vHrA6PkbAJpQY7M~O9M4>xy)81O<Z)7=-kta%LflBDU@gyaEL&cVKrBwzfyBK<=q5u
n%0fh*wr{<g&Sc#20ZNSV%$#kbnf%H6-WLrvTI~D2J7K)^lC`y@5buJT~%YWb*7C}db`F0IpG%kJ9=zoAfC<BOBnH4q;oOxU(+2jLtT~aT|J6MDi=%s85;qW`?F#hHZRbMMUfDtTx$997oI5{kY*>4kovfsoqS2se+}v3v~FzI^tuRz&&8&K(KGQrzRz`rt!3|UXPH;?{nk<=lt_)5lS0?syyv{STH}x-h`)rScobfb2#lN3V|cN#(8>FYUCDRAv)u=Fa;M%b*!9ml4NBsl6Cbp}{&Caz9!d8Q8Xs-}B3qUEA7%(OE#x7lY(3VEs*+5}ni5^}Vm~+WMKIYd4PoL_Pd#Ar(*boUO9zq?se=-vdAxL{IFt1Z-RSr5ee%cAFu~Bf;$A{?I@+=&SbeCR2*+$-XQn)#(js9r2{K6)C|>~Ld1TfUfm7jLLQVaMI3@=U)5rUW&&*6mXr;(1Ji1S}Vk^MU^${lsA)cj-oP-10$ikTOx(hRa7@jwfD4i_x3ss})APIq?#K$8!$xdg$O;jqH>X0F&jWyVu_g|y`JYl&%M<HjU-Bmc~H$TW!j%P&YYbuiP_RrHBZ?~GGk;Q~rr_+Hqi4rTnr2hNmq`rHvOR@tQT|G}2XQ3WfjqO`qVc-+eCB-x6?4d!q^*{<MM;|J;483_HkpvFpYY_*+N2a@3I{02$z;j0P22KjV&w54Oxupi@`9V4j;yw#i2YFaHp94XO
F>7KY9cQd6Ao+3oa_l!+M607f*zUuh4*RPML~<glJ!2QO#yfg$n^RD)_uTufM3rz+%#!l_(S0BK>b0%2#}-BXe)i!a=zP;dA7Tw#NbaEhQ}*|QlCV$3Uw7M}t`gz^oe|8pnx!UNm3c{08_DcUgP1twTTQArNS2~>kAU3oaae`k_uY}TbUDUVdKPE$=@ZI6$sNJ0LfH)`V3n0(6vHT_5;}cAmM@~%kPP2S%LF5oR;S_b2E=&lM%nK#${}NG)R1T&kL4**&%xHMw$MXz1PpYa7u7hV6YlEo$xgZtEV8XK`M!KCizC(xjs}0ejInM8!cj(#B#Ef~o}71Pt4!0{?cv$!dtUzwjWq%r6C1Lr`7AMU!;I(|uhX3Luy{qMxCfSh7fn`OhDXAlu6GqL^BP0-`#Fp;=t&CTP}>H)G&^NYH2Ga?6Z)o~AwyblN(b>d{MGB!QG0SmVM+D1YC7*hMEJ1p1Rdpz{<iG`&H5)a*fv>BSUron6aJQpU!J4rtv8F1DIS(V2riEFoG!KS4HY<*IMB0OUJmy9nh`MJ4jZ1f)m?Fws*oRRPd)>$^4>KU_Q8$X$<&^nNc#YQZb=Z;)U3(BWP%;T`Q1qbAB5P<yrQYKuhkuzey91tyq{1gP*}eZcBFLmNCp5qXTgHc2*$TWUs}&$wJ-(B$##(ld@Yk2;#OneCENuVu9$W8sM=r!nsIzSmHdvHRF+7A)Mg@vORqqMVku%p
9}e)P;bx&6#|>&v4{Xo`Q$CdXHAC8};XQxXTmae6xOxcAxaFT&b!O5hVz62srx!#oW_A3Gem*e%RNW;P6`sL$1KX*e#FW%g!YG>Z>908iL){ciJEC$mcJen=tjr5e-w<7$e^r}28njjD@S*8Q`~7@jg->$&bUrS%XS(ag#2i$T26t*tEvf>9N#R&BKJLnW(V^#h$oPNe#Y=>{5T$thWS_U_u<PHqE=-lVEDpjqqTyY1c@H%#vKBdkuiEjlN%u0$#uidiWnJUlP;|Y-z@p9_$slF~h!>jZbuheZePQJ2TW3w9nNj72bF5=L2&+0_STC_(F*sa$3h~`sta7^|11V@s`pCYWjH^K?CgJALciK-loES4BvD@k=r2<-9nTb1aSqb21bK2bHN|?2~@L_MDfCTbp040@+S_SD)7Z7=E-Co@T*9MY6lIl2FWSOyg<a*GX&j@uB8_L@IxzGY+noOpxFOKw}Dzo7~SDG8fwQEP?>;r^)yrE#Mdz->&4}ss5=njbNI3tfK6Yln7_&u=w>=*1pst{A|D_$`v$U5DdT_wjFJbe=n+lU~1#0o=qzO7G;FG&Kuw(EPS)p<P1WwMYYI}3Nd-%0{ly>q1^yHl{Hop3(qit^g7^4(e-#K`MO97BZrBz{Zm)4+1)sxPYnf6KFvHEWx{2*Au;gbJ^>bM7<9Lq$BeuywDlaPJUPDCP?AB13CodScb(PAtua{x%-NT^URi
4sgT7)!OltVen04{7JmtPh*R&aOL6s<roRUv)sqi%y&mwGU+xM!^3b*m34LFDmn{_7(teauS8^@9J?%rzmnyaVl9PKBJlipj7ZS3ca98H-w!wq^*+rqWO>o#R0ml=KjYu__5drbtVurWF#{*ekSTd9I)GBIVCxx&;od@E?sjDW-=UVDx<WMd$d@tPixK@7c<Wam<0%nIDQ3Kuy$<9;l-b81YZ#57E%~JYleg%iAORF^l|5%i@$nq@(dijLO?T(WPl|E%h`~j+b3@NmMPitlFOV8pF5G<GPFI*U0+mD;i$qaF)%9d5$@KG{yDsn9WBN9kB#G!ZwaMWfFeRKYsI+C1h~Fz(N~EH#1NiQ%<)m>pI?m2Zfoc*Lu@|43muVJ9E7wfi@s&z}4hvkZ$w?c}1R12!9~yl5`04N#)E*~XM+tPEEFz<2;=XhG(hzi>Gh9dQdH1Tey~ov`-TIM_gXpe0L;h0P?U?2Y^+##VuHN)r`O;hm;{~eS&x1P-NqWuvLIyX{RRfd5J&iLc1ta<5G^~%mri+jDEPx{?kq82_d?yZB!O^G#kp0qN7VR1c)49~;b<M2?YB?&T{L|Qf%Il|c;!jFtV>r3=6*k)C{Hy^4TK-wdA<Prtx8{+c)avk|cdeAYVXW$Nm^}TKd&Gp#I00ySw21_F!mPbz+v5N7J^m+_>EIpJ*&uKZ7etDu<w4-mEdOk?6dekubCkSs-Tf0QCZPwG
)+GKiGXD{Yy7yTwOj+hAhl;YG_HK|0@}j~nZq^APXS!ED#Jw?#0|{%5{=B?;B3cU)6Y=(=^-o5L>n}}{A$h`}u+h1pmJ*ai^ojAQ5mZJ75D=*urq-JGvcZiq#fA^9Y)D7*wOOY8clN9*zHxvQIy55N^1HKVNDI%BV9ApnUjTO{tFgQ!4=K4ihuQX5+jGWSuD!MhX-{h2ojpZi6kwtQ5?%7V{Z$zTAUO@!eF$Ce3<A--$U_v(MQZ7QvvPq$7i7|U(}nVL1Ehx%s^=@0X~hu%9jj=XNn{dl`TE-&2s3nIfz)9FOMIxL_rg;NzNGkTqD767@>h^=L_}6()|g3tT{=r?{qU9!44A7Qvu%g;%{O~YGgDCZZbmNF#?xfbYq4051BF~0Dkc*Uf61r&rh)r!9niy?C2+Z@A6saH!(M7yb0dEC1|}_>)bWp5FF1~La--VQjhs8iM>BI}g>Qi{R5pMQy|*))ndGYN_Dbd+01iZ<tAtmRuePS6%K<Qg$q>!By1w&hg%hIY_u1vWa_(@Lnuyr-r?ibsv25xa0LQ)?{#<QTY~CGaaBpdbu3=DdGms!Tro1m6?<SBbf*^AWsC0JJFxX}s@_+SJFKEnd)rMQ|`h*!M-p$o9j?=CRo|&TepC&s42?I9yI<J7CLy6xs(WjFgyz6Dq5x!A;4nkIb4qt9oOj3oR#Le=}M17yF%HXqEh_{qRI)}i{or`h9;c1Q3*e676
fxJi0?KkuC2_JQ*7y42oOnM}HvVYa2n0URw=+2zM#Y%N)6W_OWN>yIi`b|3;`eOa_Vd%99IX!MTp01&RhVG{fI)vwRRe#hvP{0*0b%YS{_Lw|Tj#`Hy=WY$l;|hoqcZ8|CRDY9MnRDBP^?^3f8N&bvIc=IFke)_6jI~S9)(and^~z1rKuJ(fFbM9H&6DgMG_Boc&=gJ9g1(8v0R8&LV(}4Byg85^*o(K2LxMC5s4%FKA=1B4eI}W*N1A6s`DGQ^Ea2#H65OL0nZ$PbK5Mp&kaRHyZtb?Z#W5L#Jea1~Yd%&<M}Px!ZJPeGIV_sYF*L1liBNilHXRxTS!Sh%-f>6{JW?q0`6B_cWrIWip=c!ed0x@rE^k<!k+i7U^G^^aYSE<auM#~|AmkF$AYpTBF@E9G)RY)eez@02f7odH+Mjj@jsT+$rS|>F1yx?xWSL)iOJiV_%CsbPjA#Z=K>U3|_4h&a^g4lR!~^vZDO0)LXkTy(zmL`}a*;D{(>KxbTQX{s;6~SM?5^Q-NH|@izlcG5`zM9+iW{3?ud$WH{U+qr#FW6{7*n!{n^?u|LRt9m3|y<VU3|RGR;Ss(K4DI14>Kum0kwkpJD^XK^Z|q1&IlPaDxJ2$)aU8~*ALlzvLen1KZ3edxIl}dDp8T(=Q68-v5-q%kMTCSFSJsRA-6S2F9E!8<^Dh_y2WbU<=r;CTbI9YG58$YBQ$>M6}*p!GU-FO
cLMJM6$yjL!e)EudpYA~5_3n+2JH<-UI0aJ^?b7%(`0a&1p%ns3QxFx*waS%S3#G&KxkP{%wGw1#OLNtaIKl?MyPNN3*Z7?TD*o~=fr#PC)&dOoD7uoTb=(trl>bGa~U<Bqa;Qf9(ow<^sSjaC#WlukGhdI*$ZW#h&Mfd!(y9H8rBtJuidb!<-)t8&j^_<i~t~mpdz?IoP|d9KOjM*!+eSmY)R94mOc>sa9D*kMXOrvE-pliBcrD<_T5VGdK)gy)RtpWy}!N&xtuxfDOr%gM}}mJ5*4tVGH>XYGVLe0%wCF@dCqODKB`*)FkSiy-t?CGRA7aG?*+x<`<OWw(U(Qr24loK%<W(c=NI6X@Dr5(MzrzAM!Mu4+=prp8}g72<z=J$(*r8lBQMxWa`xV2t&Mk5<_D@wuJ9~JtV+EGj7&7^^h20+=?5<$f{PJQxBFQ??2%2k<7$Mw>DX~2>d<!(o+ajXp;^cb$B3Sk(P|d&WxU?nhxMT9tC*u7czJE|otbtP4~ZLuGj<(3f=vZwF4d*vO&8e*BZFC+(LgGNcEHs5)2JsUuu{3>>|yLrC804;UMkGyypya6$%wV-@Q-gSHqfSqYty#uYtw3vR;5(|AFD5AhU63V;lPR~bOpZBTdS=*-*lP=Ii`^&n3W?jSgePfD0Fs}?zsp{j*uJg)<cJ3($VSrjR)XXXVpmrE-Yi+s*MGol^qHa@nit4V$q!61bG)4
PId+&tGF?cD`G-<t>vNWt{G?kn9x=m$R=fGC|@0)y{ZfkG^If=n~r7y9H6~J&I3!Ofap9!_G1DGPMo@2DNoS$5Q8Ks4ZvR#h550%PFw3cJ)_^$`Zo(fNXUIM*(afBVhd|y_>%uyC@978MWxL$W()0emm{TrT6!wro6v_93$Cj`yo0_EgEtdOxpGB1*fAnwyR76RV@~8FYaw)g>K!!)kP@gbj?`e@`@`x<WsoUqO+{Ph@8u=EpUdOc@G9}J`uV7;V^K%_o24x@RD)jH(#RlqiGhRMEE|*n9)Hx0J<f3`PByXd(1ED90ol#91*i#ZACWgW3R@4M!WTUCx)oS-S8dqUlLZ|Gm5UNeG53NCOxkSn_@Vxv<FX9Rf6o!3`d3s|fWviJAE5XDUC{UT;!AH1zSE2vg{ft<I`z0Qh*Dl+&xu5C_#n}0d(x38P4%JxL+?|U!Iy-u;uQ8hS@&p%?b$Hp0U8&f{(3+D$r5~th=a6Of~Fw@02~{2Ud6WR5$Is0?ohTjZ1HE|^mUdd)9wI*PJL?7@jv6TQD4JJ{Zp60BEkeg-M-t4aZyg%Z^P{3x}}vXM%{c5qJEDQfeKvrAvw{-ub4r#Ei!=sss81hj!dTc00Er05!8be0%S*HvBYQl0ssI200dcD
"""
raw = lzma.decompress(base64.b85decode("".join(packed.split())))
del packed


# SPDX-License-Identifier: Apache-2.0
UNIT = 1000
EDGE = 15508
FACE = -78664
ENTRY = Fraction(773,1000)
HUNDRED = 500
SCALE = 1000000000
EULER = 831817148
# SPDX-License-Identifier: Apache-2.0
# A triangular hole and its nine neighbours.
DIR=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
CENTRES=((0,0),(1,0),(0,1))
BOX=((-1,0),(0,-1),(1,-1),(2,-1),(2,0),(1,1),(0,2),(-1,2),(-1,1))+CENTRES
def next_to(p,q):
    return (p[0]-q[0],p[1]-q[1]) in DIR


def outside_words():
    points={(x+a,y+b) for x,y in BOX for a,b in DIR}-set(BOX)
    p=min(points)
    rim=[p]
    while points-set(rim):
        p=min(t for t in points-set(rim) if next_to(p,t))
        rim.append(p)
    assert len(rim)==15 and next_to(rim[-1],rim[0])
    inc=[sum(1<<j for j,v in enumerate(BOX) if next_to(v,t)) for t in rim]
    keys={(511,)}
    for mask in range(1,(1<<15)-1):
        a=next(j for j in range(15) if not (mask>>j)&1)
        runs=[]
        last=False
        for offset in range(1,16):
            j=(a+offset)%15
            if (mask>>j)&1:
                if not last:runs.append(0)
                runs[-1]|=inc[j]
                last=True
            else:last=False
        partial=[]
        def rec(i):
            if i==len(runs):
                keys.add(tuple(sorted(partial)))
                return
            for j,b in enumerate(partial):
                partial[j]|=runs[i]
                rec(i+1)
                partial[j]=b
            partial.append(runs[i])
            rec(i+1)
            partial.pop()
        rec(0)
    return sorted(keys)


def allowed_sets():
    yes=[sum(1<<s for s in range(1,4096) if (s>>j)&1) for j in range(12)]
    first=[]
    unused=(1<<4096)-2
    for bit in yes:
        first.append(unused&bit)
        unused^=unused&bit
    near=[tuple(j for j,t in enumerate(BOX) if next_to(p,t)) for p in BOX]
    indices=[[j for j in range(9) if (mask>>j)&1] for mask in range(512)]
    hit=[]
    for group in indices:
        ok=0
        for j in group:ok|=yes[j]
        hit.append(ok)
    def fill(key):
        valid=(1<<4096)-2
        for k in key:valid &= hit[k]
        seen=first.copy()
        for step in range(11):
            old=seen.copy()
            for group in key:
                t=0
                for j in indices[group]:t |= seen[j]
                for j in indices[group]:seen[j]|=t&yes[j]
            for i,adj in enumerate(near):
                t=0
                for j in adj:t|=seen[j]
                seen[i]|=t&yes[i]
            if seen==old:break
        for i in range(12):valid &= seen[i]|~yes[i]
        return valid
    return marked_rows(fill)


def all_stars():
    for s in range(4096):
        row=[]
        for i,(x,y) in enumerate(CENTRES):
            c=(s>>(9+i))&1
            v=tuple((s>>BOX.index((x+a,y+b)))&1 for a,b in DIR)
            row.append((c,v))
        yield row


def pairs():
    ret=[]
    for i,c in enumerate(CENTRES):
        for d in CENTRES[:i]:
            both=(1<<BOX.index(c))+(1<<BOX.index(d))
            mask=sum(1<<j for j,v in enumerate(BOX) if next_to(c,v) or next_to(d,v))
            ret.append((mask,both))
    return ret



ORBITDATA = b'{Wp48S^xk9=GL@E0stWa761SMbT8$j;3*#*T3rADY`$#*%B5h8;k12;RAMx(?2T&TN>>%l`MGZ0nts8oM2~Ed8dskmNh0#UT<528Yg1VS(X>D=7ZT^$R@z|(a`yahFw*NW$w09MFG%)v26kK4PGo5=*^aO3AGp}sSUM=QQ*SS<55bMU-pke!0WskL?vR)Lku92MQ&-6bfD`wl01AYmhn5h=mCTZ5o=~~`5RAfGk_}?5Wti$@6U^zO5CdU5O*;b~?iZqlKfhQu(j$jLyF-sh!UYaG;X+AL76J2}c4(415r|4KKpx>&mVc;QmwbPEs#qg~p~!$D`vl#6qiZLwv}wF0m%-NC`lTtJ*FFv@W1xQ7OE?6b)pe9QDbT#C?I@k0v;qu~W^0BAd|-L=#Lfo0#V0OdNY$;Y={~|Wn7k-y1IO-YR8=fPd}HOJ<KBPEVM0l7la+eQf%BlXW`|YNJYMMtC9v<tZc2yMs&ui;wznjd+(TR*+~Y;KRSdUTVbv&}m!IpLjH>MVL=1MO`Z&NOII58_P+qO6ZM`$W5_}F^P!~mWw3rvR$$8ZGh@<h>NW>EFIHIf>7r^O21CfzWHNlrjAbC>Ad4UlnA=jftOZU4`5AZ$(J|BCudI!o)g{B(pcL1|0`3zueRtC%mQVr7k&2WiQ$H5aFALSU}UvzT=V~O=AIKw*kLaartrBEmLb^N3J2QYYbVTvH@0B5~H-N2<=Eh)(q5u<cB_hzZKKB%iXCL4NjdQ{a(W{enV6`Sr}FR8FeQj|OfI;gPvs&iJjE%<R4Y@#Z+6kHng8j*yuDcN{Hx_<s~afqO8T8Emt6CsJVL5jAY*up%Mg_!Gcv?=G|Q6Erd;?2r%Tzc@G8i<KB+)sLzG*VvbBB}{RpP1h6&E9dHskqP%()g+i$O!cD58UoRJK+I9+=2f@&3B#SCSO?Fv#Z<RW3qx(U!Ieo(%T$Lnp$b^A0!xSEE(7Sd6}UMk(4X%omMa6NO>T2%-qw|Uqyr($=Q>NO+@rF1NalWTwdhXmV6uI-<mC%Ue!uJ0(2?+U!R0%V0SI2LY>HrD6-r27dt=tVc*gr+=ZR~KOGYua{J4Gy#`wy0fIriKTPL9-)Y_0>tADO2pl?Lc*gFn8TGve+LjRPjV{mL|8&qg1)hc#r>Yl3%=m7zB}KL45kEtpt4l!RkF+8NMb8T?JsErC9`Zf}vRD3Ad66JX<f*{fHv=GwYr`bx+b5oI^^@Ele+;q4ka_;XkdI7M(AX9C7xuRavgC4o)#mBu?W1Fp2gBnfw6Lh)D9oZ!OZztEvMbf<kpX>XanJ|v2U@0V?Ho_?77TWMnIHtl8fh1opN&=rxrM$%XDp79`JM29ZDwRfbZlvTnDj%dqzgQs64vSw0RAcg=wGi8;1!)-?sd;Yy@&u{J_Q}b*~#9iiPo*U&FypqUXbuB&<`8IZ4vBeoKUJ{hjzN0KZb+AE54$WP%B6F%*IUkwuA`p-_yBscY?=NArTE!NvDXFlizl&5Q6fNm%}mJ^UmX*l~gA<aI0xKGq)yr(!Z|uaKs~@H#_v7)7dtWcFfe6G*aZ~vSxpsJIRcc2Y>H`0W=g4J+4_Wvm(}H3C{vYz~Q+OJ{a?=zjW$j09r&<W7hlMd{<NlMG#w9cHROMf!q@Tsu|@|P}Z^Ee8M%|8rCtcU6@dfxt+D!w}(kRHg19BHN>;KW-OAduFfg%^;i3=IXDb3Y5Ui4c3u$&NV5xRjTOX%WAHJ~%fOz6zSh~AWW%$q#u#In^~q@el`L2X;%M_e6zu@^`hJLBc9CO6Dywpx<7AA4qUT`_nf<Rl!+3ec;Z>#IC@-QSYsSp~vQWBjm6Ye=S{JA9ip9Mdw!Iq(`4dm}5gt-dj=ed^%~!6rju!ryYyf7caGdw|I(Osb{$DP@!oXZY`HTC=8FA&fORQIzm{OKRmws#nswe%9ItstsH@&DA>OP7tIFtQK23b4aIYUm~lb$~@^wHgk*UaraeIsE259^PqZlndiYjsoVJF{a<TZk>9bSI1xp<Q>l*hp8U;4n1YOowM6z%k-f7+f!a29<Ra@}WLNB!%PwfF4IiLsFZ}Va#TUH3FBWIUK}`gn@O=-L9qMHxO-m!9OhAu;A`C%6mtUc$0zF_#s9J(xP>jsoOfDYRz`?Yt>P`ORxx+??-d6<B&nplA6tau#e5@1R`_x87a{CHsMe#Z7>IGw2NTI9@#^!8wT+#(-p}c`tkobrQK<wN|Nf$I<(!MiXy@uocyM(NK9xb+~>BgUo=LvIPs;|rL<|I#byHWPX@AcSEgBWI0F)Iu1#MiA!2aKa!1BRXYaN3Ke3DJ{Vg%h4K@qb4%S!C<4nP(U2PUcF~F!<>Sz3(#-h!HH%)qryo>!KD%(s1-4%SvULxLf^IQi*j%gK*Z43J4aNa9=YY2|)-4bu=<!%FbhMQ6HrQ>|xfv=UM5quF#Y93WzQSv~sAefuzWmc|Ft$1N}mtGw{h~=qVNO<C)n22b0QZtp=vFHNMq+I(|(8QANHkvAlO$xApjw9rLHHXOsXgt3OO>i;UkV_*?#zKf}da8^9fA*!M=Ya*$FxE=cvLofNk6`?=<1(vw+%F_O`3kuy&DS^6KOq$1<4x?JQ?C;h78{sbr;a5Hu!c&8i8{|u!i^L8n3|Q%LBU#0*VjoCw?sofm@%P4GzTCLkl652)|Bcs(}v3Br7WBkMgRIlcR&1?Jpihni@)S5ECU_!u>0dA6us9Smf(-g*9Qg}L4dU~=QR?;Ez9tlTy&D$FW_kz=hQbt2sqSYB(wP?tx&RXE4kt2mt2g))sT%r@X7f31Vm3%dWR`@pXp2G7*uYWx8|7h<&Px$>{sa_dy+<z?GMNLw*7G+ZNoc6vp2hTwHi3g>e?t_*;Hpo(6DQ4GQl&*k-TU_g$PPtvpUq^^4isqGDoLV?2ccVO>^(1cRh^z7AN0~NJR$=1`wz8IC1g)eN^>N$Fz@5?KIinUG5R}mFkKhkEipgLhVp4FGa-{&qCMMOAD|!;2zBUNqPqx($W5;&-8GOv#R~|jM)S?dZP>Do|}epq5AtVYcXF@2mEflO;xDZDLz*C&zB-m6X6JI4er+uVz+z3{RGUHS@W;RJjyLv$Ak%yWQ&XJ*GOCR1n@H!);oM_b_`@u`+umg`osw(J9L$SQMWIu!_)n%ySB{cXO3G>2G(NI0Z_1F4*n3lQeC#}H@HP?tyE1D(0IeoMp8<4PjxMV36%2ORW4V8P;^tz=dBs=^mPQF{d_4aS_4k4lnnyp^78s}HBzeC=~$V#0mQ*x+t>X>Kd!YJANVd%LxkF*tMGjxmF|~)x9=J2%)e<0zzL86y{@G(LaX^x+>!+~iyuRGIaLBM`$L!do#SVE?P*_ry4IUht~IiW2VCIqt271`?e+|hA>7hVN1z_cXCTSyGO^zf?f`GjhHWOu0npi?T?JK<Oz9B$$ii~Lw27+^?%)BWa|7tp@QKu2NzXIFV343+6{#QG<DJ7PHPMQ-a&SE|lk#vpx)A{bs+=`84cU0Rgw@0Us0*Pjxp*LstCO$ApytofssGhA9J?SrQ`V%V5h_wFB!aj{AvKMo$4tV5P!BQ@K+PBSk2y-f_X?Z?Ku}kjPUaSk(A>n$ww~O=I##H<3$*U6T*3JzX<2I&rPtE>Fl-zlPJouoNNx#IW)f4!`91da%FO$7uxL&Q+U)t&-NJE`n8hi^vBvWD4Z{_Mmly1vME5#%=Djf;3aRWYE$Q%BW>&1Y0sq&BVM9QY8AdHeh@c-W%J*}YH`#sSGIjzXw3(PAe{B6P=LjN|z7vO3&ny*`vMl9+*}sypb1`J;cggd)2w%l)zMUjr5ityW2-Z+-93x7;EZ-exVd1>n0p5V|r`i#C7L_HkgPL&k6#InahLtSqDciPNX@t+mM_PrJaqS9Ku#FaY_Nl_fM*4$XwVYAYyo4p){3FTRVwvVMbiyEMUTJZ6tlQo>lsTakfK?%LCleSp^E$inOdvUNINy(LY>fsVX8s&9O5-@;2LT9xv$;G~hCLYU*Vw;~b?%djhQONI*H8^n<i-FeVaiiINvlYF6dsVA(CM~+lhj!c+`2dLwpdq2Tf_>jvhb}pG#O4|!Gg27IwpuyOB~6ql$1D1;Q$iz$`pJF%L4O}f^F7O`iDi%BZcCT<#lk!FKb_aD;;P#>w>GYw1-Xa{}DXb#*0`O1;6M6=+J0;qCfyyMz@u-$u}c&FFl)u?)u4@i=3&CyeUhPyAm=>E`6<o&C^+|EEOoF0!)&#^Y^-tqe$oShcM?2Bb>k$fGULkz;wk1il*0c4+kBzAxBWTDv-cq=EpysSv#_m36$^ihf$q}q@!1}`Pf!3BmVv7Vi5tXYxbfh0477oGrS`zpay*1NmYx-c<G3oR(IuCYbe|yvtf1IQe<YMB2Xh|4p2?BE$meM_G^`DP3H(zTqHdmWh#CfUt9PXKo*!_OX6q7-6$cpt!2htXdbCGzrcToUfTR90?$OeC;_WTrHml7QTc8?uO}TN0G`racyBeRvTCLJ0qh)S@e_N`SMY&*NyNu15>aq8P4g&BkVGip%I)Mc3r_^rG8rJ7Pht?^rSI>DjmSCU-RKusUfsu>2V)Z&(@-wwkEt)k{j`n0Qc~Esh9(J%{se1(en{-ckQE&VLTB8muNIzvCMU~dBdvC3d>)kadEx@-z`*41jlk^$%iEyKw(N9PY200Wj-_hfJiiuaR5{~mR@kX{2iW4f_?b(Sv8qA=-#L9%WW{CIzdVtBeQ2VmYht!u@Ohu<+dbPlmHhKNdo5~EF*t83@?-GpTXH7Jq^3<mx1OU3n(-!BSprtTS8(@JA={Z!jI8aTXMB=GqOVUCaEk)#&2f2QaKsvvf-!Nd&lPQeT1K+q?|iW7QyBZLk*2Zp<rI}8#emIZxQ`A1=paPj1oHgRKWE)*mV3nG)WGqnXzq>QnKhU{(rhSwNfk6K2GpO-G`mwh8q#?1$B#*F1X)4#r*65FQ7#EuRK1WoP_!~{yjfcA{oahvFY;Im2#DCtunFF{WKP!b%Au5Oq^nRN9V1IRD<Se7%ggOu?eUJ=v&YR984XoM{y>gvh%Eb|A?Dc<hWr|zW@+qo#RgE2U!E)bbiZhW1?ne(^{F<|b4cQn;rqr;>@29-&+E>(S*){t@<{LXZzFVY;{oJH0;QUxNiy+l51Z1du+e1YLf8t+AlObGWPj(fGwNSzoHO!YA6y7#puH78|HCU~W{e}%tQFA{CEZZA={WPgRDSI8K3(z4NH6MQp+*DX71_YQDXnx99H<<yy5z}EakJi@IqtC!`uYPz6ma4c0#&L5--9EvdWLra8PW(yi#l*Ch1{E(y!V#$x@hu4tA7kF7qT6YzqR?L=k6_IbrlH{l)s;~ezlJ)w!iW}df<JwcqSi=)>yy3TIy<`J{aAO7=6fQe-oS|wT8M8?Kx=aV4c4SS`gx+bJQ>xz=LK;y(<z)9nRXAM>$SB;1v<-JyeH)Xtnqa1`I=hS8+7t%7st-7#hzQW(jPXg$u050r(C|sWOQ(P^gQozN^tB+1!@Q0>WPaE)fI5-M!D;(&UOQQdhi-xaGA436|ODLp95|`cnN5Jq9o+vQyRe<ovrCEEiucJdSw!zeMcOeI9|eGJOzN=JV0^JEgCclsWkpJ#K*hr#$x|C3QO}?eeskS0H=Ln|}K4m{QxV)coIS51tE~ooyEdUmH!xWKE=Hi)PxQW`zAG(Od#id*N3?-N1U9NU)Duhzk<KcPwyMFv=^{-Hw*jgJ4=IY7B2lpLp(R)}bM!ACPbx>6co#0!6k{YZ(>sP1TrSVcO#GgdXDRd{Q^Nq$yi3TY?b&IB|@snu#ikF$qwPr?Hde#i!9-F@+EXz+fTXMKpMJ;C}`y+rxh%_%tZ#$kbCP#Nw4{#t!W}%zPnizvz_0r+*)ab90*<&eXAPCO_xy1Wy(){f17MpwFDpwr7f>hiP~v|IrK@n;cqoKZky1)sORi8a~XlCf3VyJCybLP!7`dts^d#YArrJF!-`0zeM1m#p4d-Uw=xY9xT=0S7}6&G~s(X<C4h4)5mK6*3M+l=P@WfM;&~#^1(}U5i9J%v$<osd+jQpsMJIB^<qfZTda)F!jgRR&F7&?EN;J+#PwkB$Y2x&*EdfaT7qds#d90q_Np&w*o5eb=}<n~)X#lN)~c1`;=_y|rxHi>$VK6*0|?ih!WHJ2O4;9ATks6{@P3|4kyx4|8!}doW7w(UjHTN}YjC79D0_{o_RgP3Ei4<1&e8p$kS6E*)UbM99&w&ox}YM3-q?v39r$|CvFYX(>A{xd{5&uNV7T-d&ykzHNYSA#PG~8Z|NO$sS6P||1wANja9j#X`LzAdTNV{&<)hMlG+>wD(%o$AdAsUTz3e?)ld5z)&9`U_zIMDXI0E_7jEOza!O;648Hp*GCao3Q@E0|3!oWWg>xL@W0<K;ZDXWOME#0IxpcKZR-<?_At6J=?N><k1(ow5ri?w8=k&wIe87P(BEes@g&sfoU!nYICJ>m&WQ~VT_DhQYgf&joyJ(88{{#I!J!N(yYK=pP!{MFQ?F4CLiNa=$9Ufg-b9B#j5@9Z$$2)+j*F1@s3dB%-x+bWN?aD6^+QZt=Re;GF4Ad*5$U7p<M?Fb>I<oXodvK}x5aEJvDDCDm*IKw46ug=+R)Xw5mFs2<o(XiML!UU#hm7H&27SMtJ4xml4xGrtMu&$#67|<!b9*8hnwaR=MoVPFcI+#?JIXRYU4|lR&!RVva2fNBV#}N<t|1JqJ&)mJgx8nwzxurDFdZ4xZaXI9n*l^m?RbaKLyjyCH43S<HYJolq+wb+}t3>tItwzk8jNR;%&1}|fN6R&SX+)+TlMd#>6&pP&Wdu@jD%s1*VYYvV(f)yxHOZ`E!+!3!m3!G^)eP^Bly~!v8F|{N;YIFaDHS;C1v?Y5!DH#fXw(dwBo86A*iQ@!#z}y>#)!A~Zoo9>yV!~cT5GGv$21A|s(6`LSsRd|wXC}qfJcJ9`-Wu&T3hivHb^93VH{z(sLeTZMoO%Fu?0g`Ql5FC@L9}=h#zS%3P2LX_UQagi7@K<U^Tt1=cJZ{rR);bY4hP{>a{qMm?~C^C}gBU<OFB;E7S%c32|o2%QMpb{tWV-Py>?lV>uu(5vwOHy(7eN3D(1U-*u<A6gbqEfr}u}jMxWBt^X3l%wR97xtHFmG&?M)6pOqIYhYrBVd=ULc4)XorvS|XndIHaa@TL59}QS)ba$O2ALc}6<iTo1Jk$zSDA(L3x^8k2*(Q^qS2LLT)~h?wTT;NV8?L8(-RNeVj4k7~mKM}!YrV%@=aw|E_5hbKFC(J>u~XJ<bloWMro`s`p4ci!Z?(HpW-78>EKpxiKgTuAy(WmMbC(xa`puURVP>zYrWE{m1qj^6j%9>Olal-Uc}n%F_0ER54g-KExl(cUrnz&4{@^vGG3}oVJsX6g3YB}Ns;g@XSFw0iZU_)YJAz602C2WoUexFy|DO{$iN@+*GyD~YXwkiScj-2`FEZatj-4055W=vYj>@`<eT+t%%~}wTXJ;w2%4}eFKlk9_;`wSzEcgq1z}O_u^FvCqATJwV#MQ`677ki_jyGapcQC{3P{mtN+pH`p+Xq@Jkw^Bv9$Z)2Rjih3y54Y$mvE}%P98*xcJ<-luflIs!e~D4T#uT1-;NQ{o1n4JhZ;<{`42ow2s@14o<3Yzs=YGnQ&j}BL$O5^Wcq4nRI*G@_;IJvjpLJN(HkmC$6(e99RQZ&e1=UL&riMdceD};tFp+ONOH)A$L6E9&y-Q`Wooe02TYw}PE4==Ww-7&HJR3jvP^iU#bCfwAf>YxAVHGeqeW;9u!%g2_qP}9U9_eH02(?_Y)XsN57N$coLT4{=nET;YM1v^@tHYvjxnk>XQrd3qdOaqdO{XgzxCaBNp!6r0YJ5H02G!{%1H@Yz3tI{y;srn23}hnmXc)_$n<7!<>DIGBN_UW4%HwztvfNDP-bRKX(tMot?%aO8}pMocy`P$-LDi|t*9oUkdSW4Ua3XJ6j27|YDN(5EiYmVLr&nZx7P0egxZ{!DLP4>-P9~I46bxiDiJUI?MQH>82;d!IFDc%y2t~6HXp@kCQbKemC<qvnK~i_^g$}ed0$lX>Ujl3*~WZEss}s5b$Iz56(qiygIvw+NC^&EFR>NPYP17@`s3?{<@KVh*opRzf@GW6F%Q3n+pT2oR#9ss6{C(XFz!b<@Yej`fGjs3p#t1RmXov%u}f4ue@NGfD(Wbge|MC@z;PSO{@Ayvu#2>RG_;l%i*Xm%lVq@>8K(1}<G;WYU<nl)>>PenkoV&4+h(1AVb+~O42~<SbdBEG+TV0|T@h`z^V5)1l7$Tq*LWDa@et`A274ZnlmS8S`l?`(VPp$`U3@`M17A_QC}%nsWFXD>zhSX;EmS7+_|0v_DA}gLZjx$+tCv>q&t-0pGJ|Nh-4EReI&?D&IhsGwwE4ugM9Z~D7Qnmd(Be|DF$xdrIEGheD6^{z-TCrY%q;AcYV7Ip<7~-cfi>_6q-n!5Ex#OC(elvL#bTRu&&vG>-IW72xS1IEBLf*et{V3S5bbtSprTem{1<jIGmDz}`eykQ))#vN*#6>;L^=ZwpnlXIW<Q<7P2U%OJ&R*&5)B1*4bMWHAx*}dF5<l$x(Ru2FWW>DL<3^wn*qgeHm6-aK>M*8XU?HYSCD<Zfc>Gca=Zeqa-Z><1fTbaQ%-DxY$W!NWtyUldPYpcqE*=sELuV0{B=?i*iT(3;NP44$0>~!;oYc)3u<J!PV3w49cTas>SsUX29NDXFT!#&Dtki*`02r&D>&bQ!`ge*r~(JM+g}3ev2cP8%4~IQZ8`<Kh&!8?m`W4g2(`b}viT_{9vSpt3*fleK@pmfT*NTw6jVQX$57MIZtgG7udlss3MMWt6IJ~j(#Tuie&wbL=oY}iP9k^H6h4TavJ_FCh(=#k%Baf-lTBT=ZVWZ_P>%EQFsYSp9<}P^q0L@gin;Q&x#xjZP(k1mdkIB~Ji5PE5t&q%lo<PG`Z#M|oA0Q2F3mVvUHNiNRyu~hcjHRB3~2?@`64mLAW1WriP*Cr_AZ7lHpz=S#oclr74%(JQmpMmvU2bxx@@>U??xB(QOroPJQMh;lz9ehdnJ`VD{|1f`n?zEj!8UOIRRb&y&*CNe#v&#8(Ih5_qx8C0W8m+Io-TVsI3UJBTKeruK+S82<Cy1D2DzEkk=*Cds0e=(Tiy{B_0hrw1A8cmA3a**D*6#I5~|rA;mu`n*dvaAejry$0YN&B3}EZbkB=z@$(Gg@jHss%@e0)sL<G0O*b(<h5!Hn+JDOKpq={<00H(mpi%$;MLwLfvBYQl0ssI200dcD'
import struct
triples = list(struct.iter_unpack("<Hqi",lzma.decompress(base64.b85decode(ORBITDATA))))
TRIAD_ORBITS = {s:t for s,t,u in triples}
TRANSFER = [u for s,t,u in triples]
require(len(triples)==len(TRIAD_ORBITS)==752,"orbit count")
TRIAD_MAPS = ((0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11), (1, 0, 8, 7, 6, 5, 4, 3, 2, 9, 11, 10), (3, 4, 5, 6, 7, 8, 0, 1, 2, 10, 11, 9), (7, 6, 5, 4, 3, 2, 1, 0, 8, 11, 10, 9), (6, 7, 8, 0, 1, 2, 3, 4, 5, 11, 9, 10), (4, 3, 2, 1, 0, 8, 7, 6, 5, 10, 9, 11))
BY_RING = dict(zip(TRIAD_ORBITS,TRANSFER,strict=True))
def triangle_score(s,source=TRIAD_ORBITS):
    k = min(sum(1<<j for i,j in enumerate(row) if (s>>i)&1) for row in TRIAD_MAPS)
    return source[k]
CORRECTION = [triangle_score(s) for s in range(4096)]


def canonical(points):
    images=[]
    for i in range(6):
        for v in (points,[(y,x) for x,y in points]):
            a,b=min(v)
            images.append(tuple(sorted((x-a,y-b) for x,y in v)))
        points=[(-y,x+y) for x,y in points]
    return min(images)
def signature(mask):
    return canonical([p for i,p in enumerate(BOX) if (mask>>i)&1])
# SPDX-License-Identifier: Apache-2.0
def verify_cancellation():
    values = list(CORRECTION)
    require(len(values)==4096 and all(type(x)==int for x in values) and values[0]==0,
            "local scores")
    for j in range(12):
        for s in range(4096):
            if (s>>j)&1:
                values[s] -= values[s^(1<<j)]
    sums = {}
    for s in range(1,4096):
        t = signature(s)
        sums[t] = sums.get(t,0)+values[s]
    require(len(sums)==521 and not any(sums.values()),"cancellation")


ITEMS = [triangle_score(s,BY_RING) for s in range(4096)]

# SPDX-License-Identifier: Apache-2.0
# A local comparison of sums over the eight fillings of each exceptional face.
SPOTS = [(0, 4, -1), (0, 6, 1), (1, 9, -1), (1, 12, -1), (1, 16, -1), (2, 3, 1), (3, 1, -1), (3, 13, 1), (4, 4, 1), (4, 9, -1), (4, 16, -1), (5, 10, 1), (6, 6, -1), (6, 17, -1), (7, 1, -1), (7, 8, -1), (7, 12, -1), (8, 3, 1), (8, 14, 1), (9, 0, 1), (9, 5, 1), (9, 9, 1), (10, 12, -1), (10, 16, -1), (11, 1, 1), (12, 7, -1), (12, 13, -1), (13, 2, 1), (13, 10, -1), (13, 15, -1), (14, 11, 1), (14, 17, -1), (15, 6, -1), (16, 0, -1), (16, 3, -1), (16, 9, -1), (16, 13, -1), (17, 15, -1)]
ROOTS = (1000106487492489269709, 999893523845889391432)

def classes_on_ring(rim):
    # Nine positions in cyclic order. Each nonempty filling touches some runs
    # or is irrelevant to animals having at least one exterior site.
    runs = []
    pos = 0 if rim==511 else next(j for j in range(9) if not rim>>j&1)
    live = False
    for t in range(9):
        j = (pos+t)%9
        if rim>>j&1:
            if not live:
                runs.append(0)
            runs[-1] |= 1<<j
            live = True
        else:
            live = False
    return runs


# SPDX-License-Identifier: Apache-2.0
# Physical cliques meeting one of many disjoint triples.
def local_price(points):
    tags = []
    tiles = set()
    for x,y in points:
        r,i = divmod(x,18)
        t,j = divmod(y,18)
        if i+j<18:
            u = role(("U",i,j,17-i-j))
        else:
            u = role(("D",17-i,17-j,i+j-18))
        tags.append(u)
        tiles.add((r,t,u[0]))
    us = [q[2] for q in tags if q[0]=="U"]
    ds = [q[2] for q in tags if q[0]=="D"]
    if len(tiles)==1:
        key = tuple(sorted(tags))
    elif not ds:
        price = Fraction(WEIGHTS["q",],D)/ENTRY
        if len(points)==2:
            return price
        return 3*ENTRY*(ENTRY-RHO)/(RHO*(1-RHO)*price)
    elif len(points)==2:
        key = ("z",sum(us+ds))
    elif len(tiles)==3:
        key = ("c",)
    elif len(us)==2:
        key = ("up",ds[0])
    else:
        key = ("down",us[0]-1)
    return Fraction(WEIGHTS[key],D)


def portions(points):
    fees = [1]*4096
    items = 0
    for d in (1,2,3):
        for row in combinations(range(12),d):
            if row[-1]<9 or any(not next_to(BOX[i],BOX[j]) for i,j in combinations(row,2)):
                continue
            x = local_price([points[i] for i in row])
            mask = sum(1<<j for j in row)
            a,b = x.numerator,x.denominator
            fees = [v*(a if k&mask==mask else b) for k,v in enumerate(fees)]
            items += 1
    require(items==31,"all incident factors")
    return fees


def slots():
    # Orbit size is not used. All six triangle permutations are counted.
    def diagram(x,y,d):
        return [(-x-d*i,-y-d*j) for i,j in BOX]
    used = set()
    for a,b,d in [(0,0,1)]+SPOTS:
        require(d in (-1,1) and 0<=a<18 and 0<=b<18,"patch coordinates")
        points = diagram(a,b,d)
        v = {(x%18,y%18) for x,y in points[9:]}
        require(not used&v and len(v)==3,"disjoint centres")
        used |= v
    for a,b,d in [(0,0,1)]+SPOTS:
        points = diagram(a,b,d)
        require(not used&{(x%18,y%18) for x,y in points[:9]},"fixed rings")
        yield points


def cap_power(x):
    # Upper bound for gamma^(x/500).
    p = 10**21
    step = ROOTS[x<0]
    t = abs(x)
    w = p
    while t:
        if t&1:
            w = (w*step+p-1)//p
        t //= 2
        step = (step*step+p-1)//p
    return w


ETA = Fraction('1.15')
RATE = 3937

MATCH = True
SIGMA = Fraction('1.54')
OMEGA = Fraction('1.17058')
ELL = Fraction('263611/250000')
# SPDX-License-Identifier: Apache-2.0
"""A local criterion for preserving the parity of winding about the central face."""
def parities(s):
    # Reachability in the graph with parity of crossings of the ray y=1/3, x>1/3.
    rad = []
    for i,(x,y) in enumerate(BOX):
        edges = []
        for j,(u,v) in enumerate(BOX):
            if s>>j&1 and next_to((x,y),(u,v)):
                flag = ((y<=0<v and 2*x+u>1) or (v<=0<y and 2*u+x>1))
                edges.append((j,flag))
        rad.append(edges)
    pairs = 0
    for i in range(9):
        if not s>>i&1:
            continue
        z = [(i,0)]
        seen = set(z)
        for j,b in z:
            if j<9:
                pairs |= 1<<(18*i+2*j+b)
            for k,t in rad[j]:
                r = k,b^t
                if r not in seen:
                    seen.add(r)
                    z.append(r)
    return pairs



# SPDX-License-Identifier: Apache-2.0
PEEL = True
QUOTIENT = 11

def protected_factors(fees,extra,groups,z,bot,top,p):
    require(1<ELL<=OMEGA<=SIGMA<=Fraction(8,3) and ELL<=ETA<=SIGMA,"prices")
    require(2*SIGMA*Fraction(WEIGHTS["q",],D)<=ENTRY,"link reserve")
    require(all(SIGMA**min(3,c-1)*OMEGA**max(0,c-4)<=c for c in range(1,12)),"component reserve")
    require(0<RATE<12*UNIT and GAMMA**(2*RATE)<=ETA**(3*UNIT) and ELL**58>=ETA**SPAN,"rank rate")
    rec = [parities(s) for s in range(4096)]
    f = [p]*4096
    for rows in groups:
        Z = sum(z[k] for w,k in rows)
        P = sum(fees[w]*bot[k]*extra[w] for w,k in rows)
        for w,k in rows:
            same = [(v,j) for v,j in rows if j!=3 and extra[v]==p**3 and rec[v]==rec[w]]
            C = sum(fees[v]*bot[j]*extra[v] for v,j in same)
            R = sum(z[j] for v,j in same)
            if (w,k) not in same:
                C,R = 0,1
            A = Fraction(P,Z)
            B = min(A,Fraction(C,R))
            mass = min(A,(A+(SIGMA-1)*B)/ETA,(A+(OMEGA-1)*B)/ELL)
            f[w] = mass.numerator*z[k]//(mass.denominator*p**2*fees[w]*top[k])
    return f



SHELL = True
LINKED = True
MOVES = [[0, 1, -1, 1], [1, 0, -1, 2], [1, 1, -1, 0], [1, 17, 1, 1], [0, 1, 1, 2], [17, 0, 1, 0], [1, 0, 1, 1], [17, 1, 1, 2], [0, 17, 1, 0], [1, 15, 1, 1], [15, 2, 1, 0], [2, 1, 1, 2], [4, 15, 1, 1], [17, 4, 1, 2], [2, 17, -1, 2], [17, 1, -1, 1], [1, 2, -1, 0], [17, 17, 1, 0], [2, 17, 1, 1], [17, 2, 1, 2], [3, 0, 1, 1], [15, 3, 1, 2], [0, 15, 1, 0], [15, 17, 1, 0], [12, 12, 1, 1], [11, 12, 1, 0], [10, 15, 1, 1], [15, 4, -1, 1], [4, 1, -1, 0], [1, 15, -1, 2], [15, 11, -1, 2], [15, 12, -1, 0], [15, 0, 1, 2], [3, 15, 1, 0], [0, 3, 1, 1], [16, 4, -1, 0], [0, 16, -1, 1], [4, 0, -1, 2], [0, 9, 1, 2], [10, 11, 1, 1], [14, 6, 1, 2], [6, 16, -1, 2], [13, 3, -1, 1], [7, 7, -1, 2], [7, 7, -1, 1], [17, 16, -1, 1], [12, 9, 1, 0], [12, 15, 1, 2], [16, 6, -1, 0], [3, 2, 1, 1], [2, 13, 1, 0], [13, 12, 1, 2], [3, 13, -1, 2], [4, 5, 1, 2], [10, 5, -1, 2], [5, 4, 1, 1], [3, 9, 1, 2], [3, 3, 1, 2], [7, 13, -1, 0], [13, 3, 1, 2], [16, 14, 1, 0], [0, 10, -1, 1], [5, 16, -1, 0], [9, 12, 1, 2], [9, 15, 1, 0], [15, 8, 1, 0], [6, 10, -1, 2], [12, 3, 1, 2], [3, 3, 1, 1], [10, 6, -1, 0], [17, 5, -1, 1], [4, 6, -1, 1], [6, 4, -1, 2], [10, 0, 1, 1], [1, 6, -1, 2], [13, 12, -1, 2], [15, 13, 1, 2], [7, 0, -1, 2], [12, 1, 1, 1], [1, 2, 1, 2], [2, 15, 1, 1], [11, 15, 1, 2], [15, 1, 1, 0], [4, 13, -1, 2], [11, 10, 1, 0], [8, 4, 1, 2], [3, 6, 1, 2], [6, 12, 1, 2], [8, 8, -1, 0], [9, 1, -1, 1], [10, 9, -1, 2], [0, 11, 1, 0], [6, 1, 1, 2], [15, 11, 1, 1], [11, 6, 1, 0], [6, 8, -1, 1], [6, 16, 1, 1], [9, 10, -1, 1], [10, 4, 1, 1], [15, 7, -1, 0], [4, 9, 1, 2], [2, 0, -1, 0], [12, 8, 1, 0], [13, 16, -1, 0], [8, 17, -1, 0], [1, 11, 1, 1], [17, 2, -1, 1], [8, 13, -1, 2], [2, 1, -1, 0], [0, 2, -1, 1], [0, 0, -1, 2], [5, 11, -1, 1], [1, 7, -1, 0], [3, 2, -1, 0], [7, 16, -1, 2], [4, 7, -1, 0], [3, 14, 1, 1], [15, 10, 1, 1], [1, 3, 1, 2], [1, 6, 1, 1], [1, 15, 1, 0], [15, 3, -1, 1], [10, 1, -1, 0], [15, 17, -1, 2], [7, 5, 1, 0], [1, 17, -1, 2], [9, 6, 1, 2], [17, 4, 1, 0], [14, 1, 1, 0], [4, 15, 1, 2], [16, 8, 1, 1], [15, 2, 1, 2], [2, 1, 1, 1], [6, 3, 1, 1], [10, 10, -1, 0], [1, 8, 1, 1], [16, 12, 1, 1], [3, 0, 1, 0], [8, 1, -1, 2], [12, 1, -1, 2], [6, 9, 1, 1], [15, 3, 1, 1], [8, 10, 1, 2], [17, 10, -1, 2], [10, 0, -1, 2], [1, 10, -1, 0], [15, 17, 1, 1], [10, 9, 1, 1], [17, 17, -1, 2], [14, 6, 1, 0], [10, 15, 1, 0], [1, 1, 1, 2], [0, 3, -1, 1], [11, 9, -1, 2], [9, 13, -1, 1], [6, 4, 1, 1], [2, 15, -1, 2], [0, 15, 1, 2], [1, 16, 1, 1], [0, 10, -1, 2], [15, 0, 1, 0], [16, 17, -1, 2], [3, 17, -1, 0], [16, 14, 1, 1], [13, 13, -1, 0], [7, 2, -1, 0], [11, 0, -1, 2], [12, 12, 1, 2], [11, 2, -1, 1], [3, 7, 1, 2], [17, 4, 1, 2], [17, 4, 1, 1], [3, 0, 1, 1], [11, 7, -1, 1], [15, 3, 1, 2], [15, 3, 1, 0], [16, 15, -1, 1], [8, 6, 1, 2], [4, 15, 1, 1], [4, 15, 1, 0], [6, 16, -1, 0], [10, 15, 1, 2], [7, 11, -1, 2], [0, 7, -1, 1], [12, 9, 1, 2], [0, 3, 1, 2], [10, 11, 1, 2], [3, 15, 1, 1], [16, 1, 1, 0], [2, 13, 1, 1], [3, 3, 1, 0], [7, 0, -1, 1], [3, 0, 1, 2], [3, 4, -1, 0], [12, 3, 1, 1]]
# SPDX-License-Identifier: Apache-2.0
def site_moves(old,groups,p,lo,hi):
    def residues(P):
        return [(x%N,y%N) for x,y in P]
    good = {0}|{s for rows in groups for s,k in rows}
    # A vertex on the outer shell may never be changed after it
    # becomes reachable when tracing the moves in reverse order.
    def radius(x,y):
        return max(abs(x),abs(y),abs(x+y))
    bad = defaultdict(set)
    for i,j in old[0][0][9:]:
        for u,v in it.product(range(-14,15),repeat=2):
            if radius(u,v)!=14:
                continue
            for r,s in DIR:
                if radius(u+r,v+s)==13:
                    bad[(i+u)%N,(j+v)%N].add(((i+u+r)%N,(j+v+s)%N))
    previous = set()
    maps = {}
    ring = [BOX.index(v) for v in DIR]
    require(len(set(ring))==6 and BOX[9]==(0,0),"site star")
    for x,y,d,j in MOVES:
        require(d in (-1,1) and 0<=j<3,"change of centre")
        perm = next(m for m in TRIAD_MAPS if m[9]==j+9)
        P = [(-x-d*BOX[i][0],-y-d*BOX[i][1]) for i in perm]
        B = residues(P)
        b = B[9]
        require(len(set(B))==12 and b not in previous and b not in residues(old[0][0])[9:],"eligible site")
        previous.update(bad[b])
        items = []
        for k in range(3):
            for r in combinations(ring,k):
                if k==2 and not next_to(P[r[0]],P[r[1]]):
                    continue
                items.append((sum(1<<l for l in r),local_price([P[i] for i in (9,)+r])))
        require(len(items)==13,"star factors")
        rates = {}
        for mask in range(1,64):
            if (mask&~((mask>>1)|((mask&1)<<5))).bit_count()>1:
                continue
            h = sum(1<<k for j0,k in enumerate(ring) if mask>>j0&1)
            w = prod(f for m,f in items if h&m==m)
            rates[h] = w.numerator*lo,w.denominator*10**8,w.numerator*hi,w.denominator*10**8
        tables = []
        for block,A in old:
            u = residues(block)
            if b not in u:
                continue
            bit = 1<<u.index(b)
            inter = [(i,B.index(q)) for i,q in enumerate(u) if q in B and q!=b]
            key = sum(1<<j0 for i,j0 in inter)
            k = bit,tuple(inter)
            if k not in maps:
                maps[k] = [(s,s|bit,sum(1<<t for i,t in inter if s>>i&1))
                           for s in good if not s&bit and s|bit in good]
            bounds = {}
            for q,v,h in maps[k]:
                n,r = A[v],A[q]
                if h not in bounds:
                    bounds[h] = [n,r,n,r]
                else:
                    z = bounds[h]
                    if n*z[1]<r*z[0]:
                        z[0],z[1] = n,r
                    if n*z[3]>r*z[2]:
                        z[2],z[3] = n,r
            tables.append((key,bounds))
        f = [p]*4096
        star = sum(1<<k for k in ring)
        for t in range(4096):
            if t&512 or t&star not in rates:
                continue
            a,r,c,v = rates[t&star]
            for m,tab in tables:
                if t&m not in tab:
                    break
                n,l,g,w = tab[t&m]
                a *= n
                r *= l
                c *= g
                v *= w
            else:
                if c*100<v*19:
                    a,r = c,v
                elif a*100<=r*19:
                    continue
                j0 = p*(a+r)
                f[t] = j0*100//(119*r)
                f[t|512] = j0*19//(119*a)
        require(min(f)>0,"one-site factors")
        old.append((P,f))
        yield f



def check_redistribution(values):
    require(N==18 and len(values)==4096 and values[0]==0,"window data")
    require(all(type(x)==int and abs(x)<5000000 for x in values),"exponent range")
    for x,t in zip(ROOTS,(GAMMA,1/GAMMA),strict=True):
        require(x>0 and Fraction(x,10**21)**500>=t,"power cap")
    p = 10**12
    gain = 1017905383728
    require(Fraction(gain,p)**3<=GAMMA,"lower rhombus factor")
    lo,hi = 100000143,100000151
    for m,r in ((171,U_MARGIN),(153,D_MARGIN)):
        require(Fraction(lo,10**8)**m*(1-r)<=1<=Fraction(hi,10**8)**m*(1-r),"site increase")
    bot = [lo**i*10**(8*(3-i)) for i in range(4)]
    top = [hi**i*10**(8*(3-i)) for i in range(4)]
    z = [19**i*100**(3-i) for i in range(4)]
    adj = [sum(1<<j for j,t in enumerate(BOX[:9]) if next_to(t,v)) for v in CENTRES]
    corners = sum(1<<j for j in range(9) if sum(m>>j&1 for m in adj)==2)
    require(corners.bit_count()==3 and BETA==Fraction(438,100),"retained bonuses")
    require(all(next_to(BOX[i],BOX[j])==((i-j)%9 in (1,8)) for i in range(9) for j in range(i)),"ring")
    extra = [p**3]*4096
    groups = []
    for rim in range(1,512):
        runs = classes_on_ring(rim)
        part = defaultdict(list)
        for word in range(8):
            w = rim|(word<<9)
            near = 0
            for i,m in enumerate(adj):
                if word>>i&1:
                    near |= m
            hits = tuple(r for r in runs if r&near)
            if word and not hits:
                continue
            key = hits if len(hits)>=2 else ()
            if word==7:
                t = (rim&corners).bit_count()
                extra[w] = gain**t*p**(3-t)
            elif all(word>>i&1 or m&rim==m for i,m in enumerate(adj)):
                extra[w] = p**3*438//100
            part[key].append((w,word.bit_count()))
        groups.extend(part.values())
    require(len(groups)==1429,"all classes")
    acc = [1]*4096
    count = 0
    old = []
    for i,points in enumerate(slots()):
        fees = portions(points)
        count += 1
        factor = [p]*4096 if i else protected_factors(fees,extra,groups,z,bot,top,p)
        for rows in (groups if i else ()):
            if i and len(rows)==1:
                continue
            total = sum(fees[w]*bot[k]*(p**3 if i else extra[w]) for w,k in rows)
            den = sum(z[k] for w,k in rows)*p**2
            for w,k in rows:
                factor[w] = total*z[k]//(den*fees[w]*top[k])
        require(min(factor)>0,"positive redistribution")
        acc = [a*v for a,v in zip(acc,factor,strict=True)]
        old.append((points,factor))
    for factor in site_moves(old,groups,p,lo,hi):
        count += 1
        acc = [a*v for a,v in zip(acc,factor,strict=True)]
    den = p**(6*count)
    for s in TRIAD_ORBITS:
        orbit = [sum(1<<j for i,j in enumerate(row) if s>>i&1) for row in TRIAD_MAPS]
        require(len(orbit)==6 and all(values[w]==values[s] for w in orbit),"scores")
        require(cap_power(values[s])*den<=10**21*prod(acc[w] for w in orbit),"patch budget")
    print("verified classes",len(groups),"patches and site changes",count,"exponents",min(values),max(values),flush=True)



def score_values(M):
    require(M>0 and EULER>0 and SCALE>0,"local constants")
    M *= UNIT
    joint = pairs()
    for s,stars in enumerate(all_stars()):
        v = 6*M*CORRECTION[s]+18*(M//UNIT)*SCALE*ITEMS[s]
        if s==511:
            v += 36*M*EULER-36*(SPAN-13)*(M//UNIT)*RATE*SCALE
        for rim,centres in joint:
            if s&rim==rim-centres:
                v += 18*M*EULER-18*(SPAN-10)*(M//UNIT)*RATE*SCALE
        for c,t in stars:
            e = sum(t)
            h = sum(t[i]*t[i-1] for i in range(6))
            m = sum(t[i]*t[i-1]*t[i-2] for i in range(6))
            if c:
                v += SCALE*(36*M+(3*EDGE*e+2*FACE*h)*(M//UNIT)-6*972*HUNDRED*UNIT)-M*EULER*(3*e-6-2*h)
                v += (M//UNIT)*RATE*SCALE*(2*h+SPAN*(3*e-6-2*h))
            elif e==6:
                v += 6*M*EULER-6*(SPAN-6)*(M//UNIT)*RATE*SCALE
        yield v



import struct
MARKCODE = b'{Wp48S^xk9=GL@E0stWa761SMbT8$j;0wP7p<Ms~U;=^!3>QA~!ntu~3mK*@<aWsV@Rh6!LPiq44!>cQtdl=y8e!Kc{z`Bh=#)o*61c5$>K5+eS<Q6-HIwMaz}xUnE7=i~tT`{DI}D}4_!4vIFXs%x@p$3f0rsqJB+~J-kVF?s5BP`stUnB)Z_m$ZE}e6ENDas<87ux20$rK7=ZoCoT`z8;*LJ%c{&ugk$ZY{;Wct)ke%M}gY)S#ifKy;=Priutx=FluL}&ojb9Fv<VG#4s)6u|<!Oq~)O}R5Nv<~f3Quepb-C2C3&?V3S2zVo0DWQI0g7((*V-XyX@A4N|cefXD&%0uGGhSq(frm9!_ahR@Mk|TeXSdOk+gt>O64GJPG7$iUOyf5VhXzd=;bB;!0+QTQ@z#?DQRLNC>;sA7&@Kkj-J&`t&$T_mv%P9tG+FsGtdbaPVPe_Ik5x@$4z-+PD*jN|>p7@y?TX|#=y$Q`pO9#U!3^x#O$!gOdm3KAJDLPXKBA}OX=A}LqlOn0WpnyTC`)?2^b~kUGyARg6`30+w7#p}?awoR%eC>+6v^kv7lm_MWRhDcBHGd@lbJg-bdWaOn+BzvVA8n>4N?BzJb%@2Qvb;>AY^tuWE+kK$gWLD3%gSH*$rL56Wc50U^X?z|Jhtk-y4hv%Gv1@gP}ZM8-TF<r3qd>d0ac886TY%ck%roI&@L$S%kik84G%Y{VAfb^mVLRAx}D(bc)wv*LiU+p#UBFEsq~bb2@779e=WU30B=-j?c%cNL5pw;D?Z4xl-0)1uw5XI?e?2)KMcE5x4ia>ZS-gqo@8jgZ5^A>#h)aykPxxVwpjgUQpY%yVwxS<6eMC-K&*QDQ1@+o^n&miwI=u18&<eiCNk(b-WNgU1voA9i?)<fp(z9O^m?~%d^G{Me)5vY*5==TCEaJ{r0B!Cq&$XBn_<!pj9}zoR@obH^(k+mWobp!gaHsfEbs49iHga<BHH==)PG2{PSB4&OcO#i^_1td|34_doP#%8#T(!$dA6q2~{FyhELru=3;C*Ox-i(nC88U@ds4i$;VD^TyRN3ns!XaVdkj%nsxRU@UvnonxR~X$A3U_+ZF&<4U=kEhL`5>cSdH2cRKj##Exmrkc|{!8IMmM(#e$)%?w?SLZs!T!4_$65xRTY&7?0^<e0epyYNYaF}I5-*pKTYrSYT<ZXh8DqE2{9gR`;I?e;VNao)uy)XPFV0F$nIdr0$NnBy{lKo~Zb6|pH%-xK?J#N&mh95twO@4$z4aJcUsTEO=E{U3>>s90SH9XZ_5GOQq{_V}a!H+moK+byJrv3#nJPsj%bdR0nxJ(i*$0kL>;BCFA}t=N5-wHxIE{mCUHM$agoBu!7@J}@@~(#$H0d^_lN;ktxciw!7+$fetLs+P_3n@A7=q2)(YFx=|&2$JjzV|=-!J|V|R=Ln>p3Cke8*h_tbgU4^l7y;@9RUN9Yh8E)wfx!7Zul(V)`j+4Ugut0JXOBC(h%%^9#9WM2@}hi<8KFJ)v5$R9LR}oOKI^DK+BQvMxM?1hC==o|(QjfNa$3_7of$S6{OcXrryY!*KqxQDty6%!iq=7lcjO&;Vm2#^kie+W#;34`!IH>MTZCZ2!SAPgV(zNll#kU$XS8>Id-E&l5flV!>`JBzz!-gjEiXY8i~##*wE13Z_9OFsJgcW=xEDCy4mjGkPJ@cF%N2d<nS@M4MgO+aukg-|zip?iJg`w+zw7@dVT=6w*OQ3_i4Sfy5d4E38oye4l|%tOSkAL<#mxB%3;%jaM%V(@@+FVbZLb-48<CH7QE?*=AYGC1Ejs?_^R?m^EPVWJFaW%5KYW1obPiHRsdeHfxCz?(%cU%n(nGN%Gf#A=ZHU$3zH=?)9-8Sk9MbAf4+iOWQ}LDL^hQZz1vq4|p5=BJEw`TK-JJ2HwPzaGZyevp3%NhtGul0LG9_2jO6vwmBCcWd9TzrNT!?|;=@Y3`?!@Z?_5>Ka?W#<RsnMZ7rMBwkb&E@ETb|_aRt=!_Od7mUMw&joz?F$Dt<=}p?F!9}$~YQqkix9gQOPPle{?ZLE!sX7Ys16U;MmlglnK!wY2|j(76EE?7rArcv)%+{Q65FkUDsRVNn73zzt_|0N=E!_sffl%$@3O;bq*MKU{Oq*8`og|X6<jvyIe@4HXMT)=uiVY#I_(B!5f@100000zs^TDi6IUq00F%Xz!v}jG)uMevBYQl0ssI200dcD'
MARKS = list(struct.iter_unpack('<HHHHq',lzma.decompress(base64.b85decode(MARKCODE))))

# SPDX-License-Identifier: Apache-2.0
# Proven local identities with contacts in the exterior.
def rotations():
    pts = [(*p,1-sum(p)) for p in BOX]
    return {tuple(BOX.index((p[i],p[j])) for p in pts) for i,j in it.permutations(range(3),2)}


def move_mask(s,r):
    return sum(1<<j for i,j in enumerate(r) if s>>i&1)


def marked_rows(fill):
    require(set(TRIAD_MAPS)==rotations() and len(TRIAD_MAPS)==6,"window symmetries")
    maps = [[move_mask(s,r) for s in range(512)] for r in TRIAD_MAPS]
    reps = set()
    for key in outside_words():
        _,t = min((row[sum_mask(key)],tuple(sorted(row[k] for k in key))) for row in maps)
        reps.add(t)
    rows = defaultdict(list)
    for t in reps:
        h = sum_mask(t)
        z = fill(t)+int(len(t)==1)
        rows[h].append(z)
    require(len(reps)==8283,"exterior representatives")
    return rows


def sum_mask(terms):
    s = 0
    for v in terms:
        s |= v
    return s


def marked_fees():
    require(12*sum(abs(r[-1]) for r in MARKS)<2**62,"exact marked charges")
    values = np.zeros((512,4096),np.int64)
    words = np.arange(4096)
    for a,b,c,d,amt in MARKS:
        require(0<=a<4096 and 0<=c<4096 and 0<b<4096 and 0<d<4096,"patterns")
        def shape(m,t):
            return canonical([p for i,p in enumerate(BOX) if (m|t)>>i&1]
                             +[p for i,p in enumerate(BOX) if t>>i&1])
        require(not (a&b or c&d) and shape(a,b)==shape(c,d),"paired patterns")
        for r in TRIAD_MAPS:
            for m,t,v in ((a,b,amt),(c,d,-amt)):
                x,y = move_mask(m,r),move_mask(t,r)
                empty = sum(1<<i for i,p in enumerate(BOX)
                            if any(y>>j&1 and (p==q or next_to(p,q)) for j,q in enumerate(BOX)))
                require(not empty&x,"compatible marks")
                values[y&511,(words&(x|empty))==x] += v
    for j in range(9):
        u = values.reshape(-1,2,(1<<j)*4096)
        u[:,1] += u[:,0]
    return values


SPAN = 22
SHORT_HOLES = [[[1537, 2366, 259], 14, 4], [[1568, 2399, 112], 14, 2], [[1553, 2350, 315], 18, 4], [[1569, 2398, 371], 18, 1], [[3585, 510, 259], 17, 1], [[1570, 2397, 119], 18, 2], [[3588, 507, 14], 16, 4], [[1824, 2271, 497], 18, 2], [[1576, 2391, 124], 18, 6], [[1585, 2382, 379], 21, 1], [[3601, 494, 315], 21, 2], [[3617, 478, 371], 20, 1], [[1636, 2459, 254], 21, 1], [[3620, 475, 126], 19, 2], [[3593, 502, 287], 21, 1], [[1828, 2267, 511], 21, 2], [[1571, 2396, 375], 21, 1], [[3589, 506, 271], 20, 2], [[3587, 508, 263], 20, 4]]
# SPDX-License-Identifier: Apache-2.0
def deficits(M):
    require(19<SPAN<=22,"vacancy classes")
    def near(S):
        return {(x+a,y+b) for x,y in S for a,b in DIR}
    def mask(S):
        return sum(1<<j for j,z in enumerate(BOX) if z in S)
    def norm(S):
        a,b=min(S)
        return tuple(sorted((x-a,y-b) for x,y in S))
    fixed={((0,0),)}
    needed={}
    for t in range(2,7):
        fixed={norm(s+(u,)) for s in fixed for u in near(s)-set(s)}
        for s in fixed:
            d=len({frozenset(((x,y),(x+a,y+b),(x+i,y+j)))
                   for x,y in s for (a,b),(i,j) in zip(DIR,DIR[1:]+DIR[:1])})
            require(d>=(0,0,10,13,16,19,22)[t],"hole size")
            if t==3 and d==13:
                require(canonical(s)==canonical(CENTRES),"triangle")
            if 13<d<SPAN:
                key=canonical(s),d
                needed[key]=needed.get(key,0)+1
    out=[]
    for (m,o,h),d,g in SHORT_HOLES:
        S={z for j,z in enumerate(BOX) if m>>j&1}
        w=near(S)-S
        require(m==mask(S) and o==mask(w) and h==mask(near(w-set(BOX))),"mask")
        require(g*needed.pop((canonical(S),d))==12 and 36%g==0,"multiplicity")
        for r in TRIAD_MAPS:
            a,b,c=(move_mask(x,r) for x in (m,o,h))
            slots=[s for s in range(4096) if s&(a|b)==b]
            out.append((c,slots,M*RATE*SCALE*(36//g)*(SPAN-d)))
    require(not needed,"all small holes")
    return out



CUTCODE = b'{Wp48S^xk9=GL@E0stWa761SMbT8$j;2}>GDqR2oU<!fc2XHR6^6F=<+87C^!L@PCf0G->zK)(Xok#u1<39cLpccrB@w%G`wrPM|bO0O)e*(8p+cD{pP=bQMoM!BnZQM*%-edy|J&Qt(<I8e71Hg%lYblPtdu%mo*209Ku*gV+0PefXhBMl^vI|WJml^new-~E`uY^U8{6>x0hL*ZV_u(RxUrX8Ba!GVGKURlNgp)pxJc(Fa^~KORtTGVJ>*N;?;Q1%11<tQUGU8_|r!$lk*Ri4HW~Z@rwr>p0WD`n49R(WnH<{UK`V{>ol;Aia178dh@(9RS%~+vkBE;ccJ2rHd=9&HB2p;0j$SQfqy`t~q`=s_iwD(Bm^sOfVXX#mQn(&k7YzC{rY;`(W0@X&Ab3V$rOw#4AvC~Ao+<ThqkL|L>IQA5`;s1$6^pVXl*Hcqhw)Ss?_@b9eD?v`8Vm&Nq$HV0dw|5~&6;Q#^2v7kW7f0r!TR=7Dt4r9s^c=v&P{l_=VkS};o(Gjk)%6-B-g#<le4shT7$mHQFKv=O$Er{Wb1$<%%R=p@lXY2nge(kx_LTihc3k4m5K04n#&?pR`j$_y1v;e)pVSgS5ZUv!;(ku5Y1qG;0IKwkVX^IVv*j^m*77DCY?10Ek3`_!Y+mVq-`L)QkP$M<T{`Ynuofc}0st715H-QfDJG`9lZM;8^9?84I3Co%%3jw@MU^0CzZYMQnQSuxk!v1vvt9q0Xla4UY|cJ1dF6p`Uw%+!wK(zBm^z)j0<%@o>aax5J&)~sC#mmqJ=z26p5~v0KqYtSf}OAuQXESDJU2)V!17X%YqyuWu*BalvtlMpH|8wOvP_meailmF@X(01{-g2W2O((NN?WwaV&;R7;)VfGfroHYby`jCe`7lV3OWnZR%TH}yzcQ*&ehTE?Z~>EXczgaJo3MGnMHEOMYnbvBU_-JAX*!1T(!YicCp!x$Af7pkq*{Ikq%@^O_)r-Rg`CaHms=8j8)fH_suT<!n)^}9n|>Gcjpme<rOUmhpHhP0wby5^rOG6d3_9!Cct0JBs=Gs`^1iXUtb2$RK*g?xF=pA-8bHY7G{2~>3|`3OCHgXo7m|>LocTWL-hG>Nuejgp%ktyAkKYJI8oY1I5d~f7t*99Qs*%7)?1xN+F{jt9H#!XlKW{RFT`I3qx29?p3Y3Defsh(O>=dqw0z#4$#2gS?J2LXbawrr5VSNm3`eHB4Y5m003ZpNP~KHiK7!hF#xQiWB59FNG@J(RUWHu8UMKhO;y^li_fw%q3K!~jS4^hbPhkkzP@9W!UzAXyZubiNeIyPaR@Z*2XC`n6i^Tnl(20*tkYd@4(0gRL#(O6B;f-8DR29zUTIzDQ#Qg?9D{E&MGEN+z$zG^n2dgiV{&Pa#Rj+~FJv6`h1k<d?dRk}k>s5VN%SO@>KYF+V$ePPwqUn-X{uJdajAOjdE$5-XR9MP>kV1KH&X)qsp)CPZ!UVk^LAUHRb43vcJ599!<Ht5L2{-x5R=H96lQ=Twf|7F%c;xn6`};_47dQmDX~EZCaf;~^BvC~glyF9JsI|9Z!`d~Xv58B<i<by5K5)mnSTCz8e<<4Ry%Jmts^HvTQL@t%2RUUX<Mf<58<;M^T2P5{<9*^)3|+{EqgMjeu=$RL^iVF4x;@r~WY}5b+;hGTd*LJKT_{NN%Hj2lCkm2rL=HzL?8I2ep83Szff{}I@-L(8Lu!UC@>tdjV2M3S2z#kKpBXsaq-%Mr1RApRrr}J1Ich~PYC(J0(-Y<2@VTr4MYyaQIzuE<6#1-wl|niwZA*~)X=)3BV^YBtE*iG3>TPl@8<C{lE4mwSRj+B>G#~dDHOA|0hI=W$m}qzwnAY*|5Bw7eeoQwg0ajUi%!5I)3#+u^|9lKbGKZQn<~L^kp!L_9k7E;f<_cBwxd?PB(YbrR7cHIr&=$k_Muy^FluP$Rs_Xr9@5s0Rj8&(vsaZiazV#aJI=G{GRu-1QeBw7jwF6^kb>K%ojYNG&#*Y<n>*VzO*-{pR^b@m}4QI0*o({aB+~}yA?#5=6&m1|G4sP0weRjyQiH)WffmqnbF15YY5(S%uQ~9bgQq&E@8eV7GVJRBW`C^aYSG9bGMl8AJw1+YEtI=YU8hBGTtKiH;sI{_uPIk`m(p8xKQl*!HmqWhkQ}f|~(1&#&UI5#!B`cvQ%PaQI`MokYtc<xAH$D2QP~Q*5fNpedYu!JKQjly8xxCp58-?3wq!X5E6O+`M+(CJDHq}@;(varo{oIznVIpqZiM}%G4kKl``dU|-3ND0R5+CL!v-(&hVAiA6kj+<g`-JY?QW|2PF;8WDmYr*<zN(8e?v}+wJPC25>GLtlFIG(<jbNwD&|>9g7|AURnD^xIUb$)VLEDa4zmcuP6d`F9FbJ<^dpF9ux{UXRz9Xp=blG^yR&ByE28A&h=GEo9>e<~*8G6RthduRSkHUj+lr&57IlO5{y7|6Cul02X&>SU3e}oo%F)<4S54gB%lgCA^Rpu8IU?)GOL6o+FrO^U+tN#ttns>3;<RNLn;(UX;T%v?ZJ2-f7sl!BJw^~6GB7oMWjK$waV~R1vo<VE5HvBwaaBpmhGkBe#J}=o2w?0agXTQj=Jv(TKRzi{LiXB;yBCA*nOh*8SHs_0<Ty>e?p5)m|9xZqVo<`&tqj+%;7n#F?%PBt38cI>#o7Z?e0XlLaFl>{EDzqG;h7_-2h`-Yc>K<E2ZQi4fniG{7KY&BQv6@G+xu<Q8-l8ig4Bw`i_!WFDLFB(02=jZznv(E9J(}bz8V5%=U`qrOO3Rf(h<_sbmUr%yEwT-{XKc--)f%CI8}O5SupgZ%inSWJ+a9{MO51foYqc~t;j-?2aiJYOA~FED_5crIH0iZifTZ4uMb+<ijAupo*DSz1GaksSgMaTYMS~>^CNcCuW4B<&o<ze52M`uYy#+aO826qUo<Tf<K;KG5k8dY#O$4whM5?E&l$t@p9D0&O{m^$IUFmH`1Ow?AocnA9@om!on+LZH_6d{RLMnq#f0iv*$GWiXc|lCYyZIGELe%#nbqYj?Yf*);K@P@x2)v>L<ka@a0(rU-G9G_=LVyZMY`0>irjhSH)STW>_QYKQ0W8R?OA#Ji31Cf{F_vBnI9&n&?En?Ar>0Rn8fR@NHTNMYKsM$z6_nM%1Uc(}@7jNxw(g!q&1+(9yj)Ej(>1)iA%OL8pQ_f{11LYzARj)4E1K0*k39xhe+ovR5<?Qbl8k>W0ZK|>afNRmCkGf^4*_DWKpTT`MdWXy#9jt=z5B+3STB2`>OcIyfjDgGZW#G%2tEcYf;1o1_a|wg58-B7AJNv3bZ)ZVBWqsSmG&OU?@Az6*kenN!!aLcV7Y#==lFqnMUX+o6j{31Ks99i8^Xsi;9dm3@WXpNWG)d^vQLDeS;YiH!XRZLnEn8aj|10LkiwFBSxuFh7bZ4lL?fcqV``;JkqGYS-d9*#aEOAA3FnKk$71#wB{39tX(Yro6+6fIgkWu<uILR>7cgZu+_Z>0_%T`1RUxAIWRfK43d4qed=sQ2yM$*!ITxt<?II7vrqRHfZxOh|)RjsndwVBe7vK(hU2%g`L~SIY+T$SNp6tM`k7G_|1h+8~_pUo!Yr8-Aou=!RQO>Jh2!$sQ@FQ*Biu!=fully|ignPnVJi!0a3e^+=J-{#UMzZ|29d=DqhYy@-2{anrlDRF?AqttYuPan;I)4!8{aPVv`-6ZHc~-Xam%lXs21tcrgaOihr#OLLis>XM-;fy`Fsq!jKl_jLst0VxTRD5)mU%C*K>}dTjn1aVb@!?#6Q?NMuSV58rwIRiIqpS&ogz7H73lZ<b64{$7Qoo<vHQlIqE=`+m6O(V#H65OwEvEj3;F}!8e$OT~Gs~Z>-4H0|yQH;rG??*VnO}^~5p6Hg(1tG<`&dR6TalqBFxDG~ec<%yTrq2{LEmow7&FRt?GnvIC+NdzS5A@EvxnM9iuOR-NGzxvQ3C4-EH^vI2;Za`9#kV+Ct;Se5xd0qhXNA971dqLBzLk@H8@RX&%NA5z<<p@LiThkyQNXFg$>;X^H+O#_7`)nqLLr^M4YPMvUJfXVGJ*d9{>&?D#}!Ms*lt%uG@#wH^;CAJlOpi6niXbBGWsJ}8f0zoDeCzPZq7p|oP@#VVAb@ov5O|B=1MrzM`ucyQa&`9+~DgX<5HL|0kLI%#3?St7*;hw6!elZG1m^0f6jkROY+e+uC<fBI-Cah<fde6AJn}1(V%%!e$;2aG3`w`a5d4*td{tW|Fsay5JldMO2_n^V?rX8VKxt@JVnxHBTDfVPD;0w_@5-*g$nM-K({D{T3D>vLeGhQyJ&f1X}bx8PlHJ@n;x(>aZ1vr}WS3(!ZP6DlI^1yMaj6z%t<t4=75rHRiV^9g0ea|s_g1XIt3_xZcu2$e?Lg^R{Iw(_Z61`i~I#d~m3KO@9l?+O~BeWhfO&LIL#DGN^dC09~Ksqy2Z@=(G9eoT(2K1nbGcgAD#+mdb=&(nw_a^{LU$5KHYx^HvLnTezk?gQA%wWDU1dyU0L8EU9ReJ`ypcw#;ppUrZNY?mOD?03KDWwbtsX432VXk8Jd5M>|TPpPCevwILGAtT<!-5}P>+^&qwaX+M5z}8z4&}7f!{o57ajZ_yII*e0H;t=vxHAoj?}>%*AN{}@XFG4xm8F^3&3|XH5MNoppTvip+iMSJ2Pdg{_6bIKE3zr8)?D+fnH2SDtNEMdWFy%n&Ij|1T4ea{!21}U3gIE*bZJ=6!%vK#@aSSfOIZAx&*H?P$EP#1M$lJ)Wt=$_oCx-#R*|GH7{YnMj0XXEnP!}3xyrH|;C%Z@Zd(UXN`X}(0YwHD#LGd$Drc4M!%sVrL=y6XKrF<^r4Ee?QuVfT1>3C)0VnaEoQ5Yjz3CcZa;~5ynwvdSo1z!8GOH9jn?Xv7%0{=mvxGg29TVaVHleojZkrY){u=wNO){rCduVtSk#j*$sfDkEI{Wqz-kkeHtl$K0e9ul}MBbsH@$7f5d8|;D@NcI4E-pG+{+-wo;}comOF$vbp=@@4=b7k$7!ftYs!92hk^qfUd*gsO0u_jbA;teR7~+WuQPeLhxF`x|5z*m5#=4%0L(rsMM<;!f3k?svCWhS|>KwfwJ7$Phx+i`C@!N@&)pAk+wzh=U>zEF7G+ig|29b*?$SJ;v5@45ZyewTT2ne5J?Z4><9>lB#G|!lTvvO#guVD)zVDC1Xw}H76ar4j2@ZKu7&NT{}*C8^RVUMc=(zKX7DryXshjo<xB-%>IxYj~G0h7CK0a-suHyvuHXjcL<bU7c;Vc0hO#wNR~wOiI>A<Fgs@Kzst8#+g;txv9{5LK&rJPpR;eMgoY9R3k;a+^dx`>k#s2mgC@j_J_CrP$zbCR$MEwgyD$Y{`WERi@cE(45R&fKsT?8zqVxxtCZKmqirX`xNqF+^kwu>t7MNl+d%o{gX~LPa5y6Y1)U0CWCaS$zitM-(G^E1sl+GZrz7cDs9d{NZeD~27y4o+l3DoLl3e1O_4s8B+?R=`#(IlYK=+YIZ}WeJuwl>MFO{R(1w-1z^|+#4U-oTv5Bw<QyJoXB}3%e@rgvPnNEJ8?uE{=p!Td&BaJhN{?CobeH*)~F!G1(^jQY7PaXCbvLbznWX6%h=0b+H%yoLxs!>7|(N1hKp`s>WrOp6uo{3N{BRGMPo6sXeYJ7{WHRPc10~85UJ8x<n7yn<Kp|l$<E8hVNnDL>J2C^V5O>AA<O*g&@7<k^j;svx=y-Sv~pVFPvOf<8vk|P!Y|M275_?9V+N@I%c9rvKBWu@yj1zjw$V1x;ikoLm*GVN7Hh^&sJF|vZ|v{y;_i?=OqWplO=GQ79Rdx-NQG0bnp0tZif65xzK>F>MesKM_ecpg6H&q3lW+l>v>lACt6k7LT1f_$SvMC^!sZA#AIeF)x8XY!v+!T>N@Kfn8b3GIGCc08m*Pb)#_@Nt=^Jg;PIFr&1`;?&%NdGdlx2>>G%keJFjpz9I%VEm~-mc80jTJp0z*qDtZcu)rB%`Kuj@bOs6^nxUI+P<y!7Y8_6p^+H7z)>SMT!3$p$AwCejjsj{3@{{gnei0FfMK#>Y!?*zSs(N;?<ASyKJ(2-{DV0@e3xNc9M%A?MApCl*gM@DjOdkcF{06#q+(`14g#yOmE!=1UW+9>vawMr)UWaN3DnLKhe|-?Xjejfm6Wu$8+JiXuYIlwpQR5>t`TC|VT#P^jqa-q-GN#ElqDd!DlwKDsgyS$1YAE4^!j&nQ~L(o1;(;^5^*8|Q|aN|?4wv;oSy!0_`N$^i1gI=gL@rBB8^9(6*m9TZ9?p~shE;=%rbUm$z98ouGXoP%||hscxgMC1s-FWdd7z|C69G)|D85;nYE3+IGPEt(VUOz{WU820NyF?Nxs7rd7b|vbn~A(!p8c&HTc#63bmG$^)Ll=ds}H<C{o~bo07H|V8A$M-f9RG7($U?If!0PYowK&S@U{DG7%x=ngT$75Q}DiKta@!QtpV0kqsu&2k)m<Lt6&U#kDLTGqUmwyH^JKZ-^t%AlKUK;l4>oM;O`5lZhBOg<bUh%dCws0Ai@#wSI?}kg{{eR867sh5!HnEjnHHB*a_{00G7*&_VzJhOHl<vBYQl0ssI200dcD'

# SPDX-License-Identifier: Apache-2.0
# SPDX-License-Identifier: Apache-2.0
def prepare_cuts(M,table):
    rows = list(struct.iter_unpack('<HHHHq',lzma.decompress(base64.b85decode(CUTCODE))))
    data = defaultdict(int)
    for a,b,c,d,amt in rows:
        def shape(m,t):
            require(m<4096 and t<4096 and t.bit_count()==2 and not m&t,"cut pattern")
            return canonical([p for i,p in enumerate(BOX) if (m|t)>>i&1]
                             +[p for i,p in enumerate(BOX) if t>>i&1])
        require(shape(a,b)==shape(c,d),"cut identity")
        for r in TRIAD_MAPS:
            data[move_mask(a,r),move_mask(b,r)] += amt
            data[move_mask(c,r),move_mask(d,r)] -= amt
    active = [k for words in table.values() for k in words]
    raw = b"".join(k.to_bytes(512,"little") for k in active)
    valid = np.unpackbits(np.frombuffer(raw,np.uint8),bitorder="little").reshape(-1,4096).T.copy()
    result = np.zeros((11,len(active)),np.int64)
    bound = sum(abs(v) for v in data.values())*252
    require(bound<2**62,"cut costs")
    for t in {t for m,t in data}:
        i = t&-t
        row = [(m,z) for (m,r),z in data.items() if r==t]
        bins = defaultdict(list)
        for s in range(4096):
            if s&t==t:
                v = sum(z for m,z in row if s&m==m)
                if v:bins[12-s.bit_count()].append((s,v))
        for d,items in bins.items():
            pos,w = np.array(items,dtype=np.int64).T
            use = valid[pos]&valid[pos-i]&valid[pos-(t-i)]&(1-valid[pos-t])
            result[d] += w@use
    bill = 6*M*UNIT
    return bound*bill, {k:bill*sum(v<<(128*d) for d,v in enumerate(r)) for k,r in zip(active,result.T.tolist(),strict=True)}


SLOPE = 1000

def check_bonds(B,A,M):
    debt = deficits(M)
    require(N==18 and 0<B<A,"bond lemma range")
    verify_cancellation()
    check_redistribution(ITEMS)
    keys = allowed_sets()
    limit,rowcuts = prepare_cuts(M,keys)
    changes = marked_fees()
    base = list(score_values(M))
    D0 = 2*A.denominator*B.denominator
    u,v = int(D0*A),int(D0*B)
    mid = (u+v)//2
    require(2*mid==u+v,"middle abscissa")
    step = 1<<128
    require(SLOPE>0 and M*SLOPE*(A-B)<972*HUNDRED,"slope")
    gain = [(sum(1<<s for s in range(4096) if (s>>j)&1 and s.bit_count()==12-i),
             (u-v)*6*M*UNIT*SCALE*SLOPE*v**i*D0**(11-i))
             for i in range(12) for j in (9,10,11)]
    least = None
    for h,records in keys.items():
        terms = [v0+6*M*UNIT*t for v0,t in zip(base,changes[511^h].tolist(),strict=True)]
        for need,slots,bill in debt:
            if h&need==need:
                for s in slots:terms[s] -= bill
        require(limit+sum(map(abs,terms))<step//2,"polynomial size")
        packed = [t<<(128*(12-s.bit_count())) for s,t in enumerate(terms)]
        table = []
        for i in range(0,4096,4):
            q = [0]
            for a in packed[i:i+4]:
                q += [n+a for n in q]
            table.append(q)
        for k in records:
            z = sum(q[i&15]+r[i>>4] for q,r,i in zip(table[::2],table[1::2],k.to_bytes(512,"little"),strict=True))
            z += rowcuts[k]
            low = high = 0
            for i in range(13):
                t = (z+step//2)%step-step//2
                z = (z-t)>>128
                y = t*D0**(12-i)
                if t>0 and i>1:
                    a = v**i
                    b = i*(u-v)*v**(i-1)
                    low += y*a
                    high += y*(a+b)
                else:
                    low += y*v**i
                    high += y*u**i
            if high<=0:
                high += sum((k&p).bit_count()*w for p,w in gain)
            require(z==0 and min(low,high)>0,"local inequality")
            least = min(low,high) if least is None else min(least,low,high)
    print("marked tests",len(keys),len(MARKS),Fraction(least,D0**12*6*M*UNIT*SCALE),flush=True)



WIDER_LINKS = True
def entry_test(q):
    require(0<RHO<ENTRY<1 and 0<EDGE<18*UNIT and FACE<0,"entry parameters")
    price = q/ENTRY
    gain = ENTRY*(ENTRY-RHO)/(RHO*(1-RHO))
    require(0<price<=Fraction(1,10) and BETA*2*price*OMEGA<=1,"new link costs")
    require(8*price*gain<=1 and 32*price**2*gain<=1,"new full triangles")
    require(price*ENTRY==q and price*RHO*gain/q==(ENTRY-RHO)/(1-RHO),"entry identity")
    require(price*RHO*(2*ENTRY-RHO)<=q*RHO*(2-RHO),"new D")
    require(price**2*RHO**2*gain<=q**2*RHO,"new U")
    require(ENTRY**(3*UNIT)*GAMMA**(EDGE-UNIT)<=1,"new edge product")
    require((ENTRY*RHO*gain)**(3*UNIT)*GAMMA**(-2*FACE-12*UNIT)>=1,"new face product")
    print("entry",ENTRY,"factor",gain,"new direct",price,flush=True)


import resource
def main():
    require(__debug__, "run with assertions enabled")
    require(BONUS == 3, "forest factor")
    sites, edges = check_weights(N, WEIGHTS, Fraction(TARGET))
    require(1<GAMMA and GAMMA**4<=3, "forest surplus")
    require(sites * BASE_BOUND**(N*N) > GAMMA**2*(1-U_MARGIN)*(1-D_MARGIN), "site product")
    entry_test(Fraction(WEIGHTS["q",],D))
    check_bonds(Fraction(TARGET),BASE_BOUND,POWER)
    require((BASE_BOUND/Fraction(TARGET))**POWER <= GAMMA**HUNDRED, "rational transfer")
    verify_expansions(N,raw,WEIGHTS)
    print("peak KiB (Linux)",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    print(json.dumps({"interval":["4.8049", TARGET]}))


if __name__ == "__main__":
    main()
