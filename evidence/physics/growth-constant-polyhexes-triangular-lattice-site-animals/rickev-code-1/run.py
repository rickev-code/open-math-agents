# SPDX-License-Identifier: Apache-2.0
# Further changes for rickev-code: sector sums, gathers and compact dyadic witnesses.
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
def digits(x):
  """Propose signed integer factors, then check their format separately."""
  e = np.frexp(abs(x).max(1))[1].astype(np.int64)-23
  for _ in range(2):
    a = np.rint(np.ldexp(x,-e[:,None])).astype(np.int64)
    if (a<2**23).all():
      return a,e
    e += (a>=2**23).any(1)
  raise ValueError("normalization")


def read_tables(n,raw):
  """Only numeric data. The two cursors read metadata and signed digits."""
  # Offsets count bytes in the decoded data. Each width omits a leading 1.
  header, widths, stream = np.split(np.frombuffer(raw,np.uint8),[1081,63848])
  header = iter(header.astype(np.int64)-128)
  def take(k):
    return np.fromiter(header,np.int64,k)
  bits = iter(np.unpackbits(stream).tolist())
  def numbers():
    for w in widths.tolist():
      t = 1
      for _ in range(w):
        t = 2*t+next(bits)
      yield -(t//2) if t%2==0 else t//2
  data = iter(numbers())
  def read(k):
    return np.fromiter(data,np.int64,k)
  left = {}
  for h,r in enumerate((10,11,11,8)):
    m = ways(9,h,())
    sign, *power = take(r)
    scale = np.exp2(np.cumsum(read(m))/32768)
    shifts = read(m)
    a = np.column_stack([np.full(m,sign)]+[
      np.ldexp(np.cumsum(read(m)).astype(float),-shifts-j) for j in power])
    left[h] = digits(a*scale[:,None])
  def table(L,shift):
    def get(m,k):
      return read(m*k).reshape(m,k)<<shift,take(m)
    def inner(r,s):
      out = {h:{} for h in range(4)}
      for h in out:
        for g,d in routes(h):
          a,e = get(1,r[h]*s[g])
          out[h][g,d] = a.reshape(r[h],s[g]),int(e[0])
      return out
    r,s,t = take(12).reshape(3,4).tolist()
    require(all(1<=k<=16 for k in r+s+t),"ranks")
    R = {h:get(ways(n-12,h,()),t[h]) for h in range(4)}
    return L,inner(r,s),inner(s,t),R
  X,Y = table({},6),table(left,3)
  tail = [np.exp2(take(ways(6,h,()))/4) for h in range(4)]
  prior = [np.hstack([tail[j]*np.exp2(next(header)/4)
      for g,d in routes(h) for j,e in routes(g)]) for h in range(4)]
  require(next(data,None) is None and next(header,None) is None,"data length")
  pad = list(bits)
  require(len(pad)<8 and not any(pad),"padding")
  return X,Y,prior


def check_digits(T):
  L,M,P,R = T
  for h in range(4):
    for rows,k in ((L,9),(R,6)):
      a,e = rows[h]
      require(a.shape[0]==ways(k,h,()) and e.shape==(len(a),),"row shapes")
      require(e.dtype==np.int64,"integer exponents")
    for inner in (M,P):
      require(set(inner[h])==set(routes(h)),"matrix keys")
      for a,e in inner[h].values():
        require(1<=a.shape[0]<=16 and type(e)==int,"inner matrix")
  for B in (L,R,*M.values(),*P.values()):
    for a,e in B.values():
      require(a.dtype==np.int64 and 1<=a.shape[1]<=16,"integer rank")
      require(a.min()>=-2**23 and a.max()<2**23,"signed digits")
      require(np.min(e)>=-160 and np.max(e)<=95,"factor exponent")


def cover(b,y,w):
  """Floating proposal only. Fit b.T against the rows of y by a log barrier."""
  n = b.shape[0]
  inv = 1/y
  w = w/w.sum()
  bb = (b[:,None,:]*b[None,:,:]).reshape(n*n,-1).T.copy()
  def gram(q):
    return (q@bb).reshape(-1,n,n)
  def solve(g,q):
    return np.linalg.solve(g,q[...,None])[...,0]
  d = w**.55
  d /= d.sum()
  H = gram(d*inv**2)
  x = solve(H,(d*inv)@b.T)
  cost = (w*inv)@b.T
  start = x.copy()
  x *= np.max(y/(x@b),axis=1,keepdims=True)*1.00002
  for j in range(32):
    a = (x@b)*inv-1
    t = 10**(-5.3-3.8*min(1,j/27))
    q = t/a
    rhs = (q*inv)@b.T-cost-30*np.einsum('ijk,ik->ij',H,x-start)
    dx = solve(gram(q/a*inv**2)+30*H,rhs)
    c = np.max(-(dx@b)*inv/a,axis=1,keepdims=True)
    x += dx*np.minimum(1,.93/np.maximum(c,1e-12))
  x *= np.max(y/(x@b),axis=1,keepdims=True)
  for it in range(4):
    l,e = digits(x)
    gain = (y/(np.ldexp(l.astype(float),e[:,None])@b)).max(1)
    if gain.max()<=1-2e-6:
      break
    x *= np.where(gain>1-2e-6,gain+2e-6*(2**it+1),1)[:,None]
  return l,e


def propose(X,prior,V,cost,small,cb):
  """Use U(Y) to propose the left matrices of X before certifying X."""
  # Build fresh floating arrays. V remains intact for comparison().
  L,M,P,R = X
  def real(pair):
    a,e = pair
    return np.ldexp(a.astype(float),np.asarray(e)[...,None])
  den = 1.-(cost*cb**2+(small<<28)+1)/2**52-float(U_MARGIN)
  for h in range(4):
    b = np.hstack([real(m)@real(p)@real(R[j]).T
      for (g,d),m in M[h].items() for (j,e),p in P[g].items()])
    y = np.hstack([V[h,g,d,j,e] for g,d in routes(h) for j,e in routes(g)])/den
    if h==0:
      y[padding(9),padding(6)] = 1.
    L[h] = cover(b,y,prior[h])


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
    # Tile the elementwise update to bound temporary storage.
    if fl is None and fr is None and factor[j]!=1 and u.size>32768:
      step = max(1,32768//(u.size//len(u)))
      for t in range(0,len(u),step):
        d[t:t+step] += factor[j]*u[t:t+step]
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
      cols = np.arange(d,dtype=np.intp) if jdx is None else jdx.astype(np.intp)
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


# Sweep nonnegative sectors in binary32 after the signed work is complete.
# Keep all positive inputs of a move far above the subnormal range.
LIFT = 2.**80
BASE = np.float32(2.**-42)


def lift_block(Q):
  for h,v in Q.items():
    z = np.empty(v.shape,np.float32)
    with np.errstate(under="ignore"):
      # Apply the same conversion and floor to disjoint column blocks.
      step = max(2048,65536//v.shape[0])
      for start in range(0,v.shape[1],step):
        part = slice(start,start+step)
        np.multiply(v[:,part],LIFT,out=z[:,part],dtype=np.float64)
        np.maximum(z[:,part],BASE,out=z[:,part])
    Q[h] = z


def conversion(f):
  v = f.astype(np.float32)
  v = np.where(v.astype(np.float64)<f,np.nextafter(v,np.float32(np.inf)),v)
  require(np.all(v>=2.**-6) and np.all(v.astype(np.float64)>=f),"binary32 factors")
  return v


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
  X,Y,prior = read_tables(n,raw)
  check_digits(Y)
  cb = exact_table(Y)[1]
  V,cost,small = directed_sum(k,'U',inputs(k,Y,'U',weights),weights)
  V,ds = three_cuts(V,k)
  propose(X,prior,V,cost+ds,small,cb)
  check_digits(X)
  A,ca = exact_table(X,True)
  print("conditions",ca,cb,flush=True)
  comparison(A,V,k,cost+ds,cb,small,U_MARGIN)
  del A,V
  clear_sweeps()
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
import base64
import lzma

# Eight-byte integer numerators in a canonical order of the role keys.
def unpack(data):
  return lzma.decompress(base64.b85decode(data))

def role_weights():
  data = unpack(b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;0r$pR$Txjh|pr=S8x#@Ggh_5aoc`JF8Ul22}6zfEqPe0GzD{*<a7C1UgzB}%!LWlbMi;~qrJ&71ToiUk=Xte_K2`2dTyN4`qM*Vh#1-}L#{#}oqdex|N4QxgO>apy8W#|IE6s+8E^Ln9U(?=vom{+QWuLSPKHTWqc}l?I`O`HapUCG!KJL+%%|+VvNG9eTPFDfnWv%=l^1tYX|9bULvf$l16#mKFr?pfaD_!isl`N_-ZVf=MCYGICy8%wIHwOyz@mHg`8zI>?bRWxbm1TxppM8nFckE$^P~>cGxTCJKw)3>2t;cVMa`F`L#5UvTjtfJvMi8b#;w90T1oRhLG1N1IU@e1OIV9_#hi&$UB~$gMxyP#{*`DyCo7PnJ1@qcvl;{YR=G<K%ChEP@YJm7C_{)hqq7Z96ISoURyur{b-NY2Z<69YKe|<BJbtS|g~bJAxg?Soli~(?U@35EPIzDj6dbZvi<e=1yuy?LY~cWpYzClC>oZ6IVt&fsFgw&cePU_R)Zz}u4{TI$BDwFhE3xysR~VxWC7p;1(hw7WeC5~}Hc=~hmj?ksi0!#o)zuGM8tYDPnRi&4o`AV6Gos)s2GB>QA?uSynz66xfqK-G<Qh6D4hY2EFCm+fdKv`s+rlcgZQj9xYz3@zt^%MnY89o9X^%DeO0FXI{@KcIh~pziIA0_!Ty@`F{4U#Qds?xD0)ZJZL#?KJ;)NzG(-#@8<idTvccR!=B!#P`rvD!d`W+#KA#v`)TQMD_@pMueHBdvAv@bq}XY}(6j4H~rE6*Eo<OQwsuQHdSfs5$RN3sWwWuVmtcn-1?ytkDPbPe)_ih6lZIYU-i%9A}c25M=_b5ZT>e4sjzs~SA5L;|E1J3xGMkzdysTWK*pARZ!7!A{-r#3ic*hvsE?Ur8=CApsX2!z$uM2*vcy0af9q$99`V5X~d}(AmWYuwNfPc$O|!CH5GYXq5Bs|IB<HoO?C;cfOi$F>T2P7#GrZ9nyl_XU&GH_w%JFZqa4rs4YK1W@!>Q{)q9|Y5Gl}je#WkHOX#cHq8$cBgb=mxNQHk3d*epHV_*5Xw%a`xgExYcunMDtzXjyJL!*m1pTi#mAD@KqdWGx1Ztip{f+lmLLavHF0<DRd^>rtz71Z?SYdi}!JJZsth0RI=nVR-Kg;GI$FMStwfb3J?rE$`?2%^vmj!y^JFli@t<245j=lV`w~r&*4+vz`k1k=9*I!kb;%`ey7EVs4?$3Xb<feP%-U%)kc|%lCA{5^a7aL0CdZ$2NX7PkZm<}g=l*qK2icG7(=P?)xKMmW<P-AUx6*2Z2;)uN{5niX1zJdF=pC_;ieodt2d=ZU0_T>R!byY<7r=IR15tP=FPbheBdFG=k#E?kDtV0Lwrnak?=7*6^JEy%UXKW$M-fD>*>UAo_72j;J>!nU8Uy{;eI6=}Iyc{~79fCI;;W(scBolA)UaSyVQ=@`Ra=JRkqm357jgy;V=O=B>SIB>=bKr*QgXQ1%v#BTESVba$J*PW8f8FvT=9%v~_`=*g2+f~ro0<q&E5#D>24E^LZXvA6j0uCk?bq2L0;g6Q5I$6xS%-_n=hui5?0c<X-wI}_9%)M^);5p!N{24G`6rJS^GM`rN=8nEHr8-reOo`weIiizg<SCmB)4`h5ucZwlkP>O1Exbc9gt{su^2R?cvXTQ6~I$Eq-=!wd}V$Rma#_b6aQyzHXJscRz?pfI?C*(^Lyz#ipPg#y8OZcT8(?KYJ%U3g2+b-LR=z3#AVt9J9;hwq3WUQ&a(k}Xsjj+3b+s?YVsO{=Nb)WuUyH5QQgAFSohJlYg0I!3;eZrP+!UXKqA*(nBZ|Y59O%GCV*S{!wmTsqQ9f7w|waEK;(8;QfGGAI%-o*>kodW%U}9ivM4c7A)%Hnr({=3SFE`m*;FoDuc6LQ-8%0kA^;Iok3tnBc&Z?p<h!Thx+O<0w@<P?>9lf)?NT1|H{8Mj#-U4wDu^bdmWh{2)>wM{lmx~yr^Iy*1^WjP;H@2kQZ{p5ukRuv5tJ@4k;fh|y=){gBnijL9j6&5=&ui0vhqup7Qe{pD-Ss0NEkQZq<9bA?hp5wql=SriD@P`06D&-B7qtx&rkIHSx8f>0p~b%s&-xuW8kT7gJI#k(s{@GT6QLwM3^nDCCYAG+l=LHK$3m{*LJIi-2({1!iZfrufCh#$ekNCI9mGaP0dL<jb`@e^*jz?0XDN!>`1aCb^qJEKYe9UMP|o>3FkaWcZQfuO2ixmw~BsMZ|bd4_TGY@;H2AU$Z;F)eFL6+Wr;bXog(17$E<f>JjsLi%o48%N-RJ|+)FmhR!R(`-H43f=8l+TVu4Y6yz;iLH%SM4eAZ_Od2|?coN=8QYMTGQG@FQ8(pQ;*2nWlh7DF$Bh`x_CanNJc7O?@f@<7P?qc;`t=DLQvhuDbAPy?{Pn_kC1lgCF(hZ8@2&qhN2HYb?u7ah)>ns)pa!&$0eEqqs)(jmqa(NbFg8GB%vOEBe{BMab#s`LsO$*Nmw3*@tQ@9bv%vjiA-J)xkjSIYy60|xPz^Mcjmk*F5ZWeO>*QWQ~1w#AU|+b%1F@B(hfM3?hX#x<n_3kNGlgx~=6ec9uuV4#?-`z&2)Z?j898~d^PTUzq&nLm2L`#o2DG$E7$yfmr`B1MLfmuoet41e5y;dmHg?yB5_K`^ZfFYD!VeVzSL7<(r|<Ls*t<T_?Atn1P8kkVuvH2?qrvxfD<nBBX`00Ht4z!m@iiOLC;vBYQl0ssI200dcD")
  keys = sorted((k for counts in inventory(N) for k in counts),key=repr)
  values = (int.from_bytes(data[i:i+8],"little") for i in range(0,len(data),8))
  return dict(zip(keys,values,strict=True))

WEIGHTS = role_weights()

packed = """
{Wp48S^xk9=GL@E0stWa761SMbT8$j;g|^P&s_jOqRj0f?Xgs3zwAPpd=DYPsYmK9#lsXRyuTKjdiuoirwny+Wgk^Gixj56ngdy$IO^+bIrmvl0KY_g7};RE;zOCXnwpafm=yIL2o;W_c#ODfD^G{KVQ^_SC2w6S
tss+U4R6s_PSXmT2&SceJL)XaDo=}N%kB{MrF*9|R#I5&71*yXr$ZJaS5sF>iCY#luOI}>XPUp)Tm-gdtFco?H|E$AY{R}TBE6IZR~}Os#1!wgRz+dC4-eT4mOdRu%0@6c1?mU(+UYwi^x_yxT4-*Q2mQ-*{|J2k
xxrj{68iEqTd`2*RbiW9{iHyJ`QhCe!#C!qJra)M^6}zsw_1@*mppE7Jyx15%eBOfSL#}e@qlcE#m{&|-RCJJfef86w=RB3jmAfH^@;pO0plOooVU>fR?u%9{F)R0q5H*bL1WQ*L1*DHNUY5<Khr}V<94OnV0etM
NA$t@s+|Q|u~^Pf=;fn<-wp{{NlkMMLc!A@OP>y)@*w*h)O2e&<(7HozA^A&v_7*|rOhvU7aZ}YPGO9^Y?M3$tg>Yxxfp}A-y-e8hG!rV8}48APLJB42o4-H_^#Y6E|#m}6_Bpk{bn03jN2wI2XkJ12enNke@XAi
hyIB~tq@-Ren&X=M(BN^<47qoWP}kP>DQ&tS18xr*1-3SchQR+T3T={)>r>Sy57gzT2|CHp@Jv*qjkdqH<v6T_`p<ax0JKah_BV^W<05n7<N+bbW0w`c)`g%^<|R}8PH9uK@T5O7_^RX+tcpNJ}{C?1~}VkIdC`Q
Zc+hLo8xTCM}Pi0s+e1n38o~wZ7{%9<F!PHnwn(Kg7IL^8rUMFE@~J77+E+wJQLSpHaG5$lsohLtMTuujc;kfu7u<v_?{o&smZ^ABqlzEcuyg2%`e>!lm@=N6GOp6;BN`YfZx9po{*Cjl-seCOmP;rGj$GY3*1_n
VMK*7!^I~8_7D<WCM<cM?KEJ+$#SiEQh&WNHKyB9TKk+0duNO!*Q?V`@M)R#9?xT2BtQyxfNh|XfXT7G1}zUO%dfLuSsGS3w+oGtH!fLi05t5?eZ@}ouFYa0D%Ogh|IDDu#cj1dmMJ!bW=0q=!-Q@l!o7|eoYiqG
e-Wi`jHYtAtV41={zrqNkz$!cjI2lkbbt-G38){>fX)vDL&&Q++-He~K*+iHd)p}Oda0O}fu_Ni*hdk-XRKQ$jywa|HgZ{%Ff_U3T<-F03g&;8dFW^NHnezJS8R}`l=>hc7Xk~iWv|J|1`PV9pYyoFTFTrKHi@1I
yA>|Bw03YJjsC?IT0uaeiwvrdOy|#19EKQj%c$Ezpe*K$4H4`GFR}EDMQ!?&n{EU1IT)(5&3jX}za2p2E8g9vs|>|mEZVrF{&|zRMl_k<Um|c~>cK$Es5cO%KJ{$=QLG;uS;9dnpww*NIym7Jb5ejmDTjhH6nw<5
(+RR*9bDST6BC*ptO2?%=EP%qtP8l^v8-qo&ten^z18TZjcIIPdzFIHKd{SK7%fuEQU5slu49oN-pL9b{pbM~$&yaLr)B0GRCWd=dg%=_sk%+s6DrT;zlfF1!G;F%iPDlCnIeRRvJT45yIv$E-~9MJt&?{yRSsec
Xf=$O*hq@h3fCyM@){yXEI$@GyL#I`?9s6E<^JDZb4;Mt7?zZK{i#6FcozcX!-ckV4B%602l|K~)E(^R=z`A&Qm#&BN{vb!v3^glwB*A=$IPAsv3__so(6xb@cKR)b?J6jiZk;-Wx?7+((l0q7Ite){5Qi<#UXw&
#Dw$jkqeA=&g5+|S&kQw(U8yqx?Ch|)%Ly=LP{puqb10&^=BDAN(^}O(*g3A)mOr+Kp6SqDm;Ey0A>NIPH2CPGBk+Y`Koy&tOJQS>e7Q!QbTnd_?eFMJcWqUg!*s7K=cE$hmQeBRvN)1>N&O`g)um#h%K^<e~#Rs
Cu+udS%+F6`B=2Hy0ua5!PBN=83lxcu#|?<J=3sFsmElBostWoMz2tkp_Gmtqd;@7C0l<;I1~0VYZ2Qc6hPMnKEYT!r?zt6Nq=JU0tX4Y8t_0~D-_{X+tW}y*Y#@-zzhnlY)dHAu3!}$D4-HCdfu`XFu{GlYUoye
eL5s)M-|*k_Owj7!(e_k?`>~ba5e0i?xH8+q040&PPsf?6c?`R+*Cw08o)5s+me<|*Wh(J)6Iml34WZlewf~RnkK8n*|}7>E_@koUe+PPwLf3tiKDr+&HlN^BPZ@_8|NHUX(nJ+iL_?$d0dZT9x;SNQLwo>I%hYU
KZvl>n%r}JZUKqRf;$YzqY40Y;-J&N<=I{iNi1S~!wOy`3fp4c+5Xv10zqhcV2Oqk;aynDqD=sVEjb?maeh+8Q27ie+i`!mcbz>jSQ>icG;{kWBrx2<OA^wB$9`21SX+{m{?Q~!?A&87#{-0KXGW+vsu!Q(8Dkm;
5Mp98z=-AD$hafbNVR2WOms9|FAa(B>Xr>L<JD{|7~_9qdy)<#ldY$Cnq2!i)m$_3&)1BPo;oRaaEfTv1%{uvv^8!!%Ad*)I^1XDy>sCr<kwK~bOJ@L)Z-K78IR~sW<ms(K-BaJM133+%(L_`h-tV7iM8~(gZ6$Q
d!NVFUial+k1*A5vw?muNk7sK%O*P)5yRWWUt(Y)b!D;q!7v(00se2zzH{Q=oN^^?F`qHG<B9@Im|Wk?KTeCGYi9OP3q?-TF8%Yb+d;<Qqyoq6a^W>vc2p8IdWHn-Y+$4$e(I;C?tXOLXBfIW4DeZAx&_QW_1u!2
?jiPB>>P|+q#9`Z-D@UR;QJf9C)HAxturPLc=+<YEeZP&w~%<!=z1N!W-|J6Sl$3>rGR)-s4h~`U(fR&Tyq{pP)uc42C-m3C-?C>J2WxJCTA2ZflNH!SHtPhQ&P>$!(SK)v)XwD)M@g-R%otnGbSA9pB<S+=tV|h
YNS&M*}{r4iplFi`!r#T2YqG>1LEW)Fs|BVhYDz6#xEIXPs`h+CEGU4S6+{k993WM)>S4~<yo26x%D4&gE6Rkr6H7HPKkMk{4@7wkNE#)#+zkr7QJ{L(6?o<CJ~BaSZ?mhpX!7jICrn3I$*F^!9?5rNP%joGl@yQ
&LiZq3#pXk4u@%Mrtz71K)+;N^Y2mNe2d)Jo5Fl8(L%)Eb0EH%YYT-EA0!b|4uGEjsGvuGAZPRaq2kWQtq1=5w(o2p4NuJ7*>C-TiOtIvs0s@M(|$R3ja@7kBrH|D;>@fT2h}#T`8V%KT+Ck?N$2}3O`~2R{SEO4
)uaE8Le_OgxGM7-`0oLoEd^894kl*e!wxwqpSv_2C3G%*Q`kJZDNqB0jyyaodDzX8BkR9CtO1D$K2|`@EDt+kqBrd$&VcAsC=<c#;jbLrB#>faexWoiQ)q5Yz7N&uD(4b~Mc2@MwH->N1<~zZow_n%L=CF?Vb(T6
JlYLkW2710U>E+JEc<$vzRF!WUVhsL6d^wiR!J*)u6M|p?+#bNA{uw{bb&kS4xE<z(oSp6MV6lId=X%M{*JJff6{r%$x6oufCFC{VqJm`oXUVBRE_F&P`F*5lOAhXWZ@oLhEGCTTBEFt=>Kz74^#&j?gSI;R0BT0
`%^r7nlwx}I1r00<SDC*5<PY%&0ud39VK8;GM?56-kOW^ICAl5Hb<P0P~d+hp^Vwk1Yg7qBW_mjtUhB~<i^PlR?g82i^VXm`+}nfM@#gOaZMQTj<y?Gf$cjD%B4ItMV2%5EP?XZD3+j%{q{od`|uNJMydPMq_e>N
G;_I--x4CfGaU$-e>O<x)F>2AQM8B3kA_3sq1u5d|L|2FCI{)xoN$D-QC_}%nZ2EY7jrC>FNKVLc96ltL^Jub9)&+{Cp2-ULc~U;!W?Htnb+TvmnIzMYGS70Tyxm963kO8@a+wVjUS~cHm>!jFQwl~+BDO!UZja<
FdXaOC(#wcgoxZAkqnnyAwgojo2zeS%VuXV#KGkw-5CB-CaGABCj!}EBbg6ka~5I=p&DympWs=$#adb5fjD}xwo7hD=$&pD9M3v+VbG{_3z5s{9+4FJ0gVx8x^Yqu+W3j`R_yTqgNECHFsEi{%Ddl8@Cv!i4h62B
;s)dZEj?HVv&OtSLs|PnOQ1lon*i(oo@9ZiqZ4pm)59}*DErUfYl2f(;)z+{#`#R+(h-l&zugWR+FNR=Da{-XoYFjU9OWrYPP9O@!8h%gko3=kDN<9HO{<qSAFoP4QZlj(5~o4&_zg4jzL9*A_m6*aga8Ukj<!9G
4eCFcRN7>Auv4fsQlLYP+k6We!n<4eLLLq1peN-$m~=iV4?k*sprgCDRbL@Dw#0e6d&92f_6dvB;G7|{9N4{pSR;_GZM!6h-fz;8_;iYIyOMDQFkY%{{=v1%6D&JK0E}=|q`{=21H$|jSa{Vy2*anr74f^1oO=`6
xGdJEYb4N|ONw`iw5y7`NAU#$;V250CFV2e0<K>W|JbrFEzu0cP5cDiN5#d8-v{sb$RdT0aw7iyBV~pz89ptE^YqwBU1na+oElMNvN;eT19=3lB*?f-%;=iCT5d>9P4;9zL8nNVJIG*NqJezkO@UtPLTXlqRf^-e
)D|;4aj4LWsCr;Jx0!7Pqx)`l9&x4Wlb2x9-cftjlZGgzkog}zKk~p$DS(0o3UukhRyNuM1}@#mQqP4AILu=ZZIv1KUiF#r8br~fBj+WCIp__9^T{cpFaeGq65;f>WB)V0OoI|c)sAZ(TYn&~(0{L-p?L}L%l?dP
qcKI1FQ<OLmk5H2DBg_ri%bf6&pgc~Jc0#}KxGs!Z;RI;e`Kw}PDBO7ar{+6#xMiZoLPt50@F1c+jg14y+SJ*%8njJHa%MN@dytGQ*VFpV@LhLDXyGf*_P^*)T{&w>ZOE?Az@#D>o~ZN>ZYEPq$qKc+JAtj0=gJl
$wp~Z@0{l1TSFCi<Y?s;fIThizMQDwB<@@*4QRaMx6b~xk%N0s_vEF^87{Kd$uY;eBWwWRNuj&(9)1s(EFrk6EmjWXImp+T!jDQV!rTLxT{ME=5IIpkA(z}EKOE@8&m9(YZGYW<8?h*X8I~{P7C#d=l-}+Qe!pM}
zG7tu9*~MDR5@%RrYKg^aqO5UASi71I$I-4MB88{Pyr+`9AJ*)JDg9njiO7ksK}l$dUu%)pGlXM!FlxYoC3w#@Y5%{3!W8t%PceUNITTFHoWtS4GTGIv6N+9(=n2dt!olcSFF77t~-7`_5K{_eK5`VGs4-Zx~y?K
zolMqwX%15R6;cnwwhBAG%~<kq7Y=w=jrZ(2mtlt&~4PAL{&LpND_bwz{4TM5QII8jcZbw1A%)z7UX;C9lW$amBK>(?v#&99V&8$H7k!8Wy(-I>dqpnDrtpGm9C>-ITSqKX~UMjkS3cR%X@Uc9eVS;<M=RNUumdH
?Ogf`T<sE~xkxl8>;Bb4=3s%WdV3AD*;><s2fd%@DDk+kAf^$*VGs8Kp@`BkpPR<HHx>;se8p!)DO{4YZ&OkAnuUA$8ibU{0V`2dT!yaEXOrdUIT158p9w*DEw=VH5AT_f0%nB|2x^%4ZO-|-7`b}>PPbl<j&;Qu
y(QazXO)?`1O~r&2o;^JDm^=l^zBBt9?fr-z{6;OcT3=jn3ljNNZ}@h9@)$nlG@Z#rWgx5B|#<2$kO*{h1lm@Ctje{lw%111oR}2Wa+Z4?Rba<23a1|!{Rz087sEGkiq+igEz_<iv5srif1($sx{E@4lQe7T|Pld
ZqnR<Rao`0ablq&0tE~9rn#Q;;!NHq>N-;71r09nE3;<kT`o}aL7V<ql6Zsw9Jr5(M_+!DkzndJLN~l9vC9FMPVGdPmx&Sll8~C~@J?z{xA<pLNc|b3#H9q1Ng(ALaToaRtw!_oxd<ykCeCu8e_X_MQL4;k0rkHK
7#o`ug{pz-f;R~v#lHZh%iqw`f-lR6K;2}jfdn4d7R=Q|ffg@7|Hfqen02@W1V-1>@-@#OH`N!K%R36%di+g??2kPp^@f4ysU`d^-69+06!Mc-n%FdJ<pBEu`rv|xou4VnqMHTvx|mju6!86hUHH@lMdf^^F6QGV
R=C~&PIJ|nYJblR^xr(grlg{~#3C$MNsMg-fGajlYtSfJ9iOj^@)Wtr&U&wose{XB`~>;{NRQ%WVmSp7F!$^dQi;_a>~X8p+n@^q1752tkgUT~qd@5(nm*w0xBoH%gm;aXZ_NhnL}=GA`p=RtdfuWR{y*DAU$ND8
mmv_>d)GK7j@xwo(1U*_e(#~(MOboZ-)`&l7fZiTdOWb*iC*Rqp@~*TKcuounCU!YM1oQ>D9tn?%%os>EfU=QHx*?T;o<&@B?qgn|4jK-&oMY3dV@otMI5@kfW>+OYIL!Xt-S2Gq{|~TjrltBkD!)sYSgkFTJPqq
#H}`e*f1>1T)rMB4?zDh)v57kYRo=ncdSJiH3YkJr*OF;^7k(=1Y=yYOz-c}iBbQ+O?z}g_N@QtWJbnk+=$LY_1)IU68Kce7C{|AQ0fAs8wxNkuM6Uqbe2?q6=^Pi_5xSrpMPzm4!hFa5-Ho~)hRiIO5=u*CN-Jl
Sycf8`QIq|f)q|XVD4{7kK60PnTSy;x#bn9JZ44U7eU3~8>z?sIKP@lhFzw$hsm$;AI;rsqW=!SQ8M2xab`Q`4tKjoR-tU9&+M{1sSVl<J-hGbnFpnQtX8*0(B<o37ggI@Rt<y0i)cHqtpYZPSTL7P%T7NX+@85q
V78`cJ;b)5|5K`9R1}ve^TNQ^>`;?CnX++>Q%jIriJesG(}`Y-lS5LciG*7}%*){n#e10K_x<B&qM)KSd#Xmi-!BkPr<zO;z5$eN(95QRk7Kq46?@3nt4eO?S>H+Q?Dfguq?B~N=5=s9rr63B?L(I|j&+n-=0yvt
6r=HVg_@bEKN*~Lw`Rb&uAk~orLslV-Kp88cN<57jE$?`Kp3-foxEac?Df<Acj|_Sttvrv5%0C6B;ut_Juo=$5ulE+;zwWfV{n?-9pxm?DyCKSEwTAL**O(}>Jv&MY}kz=c+s0}-XFL2W2D+v;nU75zrE5%h|LN1
Q7~Q0x1OINhv&}w3#sCjBhHwhj6iCM$Zy8L70DUgwlH=Yg<OfwN%bztRAuJG*GpH33qY|W7oTJ_4ANSJhS4&NM1;q~lX@nG^z-oTtm({|hoA4yp4N#^tk-35P$L*f?#3?b6o$0YJV^RkQE_L0e_MVS7yv_4(};w-
V}IARO2#&5U8bdhEptRAAS>EDG%s%aY?;+Og+k{z*eq4?#d=0U2Z2iPHIMAjZFMx173@P)qT#+A67HCWoPNplg{X8y3^n`R#MGKSk@{DiLKUn{$aFFe?OGf9e9RZbVL_Pq#`+<Jcw1RTj<+}$#$xBlA-P^)P(pin
V)-bXg5w8=v_sB8ckj8JC1Lm$V*BA$Vmye}<5#&fO0Ft$a}~5VoiAyY7aHHdFgNLGUkc_~+wX;kZ?%B${0$A=UN01?OQ9z4`@wK_qmclw-OFyv@wHd@ifIHU$fJkYq6=Y?%%yO7H$2CIy_4PVwPmXGIR4e*$=Dk*
PS-Q21|5zy#pC=~`{??j7nT?EgFoEZ4{TU`%U+k!;k#GH>6>)POjq0RKLi$zgCEi%*p7QLJgx_;_87NqFQ-~H#u&5#Xt-G*L_m~PFBf3%M^&LQ8PS5Yx<!^`E->qMh6m;lX5!PoZ^Ky#BpZ-~G>MSsPN<_o%OO8b
f)Tq^=anerNmXLNrIY)aqRQ38HqUy_+*%+qo4?*sn{%ppk{V@qG=zk;gb{*P9`lCNp?dBl`#zkMOKo-IF}&RMyY++RrzSz?G`*}1;i^@T)AN)*X0q1%R`%c0yZwZ?^X`_bGcOB`N`^8?hb;ubAsgS(_1a^DS}VR2
AJf;MsaD3~|B8H#IMaI!2lsd~o>de*#XgXujwYgP>iwNaRy3I-EiLb5xED#=^b7f~u@)%N8^_f!G{iNd_mof9xC~G2I}%9Ne`de8HQGJbYh+d-P-6!J_8*(>(sUf*)2V0>u3mU4ZI!JD{IIB29ngpLAb14nr3XR2
bQDf<5Q1=3lgn@00V-P8I`pK3yV+4rInSm@&lLqxX!|V0pKn$Xgt!N_PAc?Ni0;55M$U@jl#pM8YAAk_-UP6{=^@TJ1-#cMv3YOw_(7|@s!gWdc@@~M2v8IGa|m~j)nz9&PLDBYMjCvhiD-=SyBdLg)}5ZU@sTMc
-)YJADYx!KpthLggGf;~wq0_Ua$eAt!8Zb1dt5EW)WMww@uCSzI=;gD<mM3<Q~j*+SjiYD$rKR`mm@vi?Wjem6nxUF;!tHp%^K8MRDTJ7ek}HnmwS6`MO^^EKblf2d<vDGlVsbF1B`O!0R*w++AxGDTS@VJa&~{s
KN~`ww8N#A<<~Ue>ynMENVPK3eKp2D5W90<q{{jWKdBb{#fvC!rC5`JlbOPz&cq21;G(1=qX&X*mcIq{Z+hLnTOZ~PR_OrfL(&<b0qx~-&Iu9|zt;)^Hu|6c9?FB{!zt5mH5x6=#CqjfxJJm{*Q8wc-czc_@DEOb
B+s^!ou0C`R{uwHSnj-RKJ2Mzgd5GrLd(yr?VZ?@KN-U}t)MIMi2}hWbNJY+ziGly7sW%?zk=o%FZ(bO38ml&MkA#PJaYpSPT`M22V^-!A&Ys_JueYc0pFvA$Yo5|ZpW$OvJI1WF5~aSTE1?PA9zR8(YSAKV}~ZP
kCTwh6#3HU$F7DB9<Yk&+xSoMxaqGK?LB|l)e4sq;!5Y7i%8MN(MbGv;<Z@7j8mBspN4-$p5VeEUo3rXv1@HTn}QjQmh2jWd1~0AI!8TKb@aX4yq}NjUjn3igjRMPjF^IBk`qmeSV634u31k4<w>lWAmL;SC)6X>
{;<BiVAB9oiwT}Q+X0{jws(G<d4HPL!p05f(5O3Q<%7dVf#UA6Y8IQQcn0PkbE=K=XWT0eT*{r8a&K>0dpx(aWDYMHg+X9&d)i7z_|7B1;k}Tx@*$NcUxjeIJzw~VizjG`jzbKBexWnjpqLcGmwt;o_|2ZO5gjTt
!OIuXH1y`$_Rp707r*K#B}?#YS^K2d63O?$(<>siY>Xx(tcMNE?67bDLf0AZ=Ask=lzulF2ZUYGibfLpcW1>l7{;jrd1b|un(UjNB1|zqsx2Cgtl}&iRpammVtYEF*|}QYV>!*<pJKj=AY7L24}MRqsqM3-5>K!J
e4R*aUQ91BVEkCnqL7jDfEjntt%cZ^loWzaUdVbvcRS3}tvVyz`M%b-FJqA=55$$uD&5_9nQgr>GVwQJOvY{`ni-Kt&lY+hUN~gTDWJ?On3+CR45jOADE2RjqiaY>)6}G;z})b5^RMld5fTDh$*slS`j;?6fXX?*
XC+-3ISwU{$H6t3%#XwqgI#1xWSgg61v<%d8>O*A5Oo8eciMgYd!TtOMDwEdhO#uV?e}s22)~F&k4AZ@8_09=o+;_+g-%G8vcQ0^e<*4Efl8hrCvb@tFCXi+@KSR>5XBgLEo}2C%Vrd$VKgH#Q`TcE_j!8_R-P(x
RXtp$+~44d)cL_6KiMF~pZF?I(EJ7s)+zc|mzD_@`j5}u>~lSqSYqKlEJNc@PH!W=de*UUQ)-JR`YKtwGbQ>r$QSn=t)j7d@ik7}ib7hrSo2*eL$YOEWg0=)Whq5ebd<WU?B=G4S&*WWa_`ts&A0A6&|+#d-ii4n
_c5;ftYDCRsY>XNGTEA-;Kip8lRqTAQ2gwPb9dD4V*)r>-tSgW^+kGZ=jYCUgxY-e@1WqX{V0TfI_%pfU<Bchu=+9viBldmd~OQ%s4dAWy)7@lxN0C0IoM|Oi6GgGnn<lJX%lE#7Vj*iBM8JWkS*!(Qe_kqMTAV$
>V%$7OeZZMZ{s4d``M~`Rb;=gD)84<MLTQGy!#z<L0p})>x{tL#S=x{;s+Wm0Jv>N!$H7{ThvAYObr)^QN(3Sv=>G$D*R(iMypuW7x2PDWfjUj-{`XPK?QC~oa%-xDA@SXa1+?7Hq_H3+rxqQH<;K@q<thqT-&2o
FmEEdXD~UrY{>HDNL3gFcq7yC%!p;VDsCBh3#NPms#QKb?D8<DnycSYq;O0(ieBXn*G@a4M`l4HNH-kfC(I@eUnPW3436>@ys_`2^Tw>JUdReyom=lvgvvP?8bHY$sgo&RhyK8MmqeMW%u3J)Dh%n{)i32DLi#Y~
SiH3240_^X$xevG&!mWG;ZX37KAhf=bKRXadg`*3$TWhDrv^k?d9S;AIJe|ZyCjq{FveKqdgO0|_c`RPf1;1n_o7UBOGKR+8JqKR6S5??2C_tj9y=S~TQfgH=4e}C&x*(*z`*EyF^UQy|CAr%l9Z-vfO*22+YIN%
@u=tu!E;47Gi2GM0&xveT}2*KLIKrybi!!mNWfPN+>hXdt`|E&?#V;J0;zyZmYtJu$H_$zr%guWt6()K+rdMjt=7~YIOcH;)3#OR@zQ0wNqU(B3ymaZ&!KZme@(jLu44DJembB>G~lugt2YVvF-5;Njo=R*`Y|%n
=b`_C4T~E3JvBzm^Qkels&5!Clb*!#W;)Q$kDKPx$tSyzdx+nB-qT<I#cKfY>kn3%6(4jAttZeV-@t9)ZiNA{sJ%x2|98KmZcV~Ni}h*wcSiCcj86`O-)ZMboZuer3tzE8=lH>GizqfvhP+l0X5@;Dy~Vz}{EDie
AhiAkvVuLU<bko34=OxfJ~~p{e{Kp&(6gx!z@XVIGjV5YC1%~{Qh$24sR{4wlg<kuhcGn;JVq@<4>|!=&_~O&@L04PjjzLRMiw=RZnqn*idyKq>C7f({+W^GKRNwZ$tY>43^19DpIg0ww<BHmJn}Uh3}YTl*wmB!
cfh0O{dKgSETh?oq@O`e_BFlqQmiDiF8{Fed1?x4CO{Vw@hKy4T9uRyr&eV$0<Z%R_1((<7%PGX7>oq(YIQa0h*zkuk(kCyz%1x$(Zr#=cav4#enU(A^H?;VK?_7p>m!n4flnfbu{E=Tr6>!a(X`6pKd1~_L7wnA
EnBFA{AMv%bo|1(i;?)LMMo@XqZ#x?Ep<n1Pg<=GQ>^dKO$uG0PsDxGNQJ^9iMmWxNZt1^WiHzfpGsG>9_vf~m%Bxc=*J6Vy3ot6JQ#ebNbmXWV45Lj<0Z1CM$te;WpCLA84n(k=yH3>n|*X8#<$yMf`YWdFZuSY
OGFtZY%tQGU^AW;>nw%&L~a~hi;BC!vEs$l_4y!7)6l0&;TgKJYn`U}L{)$v_(cA6&^0_6K!;V<^zFNkXiY!N4cSYl==L!%^9Ajk96)^1L+uV;5e@HAc1@zxi5;{ts&V;sXdUP3H&6<+T+l9jq<Q~Q%%2tW(OPo#
TWmq5q6oEyk_$g*s%ex529GzNt@$03)2lh@od6`eF91HFxAEwB^ivLdBO;N49}fj)<ZpU*9!c5UFka}|8<@J9`t6|TFvCZj)q0<;Xm@JOMu^iH{uDybojN`}#N3SJ+FstTUSSX8HT&IdL)#I?U?!zjrG^NUBnUS>
?Pu_!N}q7}aVwR|eJhK7dLiqH%Z#hRi6(G|bHkM#dgcMZB;dGg0O@e<>0tHqq>z6V$I%eA%9(7w$u)dVLSQeE$VG*(3w+0PHXhJ_Q>foW7Y|S-VB&5b2f+%$6F#>;CuuaHL010^$WK!9`HM7#@dkQ~qF!-tmblJu
Q^J&QC-ya)%3L?oAO-IS0ONqH)F79LlL2a|f@Rc|`}zs*+k7|gK#Q!}r=xRXNh`5tC=x9n=I^D#lCBcp!Swbsx1c;UJ|TD@^y0}#O?o13!MS-dS+Zl^tB;>rux|SLQ4WU1#56!lJ-k+33&f5Y1_^2O+H6y7&hh<4
z0ge_@u(_4J_A`JjB-5(<P{k;eRK=n-FVFHcP2SWChe@kqUGiF)3*$*U9>QUg{jkHQ+J@a0j{2%M7jy`UT`;(>ail1!POOVTOcHhA}qqfHg>i70lS6Ds*sw$Cd2_cgYdXlW>*v}koe*mWrVX%X5EsaqaRcfyypl8
(9$+V;nvN7Bg+^W5<xHTbv&WKxWs^lWV|<UE8e2hdW+)#Z<(VQqFCbZE?^v-PeJ+94cTq@z~}Y~g69Zc)sVcMw<u~<VfpVv`z(S0^DIeBx2j)j8nQ1D0sV)l5l_QyDZNC63>>yEvc#LmgiST-ratTme<Q`^T`ch6
6_N>leht=1l&~H&2m8(lZ2cUh)$>WmL?>NLb6~*+Ek{)bZWO4>9v(BMr1gN7iaw32;29kYJwq@8FsVrK^37aYMdr8(E)*B1^!*qCD+yfdU-e78?<Yu{tiE(pK=ly|tn8I!GDmgit|?xcd2?7Y8(R>xT6$8moOBpQ
8kkPlspUtq<TF$N)eHt@-Y19bW%eaC*=GAv8}iSLYuMs~c(c0ORuP>2d4FJrEjwWc^R1k@7f_+HrSiTYz)mo+nuNe+j7(DCiH-xA!i)>Lk9*87eUNc-YZq*pxE1H20I~9ZzNvClk?oQd@P!<w!)d+p-V4B1_V+U4
`;zJo7lT{pgyX%8?n(fvcC+Pf^bju8fwUdmfNQHgWXDqhEN`U94}EsO$es$53lBNm{;JP7zwvpSZJBw92>TX4z&`h{xc@&3=$F!FkizYF0fbnhg#7R0)*$cXNcA;+&JR>_Ig__rtc+2rFK;5}Eh2I?(yLWN_v>F0
-6CtIS=Pb5!SO8&Nu-OMzn2qp3M!?VpMA`H;xiiUh&$9HkMMr0EN~=3@8UZuGkI4C@3@<c?MG8prio3z{FP-dsMPlRFLzq6cwMg5R~8Su_8;ClQl9gzt{@?;F0c)@e3v!-mPSIRTl*;FRr`=f9e@U7pf2WrKrHs$
w#P?4k{WJ7H46}hj81E*G@Q%fc{cg1vl8sruJYs==nt7sFb;<PrNP~xn=F>KX>^CS=OU3T1QnMysQ@3`UUL)b&0PaWGM(IFgUnO4D$YuO56&BVluU4q>V}Ua?!>4FUp+z+Tf=~|QoJrh2a!_zlojH@Ik=ah`ks_|
8U?;XhlZ25^ObQklky)uK~xCg@LZ$BhheyWL`&^vfFyjQ_mU6-Dcp@%2v^26;lJ!5`gl9Au>l}#hXZ*V6vCxTd|%aB3zZ}^IPMbT>yW?RYR~s^eGJ21&5dVFL6n9aRAVAN&7yRu9w6ACe>;Xoq1#|G86%5X0EbD;
&J;T#t&<rvAv^V@AIZepwq79#mUWHtvUxGgLt{jF)>67PL*qe~PbUFn4L9kjKp~KmsNZ)a(~n2KA(N;3uy*7K6Dz^VFe|$-3dwgUFyp3|PoY-x4$m>o&r8TUf8R9*489X)2i+L!;dHYE#PK~V;Gx(Ye>`Iy1bvth
E0x@ZgV6TmR$Gy`Kjj%WZq7!#{+<Yl71v><>e5yKQnofSPS<V~AE>3T|1hxX{dF5u?cN961Fb)^@isqC#e{bZ>hw986Cm(I05h2uO+XNR4Sy(fxls<t<1qtQ7e)_>W_uAT)oo}i3_)6_3Iy#iVpmBq!49G&-QO1>
JcZeyg5qBOrQi?T9G*OiveaEY18PltIb(%!SKweA<h&SmlH=+HiFZ1rXNpG07uC(m6Ey+L0=6Zshzg;IQQa?d2A`%S<Ab<VYiNCR@ld3Yx=!s}NDH^=m?dyxS7K;D*F^OM)WUz;yOV;+ckL`l|92u)L~20ZTQ;a(
z>mitG+?>q5S5;Z0ZuEjJq$FkfUDV?b~;$%F@n8jUQ(W}bDEm*LVUh7gQz*#fDJ2RxtthU=xjiUC}^^|!%DOPd1z48@<~6Wb38x-?JBSb%fdOrvrKk@zxafJzr82184ddmR<Aw-^MHpk;nCq3ZO3ke)u_|4w)IP=
6?cdQ9T6f%nSTT&?lOW^MQ8DD!_v<4SH3B4KXbG6hCc5{$4EUX;g6%hJv{|TIWGY2armuP#Rl=tX$}?2x#8H!w7f-5qtW(v>pWzDm#&;W=~+%ju3{j)Mb-u<I;6`YN%tTpR-vzo2Z<14AIP=J!DaqBr+vu;+_8k%
G_ORACNTU`hh#MJY>V&T=AVbdpBPC?0!wADCQ9gMpuok;On!CG`e1<lc4ElF`iD%2_#^F9amyZu+Y;O^p6^T+n*KxET64i6E{E4Cwxv_GT6Sa)Se;dgEGd`%F4@>GA@pD(d5<DEZ5Yp~d<$@cnPS7cw=XR@u`_;D
#JG}*Z^H_hXA`L@*NTSkB|L?#iG0|8QXg-rLHcaG>vsJ(sXP<0AQ<9FV~-B$h#Q%>pk+bWec~YWmN`4s?guXk3-(45m*;4|pDT1VkDTtq>Ja7hgiYh-x+ty?id(SyliOr+rLPm{Mo3x%?JV^3hGO3b>v-vL&bgth
z`U#MMjvSQ8rNIs?gz4Lz*92~e`X#0%&8+Th<kEIq4W3n2bj0M96oI=`5M6Ogqo!bnJsC^YP#&J$82}T>g;YydYumwyBLU&Ee1t<ULs0vURpL%$Pv3$)GJcL9z8n1rui#b%rBYIl0GuwXl`)~p)&iIUeA6NX6<3k
lNyW|@__yf_7jxX8H9H4;%!I-UO=Mj<L|Qr`@xwfOrlk8W}%`FQR>T%Xsj}SlcWpQ5%C=XmQKtE=nP<;+t5vqnFg?@5*zxB*E(KujI$nWUD#K#Hs?=vk+b(2K*{^4ofYj-G4nwuwmYwdh!h>h{puxi-{TyswQ|Br
mKJ(99e&$B3b3UJVU6~L9BP>9n;q|{uQk<@)U5b+@JVn6kdD81705KX_)HWv>;hC^3Kznl2*1~?tR#q9Kdyvu;!~5K?au`o3nNb95g!m|VT-CSY@TXn?TjrJD3m7nA|Xu5g039z!<5bP=Pn!~b}mVkdpI*xzkWi)
&(c?5t*;L_g{cu0@~j+#QzgnKqs4{ScO86UnWER=b~t6OK9=Fg`}UfOf)|?KSWQ5f-uD-)u&^=72>TA{d2d|45Bl~1m~oZ8fWSR>PEVQV<eOTTE<Kk2s<wgj!9f^`{;#ISkQucwS0f<K2dn)Om|Lh7N|J>)PUb8T
d_GWW{(a}=ROuAsPFMp;Ud?;&)J+YVzA{alLDk;UEX`2f-_TR*LS8CSi!6z-G9KH>2}IaQnZm*1#fxq*&0}1DJKPQoPnf<*`=!lyBN_h}yqZI|f?C@+Y2OJ)-7&!D6_a)px8K{%miR+V)n;4YJi=dwe3uEfd0IEZ
@&me^;pQQ>;(#=R$6L`Je*-~{q!pYuP82>1_lN)W;!mJaHbPu%i6E>Q-?&;U)w?~-sT9GlF}|(S)*x7iS4;_Lpe&KBz3N-KAPJL__#5We+Y(YTk%2uJ9~^k6S#sj#%5_`HOxz0YC_w59T%|!mX|Y4sD~z+A{IHr>
I%GgI1zI-{Q5uu?q&!C{cMgT3V*`f+I_juP6KzLHcvbmgx%SkcfBz|z<D8k&;j($u6XZO(&wE3V9Z1J_Fw3w%C66PElf(z9PuVJ+pv~ak%KsXF*t#J(e~A7xgSVoR))XI`Ld5bJmx=G8q<A6&0v74>9GT#T&j2!S
RC9Dv?+YdM?^CIA7d2FsRhJ8$wj9VM4Zi0l>wZLy)$dAM`+=L!3oK_u9Ui@8R669<)^j;GV7%Oanz_SAV(w}kFUlRgMkGdAgLe2|+1V;YHZ#|<OnQe6>K6zc<ZNU#TX1wPTLD<B3Aw$0Y5tGKCScx+JN>y>4=I}}
`IwG$Y-zYj1XpWXbrI+@Oo-kwiuOW}?S2RJj|W;bXq&7BrS9Wi^GwMvIe`6jriA_b24B$H;|@2BBAgJa$A6dP>Ei!Yo>PP4Zc;)=0lcZAXy2TplH~bC`X;>Mel;)j4cQX7MWPn|T)N7}eomAR>WlN8r#popMu@BK
j_=b{SPj$q5FNYuxdBb~LR*0L70*MlN7PLXB@|9PAxVLot4<*29c@vz!IgdYsgHmK0Ai$E34>aOQh(S~-QoFl=oK1f?lp~G4@LS@Z3>zSXc~3WunS3{o}k06roeC~D#zkTU@!q!#{xNWaUq{y#ZF^sQpE(yi|UJ}
l(^(^HA%g*CY*U=hrvLaSyuwn?V0+Amd!eUc3*#aN{JF0+x_?}Zsnns#u#ltJq+D$ozPuS`g?-CR0V#{bQHCie|Q}!gYCd2zkFh2j;MehW86dU-j0*?fT1fe;-1Z8wxX!y39w$HQs@uGqv3Y1^p+@eX?J%E4?inh
IHjEthOS8t8c5lj_S<POa1=Xu3BGU&>=VFE#j;gQ*uMYxf;wPDo`Z7eiE5jN>LXf_GfnY!(lYR)SeERl0(jP~p}m;DWfsk_0Ii;vT6Tnz#~vb31h!3}ETI09!JP2qW$DFjS|7u*j$Ozm;~J}PB5f5ey{QUb18Szm
XF>TgjjF3p@c#~7uC*|91IQ~k!XaC=3Li9*bAgxrI?idAaA_j~mM0Nm?!;jy*EdnHJ=5^Pq>^|FfEH$gq&NFwL4v4+;Bgs3-hWB~H@<K)u`MB0<x8nak&C9-*1WVy3wEubik)%5eE(a(H;|Zz?{Cgo_`a0Kt^Q+8
rp0FO_1EGQ&0S-t&U*1*N=xE*Wm-n(*5Z|qT2wf1K`Y%GDTt{vLV^U~hkH@b(RA{<AZ{$Sd&k(#+~i-`{-CT2^2X{{;6pKAuo-Ed^0Glw1k@fHz0(IHyhE%^l9cG*K`W>FV(0V?tq(3<x#I;eXlUUvs)aRJeXbF~
PTUXE2LU5SSRGfC(UUN_uDyV2K*6yn-k&D`(=Sw#lz%^0sHPQoZUYsh^pY>_K<BF~R8ar(&a+M~KQHIl<)N*<R6^&=_zHjB#{py`f!E{mBWDHpOhV7+fd>aTn4S<Q!zOdJbrzhp!7mQ)fiZ@p@I?W~nTH?KTz&7U
<v+7-L;dv)Z_Yxy549v?nvbv5&DI<@etOEeMB=DVE(!F7tn<w_2GC^Z#NJ0-fJu37&VXxPd!!=4O(=$LX0)cTfi*E)3rF$+iCEs`l8>gI%yXE80}TQ6;Gyj$Iv7eL6y)JwM=J(t#q8m|K_?Bkf=24Zt<YOZ5(8%F
OYG6!(i$hMFrlUC!oA%1cHWf4O!xWnZJXhMcyt3wtHhOsp(N2Ye~>{gF!Z+aG!4$PHzI@Kq51*q;a7Q|hlVgl%P8GR>MOl85&KdkYD;9xqHX2V_iF12?REJoged5Y{dNo2!vjFLfsbi1Ai*kSA_VEl)^q}ed}dew
qaz+^)aA27Y(%P;-r)%ifnZ=BVwLD;xh+b`=Dx;wy(cEs@4y-q+iGk{+zR^a9^2PgH6Y6kr{9~%*W_3NofjON0mu><I(=r{_nf4H<2sY7YzNpjJ}!7SxBRW><d-{2C@=-1)jD#*h&O?<{E()jArGA!LXVN>Boa5`
+EZg!nH&%Qf_1H(^*swKHdm-KY<Zk9tU3@>a=|~KXAr1JiN(CkuiDykQBOofaF~OJ)j}-9%Rv^dcyIt<9j%3q=2e4+Zs?t+XDZfVZ(h1Sxo>f!McJuhqTD<@*XWCMe)MUC{OrwZC7W5JB^5H3Sq=~7WLIwp$+cmP
OcT(EEK-rO1BEh#?YIAQOEUP$53wM|GOSl474|3{isfx)&aapvjZTlYB(U-Jdp$|98wR(em=5ocm4<0PD^9zM<+6AY0Pr|4f^U71ZP&*l5v#7jbHwebi79CPKK1B65mnO(Q$@3Wa?{c}j1ScL<*kT5071mT%M47|
+`kRb!cQE+>L0J-Z6*jM#<Ujo_qF&PHc-;)ES%}9_2(qOk)~khyL>Pzf2wS@`9d0CQ4ob3Q4^n|FH<g;kZ2?a<Ht-^S3%T9nI#4~G_d4tyGe~VO$03;N2dWXyi4GW9uCm9YcOkGgdAG57mrqKKtUP8R#By)k`HO>
DMy`P6+?UaxJp-{aXCx*Y5^9);}ioW>3tlw$rxi-J|j(x0E)g3!MuN}!sd|UXjn1<3Akki=vk-duik0{i_{7p{>I5jv#2@JJ3YvRO?Ur~4`d_Q35e0lyK~!hJsuX3fflw#nKNtxZAuQ)AO6yN9C}du1uIt*<~Q5N
bqIo!-<rBks<d~cGz;y?7*{Te>CB$sD8xr_TZ$)6$WH|ZGFH8xTg4>M4~e}%k*_{?Kp>+P)Y)-vMJpoI34<kjuhKWupVg5p9}sCP_oQ$6<1McJ#?%_Spejq)n8R)WxY~6E&_SKB3555e#p9NNOhzfXpTUM6SQPiN
jQgF9Mib~G=0x%EIg}Ct;pcL<Nf96EO?kF>Y|AVG9ht1&w|`{0H~g)g4PKQ8hnatl^p#keYUOY}V?JafZ#Lr=%R5it*0G8L_2WqKkpu2-F#Hkn+A`>d{Jh{+BOb@ZzXwp>aZ*2)7|37PArW^eQI{_YPuiY^`S7?#
E<&M4l~?)KQazBTXs>PML6i|!P?wJCI?wuVcNyXescYDk<AQR3gyXC)*9!-FNe>3vmiq2xss%z4ra=a)rqZItHnqT7puXh|xa7#WtNP~UhtCXU_{{QOl<nN9_dhH6xhx;;)uBYj^Fqjskm_raDQm#J{SYf+X)sla
G%B)nk%3VZ4k8NMkP$#D&i8qv0aeOD^j)pe1bvD0Z-)0Ek`k#4F3(CS7tl?R75fzshWZKe)wR_I(5p$_8e;>&_+?@cG+fXF_xRKU_i6J;-(qOzkV<D<yIxHr2ceg(`Fs_>;r|r0(kf}W1ww*-?P9KJs+MGajy%@a
B*iVLmEML6N-DZ*!`$cG>WtfOPBe?E#OQ}Ujd87T9FIJntv6r4XQu2fvEG-KFuB}JH--CFIHfs^{!BaL`Q_gjDPx`+cnVO2vU-&w9;aDN{ftpjh5FLoBeCaKyq>B-j<&+5ST3sJoFUwvz<;-^%Hkhbs~4OATbMmh
L({~S-`<Ar4zl<JPP?jLvy~{{OC|}(_KJ6fw1Nzcw~V*^<K-p5pJf(4As11{ZbJX<a${W}7??Btuh2DUVyCf`|Mre8s*YcSm-sU{_$vmnXO+tzSajKWPCdG~dwSvmL)0wZtNaPImZk0|4AW71HCIXU0JFkGVgcUn
`(Hn@p`~MyUqvt>w};WT*m+HL+Y>=NyinFI^SY>ip=r<u`5k8B*o&0=)_G&TA}ID#F0pnFL^aW}2R>0W#!?X8jp^En%6Bc?DwQqK5jD6c;*%&BDf*GU8Ua*CG72r;sP#8XSS=qM8ld2mrSD*Eg0Vf+kYTzn3Cqx$
mm-|Oid9#DC_`GxFqOPeBv<0Btdo~E2;hVUlz%U~bKK!x>>MfbTn0o%9z5F{{!_N!Jh&|$99X)4+epSfndVM>`0n-@#?9U>C$!8Q$I^fy?8i?dacQRzKkm&u@+ODkMFtX?-Q8#d5nF2&*;aA=W>S!|TzGdThVogu
)MDwefsN7Qm3@}`v?J(2=dfWWfhvyA8_t*q6pqJJC)Y5BkRV3QgX2G$is0`FyT-2_th1-7@2jv_CT59++bj4L!Y5oX4KuNKN&U%;qtXTCAMM;6g?I{tN2!Sl(nL^o#{L+sj9kO2{?q@gG*;Pc^Ks-6`Ypi>P{oKY
vJI7W%o44?7#aHjGu(ADs4V@+nuP=rYz=v4vevh^i7=)GM9o0&zM@wM>UIUb%&GMwKk;WYg*S{;A}U6QG$8-KzPYAKXVi0bE+8y(NOA<XBeVbA5ob&4RzpY#qhVqhB!@C6F_&X^_(1{H(knVbSuGFN^f7jCC}8oi
sN%`CY3b+e2(U(`n*u>%Q;K+xM<iKB8v=cB=5-1inQ1#<N3;!qIBN_8!vOh(EA+d&jZ{ThRWue>{=DYkpdjk;kuv@*vaPB6c*b3<hnNzc-k}MF${B0nrqyrw$1R7#tNJ^^q-mX4=u8K$l}Fp|A-IKmpmw0J_bkDb
yfwg7ITu)luXI+hx}}ns(-r*u>UZ>-HgNQodA6*~UiN{2PJ<ZCX@tM|iK3iCS7$t`?6!$O5vBXL6HYaPBnfljTmi5ECqmw;pjPJY8;{=!;|dfrGfThJ0g#9zT1?>uTSc3x%x{NOGGLutX(ojOBEDum9deL3qC$3u
iSIT;fm*~zcAdC4it)t)&Xc={nIyzrJL7PJK{WQUhF7yBd=FsaHavcCdeDpy=vg~6%B|7<4;W<{m7zkCF}!REn}#|C`5*P59pe)tk`BA}LmJB{v!olbYh`6B9~hm(^ceK)D@ZZ-s`+d#V-@bWvkw({oixiJ3A9);
kt9?0;q(mEMFEOQZ??J~T+!<ZeZS*sD@)1Pi)bEXgI3AIJGF=W#*z@sg0SAuKapuE0LFqLZ<I{<h0R;UeaCt$@Lbrbd56Y>aw6#Wm0cQG1nkW_3h}CT1YXUS){E7YcX5zyucjMOT&w<-$UERvdMVDOh&mu($=uU-
11V2mR`7b)y!+<a!%9^${z((IlD{;m&I8URq!HST$N`gZ3#5zY>YeTf<{JAZ)7+HZuZO27*nwOO>q{2G)6-QOuZi^mShT9{8A;b>2HCgAcAq(>tfY8j{oDWKZ)SzR`t^3F5Eg4KkO;TD^4Da8mZ@|Z$S?>E`-d#*
QeA$UaY2AbaiVOKY%hnAzM2sx3634OvltV9Z8`8wsub6x;DXlP%k+e8?=<RK$IYHaJiv>!R7}M)e9nHFzpZzvIgvu)sY$nE2N~}W&46W;Ir<;#I<ia2?=Q#yM-VAYVBpwN(w1}<CqE{zI=XcDr6>Q7x<EbWdhELW
&+$xO+87_RlG@+lMXH{+N;!%U5PU)7g7!TWG%1Uf4?tRU1x^5O47^<g_c1{YtIb?eOI8LbNXjXqAFePdq1_=AD=x0cWb>?kt7i=Xj&Pt40AN8?kYTxL(us8f6LphX$IIFxSejb{Cgz-!hwkiC-;KRh5A3%Wd9c2N
5Xj#<tO0aC?a4i9I1@?a`g5{L7TOVOi2E$On|p}vemgs@z6<>+YQUShD<ysw2!d<~r#>$Cq=9)s!KJ54Gm7niPd8EXrJBzBJg5D4t@(#^0b6z4!B*1$k`1M1?-^teH2P4Z=Kk}ukoJA-<3w@<-x|v=ilE``v<Cxr
7?CJ`l){o45EMPc4na*u^|wYU@4cn<?C*trFGBnMDE^Gw-W1zr>k(M$$h!{ffM9mXinH+4MDK9#`2Kn*sk16G>9kQe{#+O4TJjf^>Z-To@aAIsEi-6%E~j%qSYQq^z%ZxLzOMUWIS$P-b0GtjA)vx}k<Uz6BuZMQ
oO^TS#991JmD1F>L5@oiV_b!rr;Kl!i51*HJUY;SAt^pp5R}hOCGjOcVV5}NHtI=;0uW{J>~5`RD!x~o6Tf#M4}FqJ4NGB7=^HywgDm!8N9J<(3SSoL9Cb2PFth^{a5Fy3eqDj+XXbhm6pC8u(DY)Uj1g5|$K^WX
VC_yO#A1DLF7{JS=qUf!D_a?KxAJkaJ3~zUS*O>bpVD^K&n{Ysk7(Pd`?=b2{@QQfR81vYvzoE#w^{%FB*Q=ZK^S-3R9U`}e4U__fRbXoO4r(3^M5CF816!39Re^O$(l`N^{&WL_8)^Fci*zaNF5Qm`t`=3LIJ7p
C=#!OTX<$?%QSmRhZIz%L%|U4S4+iZu5p#th|roarCMWxoigu_Gp@`T5z)R9lrO9v$VdY?jECYZNMcQ2eD>HRe}!aJiv?FgC>AH7K-p_HO~PG@5~<sY<xd^#9O~X@{mQqzeP*c8fHY<9YZrY&E(VeZ*ws>wAN$9=
Gz$0tyV0nFsa~c5r`1f1Cm0qEw3VvhK|xMB`)~&T-*r}kmK(pwf~-*I=0P>rXYY{3Pmc(5u*2@*6eRT;eZfHMVx4x1HV~!**m>eS&NxH!nJB^)0uU>iFfq-_AQ(u`L!k4U7zMb~#e#vAzqn2>i%j{r8nyR^`!5ND
=lzriTi%Tq_kGtK{DblahP{hyg~`iIkzcm_;KSMMANFdl?3r0h?P$o6{~zlpnXt%FTZ46&cpC4rZ4(Zg^Yavwi4ygrN^&53*lSQUUkzM{pv%I!Q3KO0*@=E9`DaN?yrH(<^#+O2te1ou(UVinot$wbgRo?S1ZI7U
kMXp47_zti^(qJlf-&sKp5^?N@}^}PaHGg&-41+D3*(M$(V^|4?JT=T7wW;t1ebZGKa0)PZ!zd)bp&B@%?}l;nF){+ma9EGd`3)jOj93Hb0rDS0uAUKgoLb2?Kyqp{!A3FcPqs>RtrTN_^Ps$*D)v`U$bLP5}C5m
R4HY}bM%0-1OkLOEVU}lD>AOFtW8doqcbe6xQ@O^caKVs2tnE48{*CH!EH65)&3x_lsMo!rnV>m_35r1f18k=@P{05^gGH4W}wrW<o)De{V!coVm#0Ra&!d<aJ;EanO-bG`|uVqs7<b_sV|NTKr2MkY^^|%eQku+
jSY3$Xh<twr#qBwAqVDPZhLyz8!+)wRfFzOjK|q-Fr48>68sAL9=Y$;-g#QeO>D+gAIIwPL3IKA&_L_wpRpS}UM10E7=b8I!U-OzIipPNB1N`^NVHE79c5*w#Z{L`2UQb~{qo_y?i%k)-=4kI*SM32!r3Xxu|EC!
ZPSfPvITKwE~z`>DpA*);x9;}L8WOvpY5wGTYO&%-m=sdPt*umo4y8aAHH<9g8(|p=s>{0<hSi9hz7u!?gxE`Sn+S>W3A4>gIYXN{;-kg<}9`9wlnmSPpm}cQ?2Y&tgb{LALJ5c;EIkRzBP;nG^3PzfeFG-(3D9%
+o1{q1%hHVb%torM>lEcr0U}0na&ia$b6R1?U0zNzf`_kpfyR)w36({<2Yb6Up0AtORFWb#i|!9U>9d++3Ki9WxZBUDrK)T{Ayf^Q?Xv@DqxdzgD&5^HPv1XFrdf{ojpi?51R)KuhvU+c46wiD`kn!GdIlUkC|_z
10spQmom^EOoAFw`IE!ZrJUWMKWl>JAjM3z#RFNg<fHk&Mc{JxBaN9Yp23MxkI+4{d>xVcH$d?c_vYWWiqzYH;`O%k=MWzK|K{uaENE?pXdL*Y*+=7N&Y6@67eTmx40Uz@*mB}>8LJqy-)nt2T|}OzKS5;uRqbPS
JN$^yVmbr3S<YL=7Ih7W>Yx4wRkwHO|0zauUX#Q)-KV*BOo_u#JOpaoi)d}Y;>4ctXUh(>emNq3c6;=RR+&&-@|)k_al|DC(S1Z*Q(7-BHafhl2*Az*F$x`lE5CChtp@9nnIDcmnH`0Yqh{;*mrx$scHh-6&xj;*
4~&EF?mERA8g1uO;wSmZl5P6nAI8dwtYc0%Qt5xsBx9_1i7Ji@pOAuIe*r<@jcC>=4@{<jI5M%{wz-?gKW(zu*V{_@tL!lcXC#rv`PpE(g$5EXc1EU1Zn(Qf76u5Ydvm|X)0*UKw38fU5ada1t|ho6UEJlG^_vXi
Tz_=2X>}YWtEB1?^{G%J?`5X$QH@eJB4HpN5`jAxZ$At_uH0*)E8^E0rD_YIsbp|$UD9&3NM^?`AmCq9#|x>NAWcG=M4cN`7=<<SY$#82M(iWd;^QKYAp4=7x?I3z>LO5J`PJINLAS_vOh8wB!R$iH{l{KC%d+Jz
Gfv3o-ud;6<1syA`jJqqF2088rQjb_*BSiDaRq)Lzp1JrUyMa%zxT{i!XN&G@<9j&eF_mGF&al8S<MZAiTzonK&6*uav^b*1UyFQoXd|-q!*sEm`!yroTP^GTU!^2Kub8fmQ>t!?(tGYGwL$&c_}Z__|~Y|T#gN<
@NkYJeL-y)hc?k)UQeXWcs&s~(G4HDSUJIBAaR(2**bi>lk$$;E%P}gsGpi?g&SRGr!R`4nDucGxr8)m4V=)F5SL8Yh$BYZZ^Yd+RtoZAlQa@uyz#T#!WSZOe$0wSvVE%OsLAT%9Z|b5A^8+P74OIPo*@2_3-L?3
)ds2g1xB$9@dyzz61+gUtCUepa*b}o7Ui~YrvU@fa0c3Y*IG^S=5D@@tSMdy#{-|%C>9<AByB(TE*-P72Y1KE-z2XVG0Gk6DXpUs?6;OkHqGd{lxJDMzq6-eV<jec?LCN6lJ)em89Ws}l3~1WMz&)r3VVQQfQ@z0
h41=?_gtxd*NLQ&(3<+E_WibM529<btT(+ZNPX6GxDTpXv~t<#I8xqK1UoNE(+AGuRX3(5<kBj(9#_U_N%b#oGa*$%FDG`22OqI?Svht7tNDo>QFl-aPco#O6sXJ~g%M#&Kb9)39WN`%_AGJ|gLYTX<E<y=1}I$l
ic-dETZ{r1>9LG?XphLKGwap3O9%ms-oh-`5hh_M`SoG(r*0@nhS}CrK)>{xIX~@$Nt8bn_ZO(_4NF9i56Pso&9aT<l!=E;R5tZ5^CSp8(dH-oy*{zO5Hc8LiL4OJatjLi{q~_kI#R8R0^VC|d+o;x;u(-s<_V+4
ZG_||cCmDo74XYTO``!u{s50Di1@=B?4(OWTaz;|I&(R$!jnC~Cu!UYks-alQ4(MTd-H%*gb1U1qdLL^wLWbOAPjP%eU8LFFdX0kB^l@$g8Ns|10fX{`ojbza&AWinqs(!3|E@D=qgzn;4r|V;my@R*BJ~Y!wl4b
7Z}FpC_%rvnCgnlbA_-%jp|i9l^e*%EVfgFZBVyJnFK4EsEHe?PHF^lc2}QrmY<36dq%>LQHb;Nh=VEpfYb8gXy3>U-B|yHfNo9lu-V$rew~Ag4CJj)JCwui+TAL<cTm;~<f+d68gzn*VI0Mg`Vt>vjF@s4FzPuz
2MkH-!zL-M76c7EAh2#BeTSEXlycg=L*j#kw->p%qNf_;<GX}ns}Tj?hnwyspg8<*pk(2)Q;TJH6!FQhQi}fI2lK{T`uBmk%-~uAhDU^arvNa<iqZt=QkYcdbA0n)NcB}$hG_zidpcpg*!0DL?&=-k;w0s4>>`tv
sOvh#7Ss@J6W>X`HRkkHrQ?uf{SK<<p0ZAC7_rxwFVy{=mrirb17Y21Elv;f2xtZ5vwl0U_N9qhvG;d{fQbo(>Mtogcc#BsA*xa$?Ev0<>O9&1p#ogJc+tozQb*8k_Mi@Ypasr=*sdsG(h!uirSH4LoQc{h5)?!f
y^AW2mU@^XyOCfVD}}o<lu$TNbB)2%{Dw}_NUH-BqVLM#18NrC&l|laj-^E@0eYFIu5mR5U`r+<RK$Y5j;bN+M#rh}qq&qM;!DJh4&Vfn3R<X4vU@jS?d4f?7&xSWD$OS;P5*Q)pRWJ@_Ez%YJ3a2*pk*VkFxeb<
u)~eA|C8P+0w68XEsWO>UYxQ0EbK*PTTqv8wOpJMUmZ${7W#W8o@-mjr7THvj6wOc-Clot_Ei8KWu1t^Bb8c!PEbJt+jm)MJ^h_193U-z%)|`Ncv__Gr`ZnrI9N&WqH`S$?|BRQYi6<~MRWdlE??8#n%hCjTythM
Nh9C%Y!fWq!rZr^ALGh{O@P7-GW%3kDl_34K|R$!RHEOfXM*&25+a|q&v2F9(}9Zo$iPF8lp6kFupq!|nRWnd3i`T&-z<jB)>&25MI*SpBCk#9{8BK3+tl-&z<r7@ae2jyA3k3BJVH<;MFSyKy2EC?Ev%UoIl?v?
=hnnFngyhYkCMqHPa<tH=Wt#=5w_sH`r!wAlY%Y)!YBJSU0Ey&HKA3E%StcZ4@f~<yv132;~tvvPZ8x%27TAkI4BK}6Ok&tGPbClt@9##!@eAYNkp+g-XQD6CJKNxd~vXZX}eIO8ZSKvJU@8vpy~^$AMZuz-2<3%
zwv?Ao5w6VT7Pk&*RwD#G)YlGP58Ox^lrjByXqBeiCQfU;q~y(Dwsf<LR4UQOrZllR&v?74UXUG`X_roijJ`VPu)IMm_N95rQ<dbvq>6Zs2PDKYL+Vi$|QQ^+=tfpldXA4vk`W>H+OA|1(k)NmqDO(#g#yV)mjtW
h}59Pli+n!e=?7-EEyhPIdI>T9a_9UU_S`5>a*M;eT~&4#4l?bS)>Yv#eJ2F@qhIVrFV2{U#W2-UJh4cL{AGAXBKHs%Qd5x73>V$45au32{tI5irM;07<&*I4sDWWE^KEpOPR{;QBGn%nq8@#C42kbO34pIpf*Uc
!u9I^K}O!bZ@bu^e&g+!CF@`1bS?j!FfA7Bj8L&MpxqN`(Sp1_B5jtOL(jfZ>7DS>>Q8+2KtLS5b%|lcVB5pWEBIq+*j$V=T97qBRVZK|5D^a-R_#g1(II3r#DS-#rPhIA^!rM`2(J0<f~(DN`zPxcLYqi5@(5Pg
Lka2L*9Bu69>s%^M&VMRTou~Z4nXzoaWYc_)nqAlGFE*I;A{e3EN;J*BO%<F72W+W+y*w3Ec>omgZ0gFmXuNgNSsfW@A;4b^H5-z!WU$pP7#s8*JNr>Z;gi{>45`WWPrd8<<u+KRbt2!ZujSjT<qpJQBhl7wh>TW
T7U}9t<c#ek{Wg+J-XRGPgPx6iy$jx^TSWyr1ONl`jY`w^^7}0fabhQi36A~R-D@lEj*}<YeU{7dkab$7*vg8%z=+>CXexWWf*>{Hhj2USTYJ<JA1&FEZvkY*rtr?)yA2ev~4tS$Py#hPm?@%%h_3(%$zg)<LW@#
>j2O}g5R%PfJ4-YayfEX8Wp74y)$A3Q|DomKGNuhyC#L<Ygv7}gI!PQdEmV9CrdeiR8aQ{vx8OvWJj`EN>8o-<(JDt*=+txKxw$L6y$!0qtr=AAA51mOU``pJCq+YYNU=mg0QTU#CYRQYYpt}(*e9Qs%V#t`QOKt
<qfcWqFN~J12F?dU8R9X?sjovTw3=0-~rK+df~nZ&^zZz!Vk)I-PG<AQxlqB>n?l33AU`~To>7ZM``oBYtir2&rF)F`Z^z^YQDo7$a7j+>{-Wp;-N2Y#_nMU$);8jT5;+<7G%C$!-jL~i@-P)(cJi$mJbhv-+2ZS
dx=yk08_!h4{bhag+M6Hn<a#4C!JQyrD-5gfc`f-tq}>}n*%&f>5m(?Gd<>cz^pk0)7lM#v_yfJ(P#HDyr&_(u8fp!X&fAEAn49L3iv(~h#w5|v^|*b%NHcHezY*LI*mL2pm34ImhLh2w{rW$YEwUti(TFR9<CXO
l%zf}9q;RSl`~31lK<6Q0yVwF#^p)$$~diG>*`eDfVJq<R2B4tI@nG4&tvgtny=Fdpg96>zfN#0?Jq<?Au)#l_KiY%Lf+-bFwN!&(!WI(@8-b140Z4D`5?Z_w5)qKHs_0_pR!CJO><X~O$yJy^zCqogV~;>o0-#O
io&{@b><w*xc4&U!ypaBR$|((B6hIJAf7=c_d`-A?~&SEcIi7iWH5;jqHG$Ioj1d?SP)VsZcaH+_kboUxoD>}(9I3!TTJnz2JdJ@yr3LJhDgLi+ro{UbKn_;o~7u|nE)cq_zkjy#&MYDpgfpmrFA`T=d`9|^k8+1
5WERG+zznRlpWa`wJTPPO?SCXm#}nq11p825pFdNL;c%UEdOogAfrO_-C?~yP)0S?GO7N#zzu5pCsq|&hknR3;2`q)WN>#3RhR7vWWAjO+Wl*B4#vGRyBtQC;^CD3>2Yy6Qj#sqObOpBA7rL3MIeuj{q8CU)os_u
grXDEI*_p>Y-t>Qov|A?lNW{lNFQx>wGBA+TKfAhVh4s&ulW(9>`W^%PN5r&jgsM=5e=N(ZEfx~gua{?!ElR%Ru=E0m#D*JAoSA(sO)y_d?CNziZTEMec{_wwj3hreZcyyRw-28d>B8|l;48sxbfXVK}5#v>aqx}
tZ&pa^iv9_qto2!oUD1v#WIFZ2(NT@l2JetTi7Q?(h2<P@6&%)wr$BW`OU#N`q2Bix?fUDVBB7t7CvwJf`R{ze^8}Zwmq=|<&2x;T(R|vFyb1&--p;!P~cFL!Uj{<PC82+-!>VvwpwG;-V>ybXcP^oqW~i%5i+XL
Cic45Myu)DO5WJr9wUWw%D9z<%Bc|%C9s!#HFFhHhuwYU)<NUJpGP1UDkgoduF*NK4y&C>-nt=>+q>+b4k@#_w&7?|YXSGJRQ4jN1v{mrM091~F7^?)+DfVm0ud}IR}Pab*jX1`SehO)K%r-gINO?4&NTX%@P+1&
00h?RqzqpP|2&ztC2-<T1q#{S)%N-Jv^(~#kxF=EVjf9QH>QTHlI=1C8xDU`uRB<M1{(>6neGYxxo4u#wGv>9+mE%EmM4dc+iHnGZ$oDa*U-tZ0NH0>|ALi>(WaQKXL8Rlq*3=^=oQE2T3@skG8uRTg<FD%ZM7)G
q{D^CR!m$qdvFd>_d0P1qq$_^-=q+);?-hgQSzmT;*%DO!pnyC9M5Sikdgi$Q&09hp@~{OB7E!SNyw`X$XLIL7<JsfXXZH?Vv+mwKF$Z<0?)1MR6(sua_T23*OnKbUvWLG+>6gm5<S)A{qJ5(G|29beUa2uM)}9J
i@aw*Ug=->)nS)gF$yq+Ztu2>Cfsy@f~3uJk-#{2mKdzCo`G+nXrw-J^%)-cyZk`LyugtfHpq4sLY<6asqW*GI1uRJ#Y=CTw%-qI$;Of%hv{))3=E>nMr-Y+L2FIgV(=3w1EE}BJ}P-)^qQHN^3`qpBIILZV?qSZ
DII(8u0h<T6ljwSu3MTen$1m8SuOsf_|#=_GwE)W_UM6Z9KY=Bn}yR9-ywlIF693Y@|q~TaQ#4Ul3)+YyJr8pO6v*p;2fix=3{&k@sRNZx>lS@&=fvHG1mwDKN04tIa+WtjIXPGxJ;+E2u~~}dD9V9TE;m|n-@fX
6Y12Y1E|Gdi-N1P^<ynZ!42*s3OK2;cZux=SL4`DZ}3{73AX>h#+23SdVYYb#OUqp+_FBp7ALvZa^xCnn1;IJlO0y8X2!qhr7avkxIKeE@nbV>Qs@ZAi8EAONi$mqt-E_`NE3zwySEf)3Z?y`HQDrPR@@VXE~~~)
0JY~%$1+T2)jZJ)iEetDPQw`3w0jed?Qg0MvwImRY(F?kOGdU~?MD9e0<fmN0rfiFOjSR2B7W;eEvH;+5jjk(DH8!^g^3Xw5<?75c9Z|X9TX<PnX-mxEln%ZWSP8l4ZMXp{ljvjsRd!I)ZOROmp4W@Kr)SLuFsc9
c5&|dqEQaIJhIjxgT7&XNhmZdnEtC^{y2f(Z+1GU`oo;EgMMSGW2I)1qyqKDref9(G^a7<K#JoC0M2VYPBbr=tycbr_kQ=MZvU1GdqVP%Z6*KS5Itlo14wAa3X8r4m>`s-#uTHphC#ibuf*V$BMS>wdFF6i1-E39
`@>?{pCJmZTo-4kiTHBLlRyI+D}8G!fb;AB8!Et|*s4~9-ZXrdoP(s#kp8-W^QJ|%2(KH6*b8BWdPwcsKZQOMs$Wf%CZ>Ah`kdj_``D3p#<}dI?I5BV`kN>6*@ysz$=6*pdFjnHZP%QdBtb<5^dcT=jhaQYS8lu+
!_LJ~eo_cGA#?MpR~TbsL!0*26~D7_+TIy&>3hDc-IO{e?z);U7Rl;l!fKr%nJvO_&)z|T&bQSw*+z5ZkiY9^xY#^xPnG$@{apeO3)SIkLPA;y9z%sH)T(iIRQBYO=xOTZZuc+<9>Ii8sfe$TxaVId<Xm-t+;(>w
3mH}CGn58;e*LM%jp6@*#$V!5UQ=<bOyDmuTa#)bNfvqb$_XL#0-=cuud|11g+?$=^21LPw9}=#ASlZvZOH)FT}{rwm(S$gKGT3w6shj)EPxd{zvD5gLnlx2?3P78s@*PP9mW)4#g+RiAU5@rFu$d7Rqo*8>%r~5
0rp?*2Qtw;VL9dn`w~;HPel_geD3LYd>RzRMr$%a3jksrmc#B5tU4>==GurQad}2UTS@+#&^XO?!Z_CkXR=&>9$2OwIXS_M%Y4I)kLYkein>jlc1@uP$){Nz@tF4PVeyTz+7W`xUa(gNYLAgrho?5SDNI4x&<U7X
O7`5#1RWc%aswq9-vtYxPho3k(D>c{K$a0B{x^%?C4E;KATXG3>d5i_0VEhLa=FY2J*phjNcY+r0<*tI+>c+fkTB>t2AI+j=t1SvZ|X!dSt5WtLv2^UDa0x>EG?sZH8s4_F|^x4g0TU>1=u{^Uf4Av@fQ*~Os68L
<c%^tuf3@*@CM|Cp)q-{H1;0ibA}m+KvV#=W}KUOPpUmInumv%3HbR0E_)+aYf;lgU3`>Xzrbr^xR6;i;)VGuH<MP5yLw_=bG^mOhImN<mo?OJVqDIh=hdsuKMpciHm<`6Y(g1JU&eb}n5kJRy07q*0}<OkJ|AR4
+}&s-E~_f?>a#IN0Xgy|_PbUazSGO;)O`&SM05r~>oJ3$6usk^)sSFTJY~5wMAn;K<g?nQW_LnNNltc^-5TcFWx^V?oP4RWvq3fO3j2cLGK>ok1ZJci?ZoL$)z_K<JbxA0m0gVCMUmHjI&Lz&Uoz@m|Cz+e$M13b
I0ea*1j%6)G(*6rAC}{gw#3+g@H0A1u(Ll7$}*(csX`yBf53)n0@Cf4Lq}xUVJJNvF>3`&U|rSirb`0JA(rgEfV=ELeDFUn2Od)K3~cB8jmA^^NR=0z1ZE*iU}7R>{o8W)<03{d#WF`oX&I|Jb|>9dk*s8<`NvOe
t)}53Bn;t(;y3mVezmjFM*X2z44!nN4?*qPgUXG5zMl(n+WiPF_iP6V!Q<7Zix84ALDPAX!8cGIHE!s<?ACzz;5DSe*)b&j-Hfz;pgr^@Vz7DcTp+vwyD^_X6z<pVtRxC{1I>f_g=yq+kL_n^<ysltAhtg~sUBhW
hx**vcYm6TUx$AyeAI80SC~f)@;Y6-YB!<35id8<gUwcAhDGZ`3IJ*v)wLN`=R5p~7z0w1SJ3)ID$)-r;l=zsLFfhugKjCCWUmB)IK4c+IJbI_XI>fNp>li)%CxQBK=}&$n$q3izVz6*4^v4Ui7bj8d)rWDjTzLD
T>)!!?`Dl$i`PAGY3*=w8hnJP^(Y-KAOGVcwqv<Xx)<#-7Y>+&zWUSy{^+C~M5xCl<XOBPT}TgTZEMf%E~giM)QNqzy#C=_Tyq4&Y$u_?dsNhPY!DRv@21V$38>qF(zDHrX;|D_HNE(DAl*9<6UsH5B#R8U-`4F{
ZC-aAn-ACZIXo@9Xq`f;*?v3(`$Fe1YhCO8m}vJ=t%Rw}^6vx9FBj!-vyw-<ZD5eY{H~`e6^b6E@tAi4W@hX+*&%|7;r~Gq)XHKS=0B1|Y=W&4?3EPH&I9NRoQ(ZRdqtTYTi3H&<GHH;lqS1)hy5q}IhZYmD7>Yv
cKC@Z?2lGR_mr4^{9rKggHORsRIsn|N<goT!fd0*eOW`|@hT@`q7Tw}j?AS5)#2z5c^DQk%YDh8-|QR)3&BX0p9y1l)K9-vm(f=}5+_D&PiG+?FVqh*+rqt?%rWZ8eZ>Z{+86t-cCRJf1n{$&YbrMev6{fIal^|(
zlzH5J0>oJqVywBEyH34d_<?KEi9oV<e1M4P*jn*65Fs<?ngf6B4grkZuq#@y(*BUK4)lVW88qz=@3nGW+@~Fj`&8bA50<b!I}a1itBKy{^+q2*5U4f0v?juL{eYRWuC!(T8)+Zu-k!aaI?j+9+>HS>Rq4%ZQ_r3
zNYx9!um{4>1b&p>U=}&tCf;w$IjHb=YO$^t0tV68%tfWC5pPob9No7ifYN#KFt6O?1E2ku{qx~_eh&IZ}Vkt{428+&L{`?7LCv@L224NqG?`n1N4X)Gc<YdAfeIsbIfEW2rmeZGGVC)@SO|oYSwU5m)XviHMSs?
M_(kTot}rrJoUSLMk}&RPIpRI?qur+d+-KKYw8t2oekp=<@lG1W(DlueQVbrsKlxEZwv_p(#o1uwJ!h^<s~SNcagFv1le|R&#KKW%uuq))|GqEt|7dNnTQVChM$w8r+-%O@@p&RHhB?;jj$E~uU;fy5?R@c&0?jO
g1nl|UC%t!sl8X^W*7vl5ufCtLY4me0L(IXm$ZG7KcwbVj#w?$ZS8YqxWvQ)C)H<E6m<a8Gb5^v$_z3kRte`#i^<!zL6gCpPJJKc$XVYO@DU1G0xm<F3_05o1(&gu4(AbboQa)@k6nM)($@t)MNp{noM<Mwp$rGj
9%<~E9u!}hYo0CTo$Q$<k|)Gy@&m2eZLw*~`Dp&KgFW5(9U>>+by(%3ufC%mju|!^LDbj^3*zNlZCmot-Ty2RJyRCaQ}@vFdU}87_2){EuWoMPcv<{qG=^EJF$teAS#I7|Gj8lD{wP2iO`s+OX0E#(j2p;Q18oz@
sN`SGa|(9jmxLVwBPR-pGF(+m9taYHd=Zsg=tLMUx%M#39`L7)P$6R>Ad476$0@(ULYrjb=T17tua*fCrjcEZ0E1&Zi@M2kA7O8V)9@A*PXE>>TpYsz|9<DS;xZWTO7pecbpPWDeA)*2JzKs}5G*acPC_1CRtu;z
qAC&4AGk7bch{g+T%|L0ij5}Y#a-vZCg~upJhTv$vumjM6?B3zL)!rkctVy|xlk6X+4xJsl$E2OOUZ)-yI*-(-TK87z`_aD4R;&6TuJ@C7}n(De29`RN3boH_tA;OfZ#ZZWm3O+;tCKkT@^uxcG>Xd=K+k=++g6T
`vEj%N?^+}PbUDtF59Ripd|PWcO>%<MbgGIVL;6sN4KWXg$waP06ja2N?|E_Oe7Yn2vtK+=dLY$qkG~n?i(1A09O(Lga=S`<fiUS9*ve2o54@d-H&@ok5yWeowo7iz<dHY)Tr&1x+u1gZwYFnKnvhLrK)w)F_Rib
FSH<%AEjXB<1BA^Z9h7h>~)4Ha3dBaXLF%Gm5B%&W}sbC_zaB0Ti!bDk)>ac;5hSF!c0B&l~{-KcUI>{ZtXa3+Y~T&1F+l2VA!x7#4-x+4F*zJX~2w%7OC`^a7t5kg%(y0#T=BX)o{=sRob&*<prv9Ma5JnRpfqI
gZJ8aD{_d0+3*rbrfT~<NI}gUBR-vO2tNJdOFfN_89dRowqiUjg-~J~pRT)NoQ6xvBe^U`>_7*gIz)NVnuyg_m?<=3ct4#PMAKSJ<o9E3X;_Y-g#Zf&ESfhlPJ@c-8YVGI9yxIk9NU+>fRTE4@ozFYIUZ}7fdrq-
@Z^+bw#xZSbHOavJ1<ZC|AJ~2nh9v{iWQivlgG~6H{3jLrN)kE6SAlQX4rx~j+%|A^bcfEasr;dha`@#7G?Ae6i8U;#cx>ut=Coks0e{GEvKfmzzDI1<b&S4pL<KK@DfvL&PR4`jAN2l<AKf>QNkeEf4Nw48Lc9*
6ymwVC6|FI!W|cl61HZ&(b4%=Qeo3AR_n>%tNJ+Wdcg7R0e3-RQ#b&T9vCH8A`yE5H!J)yhN2a=&N`IaUSXs4l{W3-9|mWvxL}HWaYDr=8<XiHSJcK-cNYGOrIU)^+u!iY22}OJYk|2(C@lkRQ5f7V$a-C8`){x$
EAcO9rq7)7qJY|L53_uD#KUciv5WldmB52~g4hOB3JaJVL*l!D#$w&rtAWKj0dtS|-^$`W=_*m$V?oHJ&#^Q$qXdzK5abG_cYkD9Tc$tE1VEcENvOw;b9Vl;DQ|hh92<@*Y#SDx%uJ*_sWp@^%_F|V_tluVLx|uw
U4h27H046~*tf2DVgjQynUTFe91duOg<}9<8`TW{+D~D`%U^zOB^&R+8k5GKdmMzd3<dY^!wV@{i>s7#KTDvKKVoemOmYtNbt|^4bUM2|&x3vkxeqs-zBX=Cw1|@E8mHrleTU-kaUu0;2|PYh;E`J<!debfk51D(
OuTn}7s4J9f9^hEu|f3W-*UE{_fwsVR^{0u%aWe{kXPf>+qI`k)$)bzbh`M^V+Vc{iMZ<Cj2)y`LJ9*~sD2kr7P?QXUgnxnP8PjW2eFUWG^5v5>J2AI|If$8`jx!$N~9bK0{|EuZ@(%zIFBYXcyHwMC^o8Glz1>T
IwRa0jcGyQlbE|oq>XbQ5I8T`sGwRmrNhs^i1(U>GPF-!_@E_2g|}b$i`}LKjC~DPuh~vJgB1>}O?0wXT!HXK9TWxqUH~CAk46u><=a)F#zZpF%UCv<SXz5{4Fi*7Jk>e|#v3`RwiTFZ7^6{N(E*^Rqp$Z=mo3aO
ytnuvQ*PMI1<K)@4OahLTGMEu92>7S{FT4*nXU3G%{5>z^2E0?v}}02)S_{dH>~?P3pFZJQ~v#5l7t`daQeVxmuaQ6PhU}JtIXcv_mn=cN`4!tcDH%JC_{a%x4X{xOA0`wWm7`A0m3wohC`zLBRP`DP2{3`4VM|l
>g;uJS^H^~{$X+57RKc}Zl=5^^hb6l(8u`%_7VsDZbD7m$SUUhWQ@hE`+lz9m2pmDH-kC!<AT=+LUjN>EREk{a)UZCT9U};kbP1<0<ON8aB?04i+=Mybq_%Ce##u+6i$2-RFYcI^xrcQ*$pFjz}y13%Y(72Lkqs$
!fcgD>*SQRUcU|OML-#r3{8h)9ftKiBTrRT7GazvljG@*hR``!b?DFBf_76H8uarHU;#9p`N4NNi*A09RJeX;LX2ooJrCm((&b#}3|7azn}Q^Fn=DS7A685Gs~#RfuW9-BM#rj9ZEYblbM(@f3s>8$-F2ckh(}L!
+opPvH*cyB_|6~Kt~)W|01&7otIev{;hlBa(w$6`+wPH0jtC-ZQ`f6uk)qrcf;BivIw*^<Lr#}xNPf%Uu`sddI<{NByGEkP*<q#wG}TtfS02VJ+)FxB4;@`!Sm}&BZ_Z(%C>QfNoVTh38Lw^~^;EERI8{O9gfycX
lGAY*LMKRHdk7ta)yXmN5KJ&|Z&^VWiqoag2{tq(5DqsF+qEARkrzJuTyc$ettafOQ-10&$U+tF0VH_RqC~5I3(_TA**>Qll1m6tWRJV!d7JYj&wJoCuGcKsDJu(5&b|Y}+d-KJ!iuuY;fNO*s%Fq!$xRa0L-<pz
^rpdo^9uZiWQJ4fXf3eGKYzXk-4iXe+Jl(D8tkI=u+RcRRR&FEI8-Vlk{8}SAhY|Y&|EU8G2llGWq@n9v_9F>hA6IBUA!EO!IX_tcq&FhwW#w9q)p{s+q~e+l`%DM>Wm<QliyHadA`CXBa|rm(MPka*??d@ZQVo7
*10<Zrw474-prE@FB4gl3AU{T^1Wn}+Q{<++dK`@5Z%%bJ>0EC3|9TpJfjPokWG7*bJPoCCt3id%*`=6q4(o5C3C22F47a7l=8>)+S@hg4?MCD&P|~}zpQwUbRO4u?bN#BYW5e=r{qr{&rJYghV<YefujL*&BG9F
a<rKCoul!r1ykNKgT>%q9<;uG;jpi_H3Zx~DMS_3x@BBF3M}Q6ArkJC!q;PWq?#DvkF8;zbZKS8NQtjPeUj%d-g2j_`+p#uSxQID^3<^`ca8BBgM|s5+nu2Qwn<Kp^dch-CEQ21)XqFJ=jt>kEf?mGPL4`MPyN*g
AfK)vzPKLV?3!1$zNp7CjXY@qULfGLwK-=cXxT*#uZYrD-FEAalZ);G06<Y7vJEMQi8IXVL$a+1QUE?b6;zckc{LDjJh*KM8ea;Kk7HY3r5&gDil}H4W5_^^;S=2E3j1hIb?W}dG(-9`@q0T^!TD!&Q(F(aE_7^j
50E%!nX9Y;;7Vg~8>jb<hLDa2<FmyUfH=QHzPPpWIwQ2V@``ndmp|a1snF$;)-t<%jy7g4IdrX(9f73f;URV}vmwaZ1_QYdLT4p+;`us!3>1^a?iY9vponU_HW9ORfnjL&FB9qVsMSeq-vX4|8PX)P6RN<jELxSz
O<z5r)6czT`ukb^gHvXGBQ#KWGUFGiSqNH8=()h2C~0m}eMe|#kyr|1(+#C_lFBo5hpBq}!_YTM|Jj0(*BfbtwtqV??kBG7v3ohbZdhT69qPuVk4qu?d&P86AH9;*eB>kTL%i2{fF-W^{-X?B>b7#`&!($JCFlRX
x+=mAds=eD9bseVNaj#ApmoVL=JFK@kt}gFW{tGx`i>Z~eHkXS62S4W^jP%5ia33B!*vk9N!GlY$mb7M#VBq|mFpFr%Wb+t7W<9xfJN{lKr8GISnv#f0~<l#xsg{WcwLZ=s6!}L?`8+2T(%V~{a_O<bg{LNKc0d2
(i@zL((1^q)D&5H2h6>;^<dDRW)<ZC(Q8(S1C0p}bsEpV49jo#;J-lE<@!!j2=BG_Yl4{qBjdmtncBKtu^unQ`d3N^g$Z~jvVMPp4<?jY0pGp+mEx_D;xF&-4~xu>r0Z6zOzGo(20Q1q*ZGVDKALJW!Xq^0S6z9A
G+(AW8FS&{Azn;2EHE$n67|1bZE!jLx>xei3zY692Fm3)vtiI(Nh0uH+YnG!Lb~XkN;kLls2of#u`psoA7OP+8B95`x6e9o_TA#tb5lQfN)1U1jC73$9TP~1_kUWRl1UR=0a%QEgF$V}5CzX<(KMD&u*HGlvu*Wr
Au%X;Pg4<(z!}c*B6=E0VBShQ9&OBNpE9cEj{LR)suTm;PUFssPt_r4MZLQnhd*i9_|LlI&e|OM;&S5^M=AKEGRWhQ%Q?t0d+7t;0V)b!W*$A1jUZ<)K;?-r<OFR*BV&HqkvvuEc9oIwCq`Z$u=w!mUglgXL~<+?
A{>|DXHQ5Ec~PMYgAQ!<3T?kP6LxeADsteTMY>8}zSrz&97O{A;#V1ZQ!j6BjU`8}(ze>~p<IZ>E{SsETtcgG=o|1GB9~wTwh&;xp|$KWi+lp&*&bjBtGutsxiR>Bx?pUck=cg6xXb-OHMo$rPONiW79~U0kug0#
XR6}bk?n2ee^2ZH`V$fFx-Fq-8T$C00SxzOr~;7cu<X(fmBN}e&Smg7W-85;#E=Ky?<?sS3DJaHw#lj*HT79+zEnvshEoXMlZ4*q1#estjgB*<vzotN>~3SzSO?KaFQ$5er-y<B6PFH$2#?$%ddHzOlfg+;l`X(%
9C?yS4gWu+hsi0mfq~4ErQ#`F{3BlNni^=Ut(5eH3%47FRd(+Gc+wh)t#`%5h%zv(#Q|6`OlG6K=N9rR?`JP_&>;3Rt9H^H;6GTgE9L&Kdj0Ns*350TBPL*edBxQ-3CVqNDtj|qddW^USz7oqr{3WD{`Lp2c~uiX
CE9U%O7(pEt>mTvg68g*y_znpuTrB5<0pTX*0XOkNgi}(&K^eHTxA@1)j_7^ub<LYxSLS@cq2^*2mS&8u4&l-w5H9OobXoxS{m#J>rp8Tkm!VoGyqwX5GzlKs)#EDQ#&cQeLSH8Vy+v!Y%n@xWyr;PNymGn-sWTe
J9z@(QD(Yaat+Z4-q^lDYKP>J)k7vm+jvF*c;4Jo>OX2DkvRH?03XR43Q=hO$Sz9y_I`WJrdFvsPcfqJSN#Z0=2VE%SrpWk;8b69B{B3O^4dAvR3;zn%pScq?F*;Q)GS9mSdM9UYJm_RleigbU3}Sbfu#G$#$h41
G4^44=<_?rq}4+>`FE!~Z}x#f6MwDc7OM8I#Wcr9E?I{r+_)d==%+0q`AR-V-l@Gd0jBnYI{rc^!E-@kJ`@DPBw5djbz`|x8+8~m68D#1b85_@N5m>jpewm7FIMMKrT1AN8=P$P_VkKx?ek$8`_-P~MK&U;1x8;)
zcMR*vW3_=4EGceRL9jG3zyFd@TN;;!I;}(Bs_*<7Tu7<b=M}zTbkNv)*B}Y&j^P6wLu5zH^E#vHXwAZO2?fZ)}MVu8Vl2+`m#1f&ME)fafn$fBQD3oC^~CnB`Cxo6){%bp)LyPMztBN=wEEa+>>x&ktR<l*!VsI
5ws&8hkr|2@~w7Qnh>}4>%*e77G)ZE{G<CIcK0#wFk*AgDvd=~0Vh|qpvSbmV%+yi+jtrf3pUGe&nfUNL&5JiAh2kac)V%P-2}S%Md1L|qr2CC9NPHAKWyU<3p6$TUvB0DGL)U*bwkc&eK!sHThQ*drL=*uuZbyU
j|-eLfs9tgm-wqWfCeqXf63?S{wL!8oI6`xO`frK4RlOX%ccs%gn|4nNwGFa+EF;=#~v@8&eJIWKLdcSgezAbu`u<LIueFoF+D3mA|p}GF&GA6YjEbFxd6U@HzltHOa)ncJbq8*Sg6Go=9~pK$u?FED4J_a9+0uc
b-QXC44bY`&4C0RtD7#g=gE`^r(<srpA()N9KX0ZTCIu?mWksC;!so7aTbehn%UF2GpSi-M@EN?#o*!8O~8yL1u-XZszh5QoOj=&;u(oLNrCfLZ0`M?v$iMzEqEL|vCl0-3@FW&4+m;R$%Aed#Q|K~8FxukZCqB2
HpeJe`wR}7BZzFbT2{6a`=yiEIx};McIfMs&^kdE9n-MSa@?){?byjBfcpZxhcrJCD(Db;27iVtS+V;1p!G6%s2uRa_QUZ?2X>Gs7bJ+^qcAmBfl7EpwZ?FfGX|X!p{JxrBK^tzCeZTb8N2CkgUl#;1`w_H5)t$9
ZcFp7iC@tB(jycFd0SuX!GF$pr~gRavqy1~c8rxQ*@_Vj{H6N^Q5dcJq*b}((i?87dddQSA0E+Z;Lx9b6O!WN_O31`+Lk#JX7gO@OfK`vM=j+3q?IASlx^9!&QLGfaNlsm3Kbjgn|n`3+|LB&ME$w(qo)~FaFHKG
_nWu%5nEx>k_aC&jW^8Ds*{&Bkbta@tN;G0C7L7<30Fr^H<a~B&$Wgu<pfE;5REc9h=|7wvn!HkP}_|(^<-0XP{8|{GDuN7TI>5=!?U{2j;K||(VYJ)6<Vc>=eTZnic~ea<l|Iemt`M(XK|oLAXtlNX4Se+wi1iD
wW6zq5nZ&VI}%(7hJ)Ei@X-Xsf3EMvdF-I)pOWy)rCZiSNffzGM~p*qxMO6p*tDII95!PWCa9Pcf3jL41m2|UtR)&q9o{vTm`<P1v9vsFf?S@bVN1L9mtn396V7m%N*+3ls>xGR1KZ2&l%^4M(Cs0<oME*@&pj@C
v0wzIZ6l;BHDA4V=eYTMvX|@R;QCY)C-}401gHM;pPj4MdVv`12+sKWOpZ5Z%Cx|ZwEHV2)e<k=co4es;C<`40h%`%mU~GME#Xmxo!aXpfZhO6n5j;|U-|fRv4z3MpdLE~N`4q?;pKx6pu+C+MA>mAQ-r^0>jstt
<^6b8CGMFjS<A44<8X5WM0E0nE)yjv8Hj7}BgOUR4$8SXH`HZ$SpXKhkpDlwuYtdA$~Up<(clQpSV5?P;C;Kb5rT?=dIK{mUu7VisTDES4F)k>mfmk5NfGtK^Om6lmF&nnnm1fxJfopOj&sUjHEs<%{33R62`F^g
uAGkf(M81ne(Tt)%JckY4Il!dXrHZouS{_vNyAGfZ6Zy9HC0ah%R^w>!~CtwkA)vZ)}oA+m7zjv>4Zm0Ii6~7w%zfPocQm4mZ}mR)A=|qXk}Yaw`JI%kZZ=euzPVqDza<GxwN`k5KM;gM<t*n;ksWWEdE~YLdn7D
z|@~z7k60x{;k;C1~hh_EfXLIrP_1l4*xqSE_c`DI8}~2(YgVn$bE135G`L`q?|zfb%^Mg9T3)OS4THj204Arg<?5p=%D9Nbefo#Nm5n<F(XC0FSsSS>s$F<*ChUbbvG+=8jOBha%RQ|%BbQAAllSh%KUFo=p<tC
NRM=*stdhsLQDaFGV{8tYKsVY)25`VGneqK6D}{MGCdb2h*3&zD!6t%2hf;nJ##8<sm*$cCD;P{ueORP0WQFjd)ja-q2O2f=|ZKa<(B!hSmblnHW7m2ipc1T0s;P6@&Xo1B~K!)&FzdIbENd;aGL2))s^O?Kyeyv
U{e@Nl7F41n8DfYMefsWZuI_a#sqDpssdHe@>ozx(zi~Hr*dE}6=I7MaG8GxTfF_ALt1iouBrU($P#Bv!OfVDQ-;*p)$l3*S5jpI5MlTiAm0DSQwx?JVBz9uRi#6Wp8CZ*uYWP%S#Rw3n9sX%1+o2@@;71a&m#k)
_`jt+$+S2<A^Rk3>>X0+Flzl_&m#lqZ&!jN+Q`gK_OG#O^ncQ)xIOwg$P_`5Lf+^61{5`us|U!McX}UI!dUg(MjWtqL#CW(_0C<ClCS}1<PHMh<ZS9K%^sRXx!jm^>s)i($g!E4i7}S}g(H1vx#hE);@|1hV_d^s
Wt93pLXaubyz>m9P`ttmd+sW9L1knYph%HKHv))6$U{?5)#r)fIjWDvP%ApK_Ek7hs6ryc&U<H7RA26R6BK3nws%giIrX^gW-^)5?E1$ZT_W!=@hmbOs&@0h_(#@0CD6mRniv5)Q3r)<%UPRa{$%t2h86j+<oB|R
vU}%NAL3^tSTck&VK`6Srkj2J)n791TNtoZ^#{_`W)+Q=l3{MgMeB0}a79Ut86lbmj4goni*igp_g>my%Z>mA^6d<NLT}J<V3wggmVu*+qgqfF8t{g)!su%&O=&kab|~{|t*rgBI$c!Fq7yO7&Qk^|76^mWu9Upg
+nxN$DZiGl2puFGW?0!zfQFBzFP@d*CWL+fWY5=xie(U5=_Ag!0~Nx8V?BuVr)QNc`ZQ?%`~V=vsL9mIJY+c>OVt$iImSKv<VX>lkVjtb#tZK<l&iHowAairB}Oj?@3x|gnRLD^HLPxTC&8BaAO{jb$(f;HXYPvq
z^6Fq)2P7~;fy4W-Ptf!iC5#SfD}6NQ<;*)Ec_(6s5ab|)4fIr^pFk#5&aa_q5n?m818gQ+lo{V@gPf|Pej)Qv7JJgO&<^LLdZ{*4xcbyAfm+M+tv8l^1LTQA>u`x+<e+uf|?i9rarlm8^Z=@WBlMhNKhSlQCqJ$
qy_X?jp6^Y)!zrz@9PDFBSzF;brpo*VmWW9|Jk?S4Oozzl68PsUl&VBwcw9=UHf+Mx}gfg^KU!t2cChzC%o3k>G@IQ+uYM2<@oh{<?0#b@mIV`;+~w@7y^>wG8HH_=uy}QMQ8xLsIwgCe<c@O#M$y(lMXw9kzJ*?
pcv=kM+9LD`CZ<yV59#{y(kE?K(d*c=XrM`A5laA1rLollj#8YY0_{3G&hqN%Z;xM`@agdP-lJH+1$Zye+kww^>3FWtrj>}`zkW1aP<@e*jNoTobd8ab^(mPd^F8|R8Cm3lVOq@w;GZ>^hqVg8B2D37~h16?7m1;
<p2SbTdD&#(a|JEIAs(A6*2zjK%hx^bL#M4=teGniyF~+o!rQrMikxtvu!h3Yi6Qr2%eN0ERWs87M07-vFK~xs~RHsgMOEA&P4Lv_eF*ah?!1)CFqt^iPg@+ZK@yhUPcyFOG1~H)pUY${=*?$DZ1NZkCPskoC-8)
DGU$iY1oIsYhScXYghlRm1`6~R-|?mO_FO|#(_spSxvK1%UU2$p8Ocv<v5=Y4Yw#0Qp&2VgKblN%iMRkak4R3tAZvf(;voLvT`9peXT;e^c>JyoEQ~SV&QUeK_}}|k;N!Aug!mI9+5R%gHv+mf|UvnXl8`+1^#qP
x^ITdYKgt6_C2WI1TVeHeDa<Pc`*S~#RFNlCE>2Z{3OoLBb=k8f(kOsPK=6@ZAcx$JMDO~?A@@Z<&{GGTauJhn+F_Przlyb3f2>%^S1dYQmbKXI4=u6;fl?>A$o}Drg6NWZ>rlST;g1YiX6Z}F(IjchoBsLNK_Qk
8Et$1wXL(M2IHaiwcqw%x9Iq23DAj-YoR(S6CLIN!M?VaRj}k#?yQbt1SBFBGwweC;st_MlygV2y`Vidc~IWu$=;Y<>4V=`Bb~E&3r+HG>f#?!JGLFC_mIYi5bwgfGTqW=2O$u;1n(GQq32!Te85+Fy-8^e<>=K-
mWmICXWZ|23@F4M0sbpa{tw{eM5t&M9>Ez$-<sa95ra=QrE>Off{=Bf_cxl{BH|hV`YyXE7}gF)aKs|D_(1^p4@k4mO<!W56kc4ch!PH*@X7*Kwx$^iJmsM3bH>W?5w{$<wOX8n$OntsC-p-qM!#v}*2qTLjlFZ6
d&nR4V%_gzL{wmlQ%V0!MxU!Z_*iO?sE^nw&u$|m=1G*cKETQD9`FdvPxvX4K!SVw2V}Ds4MF6Z9vk<3Qa04oL7<k3A8x55bO~`Sc*r1lgubZ~Um4VLK<-JGP{0#+7e1ys&Tu7lR+&Djb#x-qRfqw@c(usSWGp6H
lcl5M=CVt*7B<wBT(>9p$Sw1`Wq)r0sJ<uNB$xu1G_qMhTfrxOEaLX?WyjwpFP=<g+4L9$FU!g-LrO&LKaMUBL@<5}8u9Sdl5M^a?<y8L$aLY)$WN?RaId3q_kYIr+jm-8Bl#;nVO(ZNJxD~#!eU|wgD8PVI~}iB
r-m>~-$T*|DlXf7*c*wqWZ@{>eHz$`EXo00j4q5R3Hkz;;s)7Aqv|}TZ(~2Tn%;H*llfQq!TB8jEzRUmu+!r|qfIANHplWb2R`HVZi1FFKBWi6HESqz`~TnWX3Ox6Zr$&k6h@{g3|g;!`@7niv-hD1Z)-lo*%`hk
+N^(rb$hG9O)yW%&w5D~6}ItZ^;^5QECCHm1bnFD&ok#AoY<LAhA&SOT+g=y6PjQ5@UVF^D5rrc$Whnr98tD--|UlLF^2%}lTYEgh)FBErD-{bhj<VFfIZb0G8-rf<ZA_|DnOw<H%!g3c=Gb9IW7KWiK1k&X@@ou
Gsr_!3|!;yC@WOSj_k0wx}XCqnYzx9YEGt2%5LcCs6UdZ?={f_2$jAK`c-sjx^B?bE-t8-khy<}z*Ep*cAZyj!%22c5*IBX7(uLN{`UN^EJ6_ETN4ixTuH!EY0fiFo~5O@7;fv0xas-yQ+MNEb=qvTL7~zSeGeH3
8h9L6JA1oDbls|4N&nSU*X3}Zued&NrsmyN57Qb}wG*ha=K`e~-W2_Pd9S0F{eu=Y^v5R6!yPQm4S-(o=>nY&H>I9s?rJ8O@ch=h&Jg|8rM+yL=k|H2ZaLEQar*tcsw6XR5UiO6yuQt>@7DrX&0vOhPdx#)%?&Vv
Ne{;$PmL4>Gl%&%#WpChlf|RR_2FqOTn*Evm9mh{7t1+Uzlb}wX~;Elf^h4dScDB{D^Z>2V%L`gTAqrQnHI?3ZD>Ma<<jv#(yb9YckMEl>TZ(_xC`a<Ioy0}sv4)UmNY7F*S<JJ_@Qn1ysEOF6s-q(MjV?|8jgKB
Kiz68i5$rRzZ#T8X;@5QAXN$w8ud+{<&f7TYa<19IcZeHFWW`R(6L;!ze8}b+k(VWYT>G3?eejKLmel)rH*TT=aG|+9FtUV_eUMfq}Avb<R@tyh<0M>qV?MzPQQTSUU+89Yk%KgYg^r_BfWktad}`SkRbeDW${PQ
J84G7KcG8u2Q$YrGnZ?$P01r_pq9_W_P8GI)wSsa&l>}!8}=Q2ZU|1r-Lb;aIK5gr?u=Gx{LJfxd0ijVDy4!CdE*T@9TS!GaZ~4uC#p2{Vc!yMJ{t#{-V(gmFC=&<%m9cgISi;eIkj=kwHssPCD*PJtuoe)bj>$I
zcJqc#5GQxB|vK9J<`a}C>VD;I%398#lG?s<LaRG#xax;ExpqGNw!};()J9~m?|W%e->ji1gzV#xnSDM+>^=XMr`5W{dStfbJ%uKd3D9woWq0Y3i3LeDu*_;&Yq_>f0J!))Fa1lr7ZgNHXz8ZU9lbVT-%;WX<Yg=
hDIC|e%w8i5UdU5utSHHPJNvP;J^t&1KUVu`?gh<xe=p8LsIN3<I0g|$l$g2XYE(Ghbx5Y65X&ALR(@YflncbK&t(a)sBD|>-1WM=FjGgP)R-MKU?Nv2F`R0x;CDHs`mm?6cJe9MMFc&YeQ-&pV8vk*hn2-STNc-
uP5;`he=;#plPmPLOVvd#M)z;$F>{k5a;yhpn)RaJV7w(<@SpSK@>^;eL{0gX%IYB^*Xs#(|%>iF}O-SJuLl1OH%>2*&2D}MHTX8KeB_#x{q77b$zg9$vf*4D8ng_)~D18qIG*v9b}Yq-oQ8ybN?pVSs&+Qq6Mno
I-Lg*w8g9#eQuw0s}^cbs5d|Ut9Z%uSu5CSIM2rb8o>Gb@GU@nUwYus>Njh#xb@y3NBi$Eat=(J+1mMma#@R~k!4oR5hbpNi+MY5<hmc=O3d^IEugSj+VnaO#g;}uZAL~QrSC;MS-vaV3uSP`vrjudbmF1m1NKVn
_;gfC49$UmiXygNIN<ms0V$cKnPcrBjq<(2;}R9%)fG2+pd`$9rtSqiLbgJ`i)ibc?H5%9qSW1W9@EgEGus7xfv=?zlNQukNwc_AOsjU@5=@xAD>Z?zc|~RH0d3O|W`+b`D6=cHC@^>Lvp`MvX_OqztB)5^EGk62
H;KxkMI%##S2|`L4q$GW+;mh9pQ#wZbyC*w-xLQdZog5vHnuJbhO8}~>j2?vN>h*D=*ZdT?xp|!ON^o4O9H8|k4G%-PiPAap&F*#*SgR%Jqyr;3JQ&@xcr-0jsy7|@sMDc%nf|V2+@5}SFU~&I$-FeOCOH+cTOOE
)la<;9ZLX4me9YU7kaAR-;L@T<X4=<a8HzoMR2qx<We;Uw94j|sR2D<N=0ezho7OVmeg$1Q_whr7XRHKh|g`1VMLHiS7hxfuo~`%N80(jtv#Z-y5+N7IO(t#k()XAHbNY~w5#e|!Xe&jbm1PX11^}MPyDdcPC3*C
U3DK<S^;v65HvsrsO2%p9R&_TPD*HHAY*}C8(DdZI{y-(>V@u00=WUdIkJtYfb#PoExhB`EIMz<BjYD^<KWm9#%;$eVyS3`Hs7R~GQAlmH;KHV0yfh?vdh{=CJ&D(K08l)^rAj83r^!B32z#>XvUkZhp=HSS3tDk
Y8$_<5%ryXa*;$T`xfVI$U=A}m@zAxj}J!G03D82>K?B<3879~f%293T*<lY>VF19vIDb3H+$sd1@18O1$8BfPR+5c{XE$5n-RpyRh7(spaod)|1_?TEeY?|&!2u_By5%uIKoH@?Pe!uFUB||pXs|i=-9!|Q+4Zz
7J7M2hpP{`^WY#gz~mY>ZK$Xc1JT9j<}`%#Jw@rc1&RUPoe8jBhI-1}>-u7iNERI~8`Hk&aZ+uX5(-nHP@d2g_l7HZGlhB48x9UY<6sYHvnUZ^#I0sGu<dd-O{5v<Hj{;--r|;{Rmm8I#Ld}eU%Ws5hD)KBJZ;IO
WG)TEacw~~P}(aKYomr4(I*wB<J3-bOcn0n-hRjM;b9r_J^JA5g{pIP1^^EKVcvysU4ZB?@r_R@d_|W%zH=Zsuj5KgvE9)Vd-pA>k44l2g8o-o&e%6DQpJ|}kj%i67bPvPZe@yMeY?osLW6KdYwdRJv{ams*2Xjn
yCY9rvIkECD&8Y3O7RpEy^l9aM^D^wFJxw{=PGh4S9ngM2G16{%+)B%d=FAG3a|wz_=7yeYSe_0Si;8K@lF0xy!2r_8q&Y)MTkE9f!d~Na)`akfMPH)&_#k8SWETZ@#Y{#4eg#nqIj*GKnoH-zc9AU=}VOY8+=-L
i1N_crG-v3N{uHNwV7>Ex$GiOIX3+sFpu9j*`=RjlTsAW>EPUEc9RlBxRZK3*DHtFGXl(4TNtn{0`|9YCQ6(jDQ3K&Q2JV2r!>Mh0s`B0#G0mMHUgiTkO0VU$)FHWy{`k3>iZzZn=-TdHe;{kz1082B>amRjn#Xw
fHbRD7CAl`{3g2W_uv)~A$3A$U7EDw%dOYK=i{Tk*Wk7|B(GVCqcH^gj%<_2%5%JDKDjLrFueF~7KI<`+~3WL7E9DRR7+@KRgW+On$+mqV^fw9-pr9mX_J3NjlX-)y!8jBbHH2k+MUzXa($Ky0}ilPHM`>|Ll~&;
0%B$0T87PMr3<VgjM=^`gk{((XC5aH(b}a1)HsM?)|Km;InS=3$rQ9ZX0EfK%&0|;tJ#{0R*0mgEOOxiN^$1V)QWM)ik<gQC}4A3ZGH6l;>%39ugh(|G&Hg{Zdr=QrXK~Jy#sb_0FQj-s%$0t|IOJfnPn&q;Vv2e
wyVYG-9yFP;XP>Ut<8~qsK)xz*DY)&OiY!3iJ~UVO~}dwOzON?i0_@>9+yQW)1Uyw!6nGi?ri8>L+L3CeyYRc5reRTJg1t1z4=3>hzIHxiE;c$vRiYpamqM(O*||*_FpHoJND8Lnk1N)Me{5ReCvJLo7z-sF5-vv
LXbd00Y0UyR&=4h57N07m4QgG1A+X3e5rrq%s`ENvN~zo1Vf*c2jo`z^T$kZxIdr5tmbW33VxRsMLA6ebUd(~hlS2aIV_Epc5)M#EAGF+QzP2!j<+X4*vKtDB8@O=J<WX*%&poRwt>`90vsK0RBr?;>L)E1Yp2ZZ
`wx*S@pgY@8t>j)`jmElH1qZ#l()%~MEK5K5kS*Nhp=pq1kw4A^;Fo{^HG}BLepsCA;f1=8<6m%TlcaEa``lmjW+A;Ne&JApKs7Qwok4>>H~)|ML$vVQmrenJU%BBI)8v>OSxZ1tw~kmFUD)24)sV@)!p8CXLa-2
--tkPjx?-#gDCMtnr+HCOjSv+SzU@eTA@>2Vx9(p`aae$i#_{j;|P_XfIC4AAI@M~oUjj9y8Wi-5u1^NQitgUyJ!4S?Ib=VJ`amcUxCkE-z$9u@ohlNhv{t990Ek#f`_0FSa<GJm0<;wr`?k{mf&Q{y3OgWx@P}%
U=$$Jv)L9e#NeA<WQvna;`NiE0D5S0*8i;LakyR`<y<{cqX5e%Pa56vdC`%)64W(6zac+N^OSE@UXYFD6@JUYagmpcS@5xH=t-Y^WIM1?d%y8V1CrqO!O6m!>QT1Ye!i}BLDN-yj?eqmNx;ivk&>rX#9^NPI#<!(
fdmVJFapxk6u{Lrg3w>-f|(<Q;zASSOTOx{Dzr9SpM7;b6>AKubL3YIBXA@YB2P}f(Kd8<Bkl|gGLl8CzsKx@<MOkaWv}=29y*&0p<JQS^H(;bw_Cp&(To|)ecY+mp>u0uGbKzKq%R9JUi}RjBITPmCPE}rhy->Z
Z;~ggli#8)Z;ydavFRj)X|6sRz*bCj=aTb3j<m-Z^N;U8(y~=`1=U9I*12P3T@-H9yF2}Njx}*6u;t*KMRXD36Q~;zOyja5fu#FtEMaSj3KfL}4ZVwR2_29^w3<_ZPNvhd?U*5eL(xZVx-b2t(Gc-+;L;n{NL%jN
ia{uM36X+Dc6Wh4TEQMrK#ipD`j#*0&W>Ljzf&WZ^66=(0YRCLoj{n>Po(5{7s45kJ|C29AN!1oA>u(2CkG~dL3jG(+BsTeXy;!yp$$wW^Rs|u$N@_3Srg?iUe*g@v^W`~ZjfC21U~jzLj#YiHcUDwN@m>Mx(+|c
|N6mtfW$_aOu8Z(f9+A@ZejVQ;|luGba6bOj2{x`p#O?P-@>25NQ&d0nd;%OoH2wV=^7}GxpF2qUBh@&%ZhZA!N~34x|R3>WA!QZso>4EdvuHz6-qRd7{r!b&8Jaf`h!d(2*$Sf(%<aaG~lXHbN@1*&0xA`<G<y`
cP-=f;biGK+f^wGxKgPoTEjadmqLf~y!uVIY&|uiZP#PW?mLtkuYt8v#=SHs%uB!^W%SE+`rgbaH@`^d_802JlHNy4KwG)#NkzQ;-)@g>3r_<vf3ky5PY$rU{lx01`a|oRQCo(1#H0XC8El6}M8}O#5t@6)r#-;f
9@C6xufdQY8pJm#sj-Poxhdb#9NP=xsO+hxvTTMP6vA^yq(ASQ@i630o&GA=PrM^VeYjp(6c)2!!C~Y#gESxs1+pKK&fL?M8%Ik_3pz4x@2rO|N%c=EHeg)VDJN`503SB}4oWUyY;}4G&SP3%+(?ndqU1F+jffjx
T`5KRy=&m*WAorVyF{DIB%*C6kp6C*CMxA!6>~Yf)?T=MCd-`t5m+TwK}qLS;~qvO%`g~Ig>ckp<TPI~Z#8m6?;&rY2GA~|e4SJl%uzik_hWZ)ogd1Q&kk6=0;I(c)Sd<U*4%rRu$%Xi5hUI8g~MyvhNrzzshmq^
eH^L^6l?z({Uq)A2X^St@mb9LOPxA&Bef#bA<jlKBFcj4RqY<}k;<)C!}kG~3G5N*dHI<hYoihG5hyfF`GGNK{VeRtTubluXB4G3=&Ig5meT1mzy1%K#9+-Y)+bOv;x~rfx$RTdN(&?UJ|b1am!E39jU@|j^|;7O
W-U+CnVvGbrdL+>cQLGFHAw@EtwfXZ8C0f0wAP%vuF^Fq=1?-KuX_8cZtPm!fjCQa9`Axb{3<SGamK1WSc#>Mp8(2T!2f991kYx@URLNw>oXi{JrILg*(D)jm20{dJyXV)q&Bie(jqXlsc3^DJr>w#zK;sFH`oH_
g3ih$<rj#6OZ*7_9L#;#E=BfI40%T)oec`9jb(wXt1>gTPez$qj&>&#R}YVrjkj+Bsdb^rO?!+veex)=4mNRrrwB<<AKgBpXofu+UrQ;26^8|{zHL-gShz5bfxO2dLJnvh4Vb|W$-_o7jvH)<&`xbYaD``<ebvd@
I(ZwWwU{6c#n!-Ngl_U0USQsu<#eVtNntBrPkg-&u`JjcgX7!#n}C(btp-K*dKfR1tDx6jhD!T%*?KiEws!zdg~#T?MEZFCS_5S^QIV2`tDKC_0*uYW9YQMQ7svbj!c2dF)2bxkTM;J)-0w7rs7rMN$)}DfNu%(A
_Itri<u+$}7&iJ*md}nvMD$Un|3`gn4{lwsnhhoHt2KzRhKE(HCM{9w)m|ATmaYKR)g<V1JMYdbFTt9@LHxSoz+utx?8(d&Ha$^?r8|uq-QzyKq^@FZMxd2uJ&;6vbSSb@dr<F_VJ#2QDd0%x97(FMjP0qXoCxDc
&f+lOs{lr96>PF6i}3z8WGKG5)X11b@s)*jI1!B(Nf1K+x?XXTA5hY#=4$^{#ZP2YBJB}3fUUbAcB>-LTE=G@cL)o^2%3Qc*-@C2HlYrviV}&4Mg0Ckig+|$kLdQ*1F@c5K9vihT=RbS2KaCTIUd10QWUy1{3OtA
9})@6z{(S$CPi?Z6%?ByzGwi)=%^K~LH*tM*1vyX%^gf06E?7(+(@n;C5krp6dsiVP5~96-cmLuH<B*;7NV{pFVG>mVnD+J<pC2nbnXtICec+WVtLpQG=>g+$M4=kXdgko57;&F9(HiVGspMFKdAmfpaf?*XEcm>
OTa=Xw^KUaEDepO*i8e=3}E<y$)wWc42NW9uq(-EDD*AlF502DilkMo2<g0*d|W?S(NG8TPV2u43Te4rn<_H+bzh>6zYjP~gp0zb<nb|d66dUk-u>e6xTYx*a5)=6uU4;nXVOlIZ3&$ksr)l4UqgCcfj(d+R|RYg
{O4-Ke`X{tCi_f%eMBWoA`D4$G26Hm2MVEan5{$;pp+Pi;aL*JHd=cakK)0hO+aIL_l$|bj_uiTMCj;biAkjy`9vd+eo#}1vMB%|WT~hzlCcxL;F3N_Q2iu51Xt`Nn+Uq6)1vAZNjj3*ObI#ql?S2aEhj>38a<tx
8(r#xOmjzsTRgeR+x1eOS{c)<HV}(e);XxPs#>6ecUCjf$mxn?$<6eYCCwQ;WJaowrJY~PdrKoX1|pxVDm*uuI~imq_Q{8<-20d2ydfc@lfvbdQ4C2X<@?Ok#7|I-!Tr4)+59?F-LBUF8oN%#BIXR9KPvcVwGt6Z
9RF$Qe$qpA19otM04u%RZA@_+fe1}+z1y?YQb2Bs!-4W;v9uf9_LyBxXlf;HBdlrlc@<a~q%dw5&}M~_9tIm$c<Z2dAz8J{Owy(JXA_Y|1Z3Mxq@dK`c&l6NXMmnsVX8ueUfjNi(<16#j9>(T)HO?;0Vs8r3dn{r
@9vYl>nj88YCd?@NZ(X?7c*&#oz#mK+{Y<T0Ff8Bocxc=)b%DfOTmzmtarUymVRRZsQP2omsmk9omD5X`!jwjZ&#fr#MwL5_SYweFzP!U#k1cZZ<&w#u!El450;E#58NoP{T&wBm^#^_Ycsn5l*enqlO1(jxR+S9
c@4%ouP+P|Pdmdkk!x;8V_v*1I02yCmqNn6w0za|;;e@H4P<?UedIH2n~zjP)8=e4xNJO<ZD1g5ec<d0JGH*8e`3TF<b0Z{(jcDvt5i2k+MCQ`RIxEV<S${T)Etb{E^XrN*&W7r`jBkanu1Nif8}Rs0C71HsR&d7
d%0B9UPORV9`9R5T(ZEt4ms{wP9cdqITe=v8a)xilpgEW4<YbQNYDpelXYR=4=}qxlGB`iwTriXtaG-Mr#u(L-thWgk>E>W(yQ&UE_Y3_u35lhQsQcC?BP@NG5^GB0DMeTWB|qX`XW;Rajz=7ZL3L8^a#JKfG(kF
A0H0GxXT%vd;Jp50^yOZvo5rBxmAx0rt~}R7`>_j+AZJB)KBNcSW}J3KHh#1nqJLb>-bmyi2E`cLH!=+0g+iFo+lWpR>B(z^}11ff&A$l3Ii4Mu|M;TDlPUmHR#{|@@Plr(5nwSXV{x4K%MHv;;@8ux`070Yl-TQ
7+ujNrw4o5+i@RYL@fqm7T=aOZSkYRlqfxq5zWJY20tdtF}uW-pW2DhY&3N}!u!`5R2M(Xtr+SxDINxIQyH<*LXj5S>1oC7mQP(N90l!$*cRRz3QlP1O2oiV@tQ<%;yD29LmSpRA0-cB=A;S<8W<gAt=`J45n@2f
eR3_I%%V8wV|DM_g5ZFxg4}IP@KAMwmUaH*eNVHLs(gB+dImVHE`fS=6mAOHm*^H#&<b=`8Omuy){8Qh6!SZdfed5?yi8M{V`x8_3R<%k(^smktN=!$)%1V`c^A4~hJ=GUFi@)>Zkoww+W8JItOVt_PXEPJ3C}M#
-pZEys<g$(hmCeZ9}f;hlu*+yXf4jbe(+Yxnz!;Z94QgC)nTkY>dyl794)ZA%eRGdqkWN5TI~>$t<GnTCF>8VmX@^wauk>d0!SnmJ3T%d?LZUxHp|<f*rBP}5-i;L+@9!Qj+7`gqiT24Dmxk#Blo1k^g*~Swp3Ou
wUNfq{5O!i;@6rKKDC0VsD_Qde^k(_Lbe4UviPy&iH<5z)7I%aEZKO_WhggUTA4P|JRK~P+W(By3Y_k7g={KuEVOL`p4_ytgUJN=LgNOh;du?E7w@)Zu7_RtOwT-s=XmwuO!_@lzG`G)jnd%q@SX_hNTmqpryN3I
^Qe+&Zletv&j_CJJMGCjuLs>52(RI-aPSd8WHo#PlF(7M2hcPfq$G0N0|1wZ+LyyJMDM|oMN4wK>5GH8yIW6VP&_~8QT|liz6;yH*%7~Ce)A(#^X-$wIzcK*%d$ONA_h+i(~;ucHMW<!%m(h7^NHP4Fhx+ppN}M%
w{HMSQdZ#8o(h=W7BVYKf`x0~=;*a!<)MRyD*_z%<5Q+kWeXM?YvbKeEX5AGS0;f7kfaKbS@AnzjJG3Ai4!6Mfeu^lyTq;iTg_Ex4bp`^3V4?5;U%wB)jyU-av&D&!OecnpO?ce<FR%z3(lu^6U`Zrm;%YLu-RC)
v%w+?GI_1v>x~M)XkQTbfr@;eHT_p=Cr&@X>HCj5-^>5)nk$bbBN~XgoAyb<9rbLKU6TV<?~W6q_5(GP`SKN;6Y)o!_fXGbMpWm(H0ySwMf170_gtuI_GIzjx#KX!eKd)eD?kD!-IP40fzkY<)LCb;-uy6!6%iZV
aA1+05G||iBgtgs_U5UYIEu{e7O{K@2-Ghfxn=ud7MmPDw_tskp2^GEAX*?G->G9R@nqz3lw)wwXPKLhin<}fxva{COG{4U+N@0F7I;~H@{lhe|Gj=p=j#BNpr?+DpSh?|=3u6(zk9iVds_#%e`8G*pbFIl+Ubh0
8=BshE_Kf=gNT3rB^CBWztB}*>hS-KIQu}F%>JI8KTYWgSOyhHdXcU-tuUx$DpXDI-#<ZnD0llYCS|(H$;E#Gx=NPW$bAR=vy=*tc87dj`L6Q<YMG`mCwzpe1C&Eor3A=ezEq4f1r&c$AEcEZ-4WkX;r|v0+JK`J
ePlR)kZ)<R<^KZxg*JVtKq~BF0i6w|KB@f?`z_Xu&0WXvm40u9_4b`1{MKiA2sM7V>d6B*$2<DNPP>-|jZICa)CI~Z;rBcEuf#;gGL7tfmWy0R2EB*)5gLcOSZFOfGr`K%&2E7JuAkc}mvyL~Xh|Fvr-|VSp^hL_
pugH0#wb_%kyL)tzMeI=LZhfirfpX1IY8$!%Yj!VuWT_#Q(Ip`s(H;78Fpe7s4g)yKM1M!Fo1@SyRhW@A&3Sc6Ix)TA-YA58#I3252d|yr0yVii_1y+L<{5C!Ek257E(|ADl#X5wAr!NYa3y8+8)cm7hMu;YNHU9
wLFA>F6j01D^hBX8Yx~E{t7n)6)}ZcNHRK6O=MRA*CW25P`Im;lT1cu%(P(pDbNxDQwo2kSE4}Tt@IgNp)0u`d16qS?nZV452qdIQ<?Mm#}Y8xnRh%X*=V+zDV@G;?Bi|EVelLoZ6WX4u?Hg$kx<43vvf$0$*p*H
@G!@)!S-F=9M`O7TZHim%ia!zauWE1cx*@^A<?kA8$1AMkzYh7Y%C+h#9z)UDPQyPx*Zye95C&@Zhk}3eiG&pJ0gzY#8e>(s$v}NxBzBfRfz_ffV?K3b`B%@nqt*%_jZM6%JyW-?49#<Y;`}0GKo2-``4-Cl2C9(
0tdBCx~o`1ozZ$Oca`mn=VXu6hHP?ZZ&2qejGqZ<6~vFBkUi1+f`uDwNRH%*EsQ$_ECL(%jz)+;@^fN~L}R}g>$K<Skf(}txGh7g^4eFR$Wevq=I>?qZ@}DLqK`%Stt^oodF(gz7H0TNqE0Qx2f9sTg|soO(CBk|
XLT&Q;hMQhjVXr*uHQzS6kv}M9##R2g83a6N$!hlYJ^iIzQG9~ae{1@tzaj6_hVBznM;!47DRE0r~b};-!-C<sh+kH?G&K%cY=$f^ERK#4%`3{=dJaYWEg{Zyh2nizRCAplOEw_bCs&bhJ}X`vJjjEExl}vE)Is}
Pl6Cf_mz*UCL4!-O9F{xXIxhZ&AczZ<UsXYNB{KG^(Sw4#tiB=-kX#>`yp3mJG*TH<J0GjK$6rm;~lX$tk|F+*5D*d%AN8o_|tq&DEUG+FJv!qGw4Ne<`OOQv<(|==`&AIEub9LIa5k9lP#>o+VB1BUkKq-N|jRE
dBrFm8#<e4lOje#&tF@SyKK)k<(XV!@(e=xYHRi|XDfoS)-H9$K{z%4JOe1d7K91;Cc>(}M?{8($lb*zN*;XTanG^o9$vmfJXqfYhtN;C)ci|s0x*Q5bRL++B_c3T0+!WKBC_7%8tEb~$f`2u>3~$ETE7r-T!RWI
#r@2Un!e3{27q~%W$q=(6YLkmrL{y^(C0mSdGzN-SX*VN?cYMcLz<Jx8IP+jl0rZ4q;SjK-_rrr7N_l!%@5f#)LWzL2v(Z(t%=;tKj0ixLLZjpE~ox&te;;Gies2Xe{N5Ls@uRnBSdhDin7uDjV1sbqv5B-??_Rm
=et%VzZTbj8WTOK@)!B<#Au`%0tz26qjkmrUfx^^#8-*pwV6lY=y_iva~Usis1LUtFAb#T5rqgt(aNRcDX_zO>Bor+`}g|FrmNmOwK&tLD)`*n`cZCaOBK+7c?}fo0~vN-fTk{9qWJ9`ZBUJF3ClHe%cWdLm_3z*
Q=G4h6-`GsS})%5Af?#65{C04*XhG0LK?#ih}fAkmLXVl<yDe2_D&=M{9w6X!kndaE8&(s;uo5yp5?b-cKVM+w#5hiPH9iTEI?@^ieKOVLlWy-1-cZ>gQ32QtbMC%>ptF0w|3<}KA<i6`Q!Myh_e*+z21ig^6K*E
z}0uZo3p}6f%`&pga<BYk76+l(>}3R94L*bF3@KYo?Joc9>m2GCc<f{d^zilblHWBprwyfFM!@_TtWic$6(=6T3MwpR%AyWc7;Ypk8|%|;j;P`$GPgt&7Y{*Jk*CrA^-`;*{Ue}@GRld%f}%k5}mD=2rM1tT8O$=
5L%IfIK!i19K{Az<-C6+CG%tg+!fh%<;lI&@PU3L_Jq2%gTI=0XflsA>k0R2vp;$mYn0M<t=bWRA2<2TDG*sQ5LHE-t!~6!9DM$mCc<~Ap6c(fwH~?eYkdnYMk_D=ls?z=O(O;mHkWD;k$>4qk7&)!Aah>$tL!wn
X4gPrDt-K_u+QJ|uk`~oyOuuRonF_5lbk?=7)*Q8CbNB6ex}$n;X51If>KQIR+#V@0$Sz_g3@QQ-8QpX9c4X-TJKU3VmEla4!hht%j&#i5l^gRnj=I#G?U<$PR<t9(jLKECG8w}X`&LYX2Xxo8#`XrqlwJb+0aeF
&Vi5OEb(1fqtMOcZP&IzW=^~(ZBnTT#-7AV<HELv_2j%tv$)i)bx`*)VKVO2o|-1G-Cz{N0K=E-@i*)smKgG73K0AXxI>iaLB{QXYV01VjWq8erjLIsbCM4WY}MyQP@r5|jsVBU2ky4l^FAFsBalXp51mf{K1x>A
9Z@l8M5E>(*pk(aql3xZdHmth)bL#zIY?wP9|@a$qF}HurK51g*n8nh`D;cqito&N|3pBYx&~VBNQ9Y)-ZP$Q)Un`f$(L_he{8adyO<ZO%9VE*j~4^KV3L;AJ$OSDg`nhKAve~R-!oPZxc+Uf5tg++XCRPC!h~e=
sgG@wmQrhgst^hRAh)H_)ldRf3|@z%oW97TY`)3)<vXjJtBQ9zpF!B6;IxBW$<H>d>-)>}4K<JrZm;oaq#B%tj9_n~=xh}ip3`$-Q&{ie$%w<?X(ZvBTm$@GJyGUpU`XWMFhCWM*+=PZ?9^-x;fQRc1_1t<eD+3I
2b5$d|MCV%IWxXgF_Pd!9WQhjGlO`w&bXrY2eGLZ+AZ68=CjPj>mZv1`L#6+F?L!&m_rqSiS1Lr6UQ413{y)xbt;ZEUQCzLq$p&&A(jXOkk)|mfSU*8hKr1R+P5d7`*}&o(>(`0%T~2Vw$<x2rZBC;JJMvnb2BVA
ck@Zn-CxfuX6OfS&>b(s#CrBht`i>3PgDa_IQMRE3?H~Uic6ZMqR)t>SW;yc>s94VNevJ~CM|cqdsO&W=O^di2s7VfO(jDI+ZSp?3ICJEGn@j??Uet(>h}Zb|6TGj{Q}40k|UWGcDlFMP;fK*ICLR}LUxaham@M;
=>)!)iRNN>2!#Iw@cT9}3ms2~+CJS?k^=+mze72enS%zJ9&FLv|HO~xsKJ{5WlD%uM5Z5LynLz#fIY(}+zphAS7Tk>^%biZ7&2d;U;e?I{-1jKdPxe!=i+4bYc9I~qPFQ`rSbmEX!LEZY&VZlF)a>iZ{`gs-J!FT
V&<oY72)xu&F<%1owC0LMmSn}h26#?Qi#aRQ-4T!EJv*?%K-Lcl<(<X`t$bg8wD6?`&pQq;zQ%kGiUkNr^Svcqp&@Cs{~JgEs9zjG0m{5sqyo_Yz*SC7iahE^D5qSMkYWsLzP9}Y1czv+w$8J*O?YO$=iE}%82x8
kGk_fWI#gcN;q=+v3RX0mkHS?txq1jo1->3oG1-78jau0kW{<O5O!>e$Pk??VBAl3o^02-sxDKlAY3VZj>tfnj|iHLaav4AC-{iM$<qduu-Ju;y#ig$--K&TdMy*SYAZ|rH^~SRmw6>hc_c&HlG8}{Q1P!Qo_bns
2NlA^MOA^N<-6lhV`xzDKf-(tV#`4pu#SmVN1z29-Jc_lE0sepWze{ky5qKJWr?yDT`O|WBAd|X9J$3sl7=c7-y-`j*_P!LQyM4M{+!X}3+I!iRSV8pOV9gsVp(TBgTeB%DZ2(O?dduznO#M^cfR_r3{R|muPR0L
)MuKGAZ&utL?L$IVvcvmXfIRI4vo0pX3HjiGbX`SPKU#KxL2E>J#$?#TuaVvj=Deyt0LW=E4_3)q-s6I$t1Fr(vb~`<w=wgy{UR}<D5!jgdtYKa?K^DDhAF<@tsBHaal{4Zvf!ez2eyl5UOLhXzDNDX=;PxqvWdK
-c`{<nu$r}aBaJk<*<`vu9XG}-&Y{DxdG%Hh6bZ7t49Vu8RPt;l4HlS>rMQb{b&#$sAXZWp&vsPNc^J-y}-c`l25?{-s9dKQVkR+B{Vd*EEI0i%qs9`x9O6qW84bMXK*gfz=H*YsxT#HKO|DQ6f>c|5SA)qHp_nC
&1*vi6<vd=_`PUm-GO@vlQ*n4v}M!ewWG+gU5kyu$iHM+$N^-}nK5k_q#N%@Fazf47CKSx!mUGv<tW1Hg^(krZ32t6<jn>)E?I`4rOn?N+Z`%VU^6oz{)tMzouf_;D^U2oCp!>5O18&TAg)_@-%lajslW=|;^s<V
9DhvedsEw|2l=Yw!>*+=M?5*TyZraLN>jS}s^H*sl9f5QUH1OB0|kR&b^bB_?kB>g;8cB&Y>d4{%(yfLgy~o@?Y5~znQClz6_JvJe`iR_w9bsnuC5DPdi1A(B)#3>mj+@^m)cgil$?^?f6G*`Hg6tk_&Qw`ayxGM
4{t)7$x{d0kelHXzlQX$4_uT6V-g7R18^dE<6o!rLDL}2-p@|;?}}Q7rN;hL=dMLAp5QFTjyKvI^nr1=eO`dYxqb7$RK$>XFFRHX6;B5|b94W{`@+7OdGcWmm7-grymR^BB+rbQ7zUmm)-H1eJGrPn^W(xaMVM7E
7O6d69LcOn+hN{!wBvAyL1=Sp7|NX6E{<(rE@ac?me8i4ffDc`R~fRs6C|c59g`&H@DpM93;s2jNel<M-1Kn1n0x$Ye`N)cI}h~$8L@0~T}$Y@rRo1zqq*u}$#gKZ>q_~LUKnRIN4I9@Or@0Argf#-)WKqa?X#IM
`X!DISjnKE&y#Cy)WNBai|)mNnX$bP9OQTB@t!9lI*C?Y5MmitC7=D1h&P;0X>A_6EsGHMq+S`&a*pFB^bR8S!`_zxE74{8#|?CoZ9F73g#AaBO-1L8iB8SwrS0g?i-?j2cu*287%tW*(7VRlA((kMUteo!tYI23
c-2OOOvYUfJL|OS?Tg|(?S~Cq#Gsv&0Lqi7nPuwZ*hGm%39;&XNDg?xuc3Te<&56kM4jxse{idHObX*!i0H<Lv%*%S<A{<zRqU(*<Jru^#i*)!FSFs5p>s7CwD4<maQ~&Jbjc5hzf%d(J<5{}N)g8~(4)3IzD%-6
^>h3aM&&ysze=l9)Wx4M47eg2td@+Ig?=w`k)HTLZOi>a8leLZZL+uAk5*k#{D^9T4;9-4SIni6h5!xSC64bW$`V;#qz#{qDr;a6S5*Ld>PAqS!qdEFb*d`jJrWP00-a4R0%|eMcB<C3MrUM?E5^f;9lS>F$qwpF
@Wop1jp{3Tfwu6KCG$6)N*bDSeG5V&@3)cB&k&be%qd9BrEkddus;SM8s>bnfQqCZLie8y*6_#Ud?inJ#;!ejHQcr;G_rjq)2T<!gK0Mz00V0N(VH+#if=r;Fm&aO#g`ljC~eCOzVy2>&lRqPnOsu+K2CCyn_Ixp
wNpL|GhW2~;C+ix)Lc3C9&RFQ1S<R7p}~x&XP2tCLjxP2)GO@ytTw1Us}(EnR_YRPT(IKvH)~sm*l+ue*)@d((<15-oYX$Aw|(1AHsGKpwYobPZKw<FDL=n4Ulq315y$YSxd$(>31o%Sr(HLf9DfF0z9j&b4x*f6
Hg>5(mq_=#o)BDkF<V&Rv<fi<q+-FLmjM6Q#1^Bv!G~)*^u)D!h3jG1kuyP6!UVlxEW>6MBb``s?y0$&bz}iVO!w48fr_^?xh&<r8N1tA;3aAUvZ=0jwitJl%(R>{*`F~-*@t319x*RZwB0#>XSh!Q(_z#y?pY1+
wwXiXM35CH{c`OVOXi>`I3ug~g_cy6WZTQPjTRnnwcpj4dwbc+iWl8(lB{dUqjJ+rbAi7?3!SaNJWPDPN2=A&KBU^@$z-&Zv{Jq$)-BRkk&JrIl}K?&o7`3>Df)0?zklU!iTOS1)Xf>)4a-aKlnQfsFgW-fbXoTD
%wY!5cZ#(jA5l`u4Y@8_oqnD%y>jd5DWl#M<!rBKgrz&XW)wgXLRgw$<Y0_EO{Y1*$HF(Pnodvgs#(A45WG#moX^1i#0I%=B?-s(e_Yo0L<lo{rF_|7(e<W;0#xhtCnVskiT$vLXTDc7=<=!FKW=qNZ_;|ck7e+E
{;?4z%Mgbxg=EK^KE61v;<hd&G5(sS$@#i@#JEobmEOg=t}s%5>Kk2e8uWWfzwJm97+0ECz8A3BdG-t^r1<*nXhga{i5~v3xh;aGeC4q2|9@W&up2Yi3cW(g+jn&gT25|=^-deM{EmM~Psj5RoPe~s(Dn7SQ@G+P
Qu$`T1(o>e%9sdJkASf;S1h9`X9G)3lWL2io%C{ckEL)3ng97#>0EY~EMzm}gz7e#Nlano?VM;v-hS(!ajV-Eut>_oJe*-3`%E;!9|F=xTSUoEC4n%x(E0Z2zv+0MZ}sVJHFR3T!XpVXXHuSYxW5Ol;><Wo8LUfg
hwqxW7Z$$%v=xpJ5@tQ9*bHpyRd`n&34$TnJo;HDF;kn-V#>UGIeJ&S{X7sy0IO`XI;1%}bi)ltJ;EEaVEW+VAoP%eL~p8;9qeFu|I6Cmuqg(1kD>)S2)chOJbS(OX6H^x%cPt{u8erER@ZZ~AK}s*@<Ga+B_4TU
I3I5@7Dc@MEiQw0cu6DASC)gc;T1n+fAH2@Dowe^bQKn4x7~R*b5R$SZfl0(D*I@a1TCE_YN52sNkCehRNC*&ER@7%pCDO@0dm2t#)|9)MYIOClE##@I4)Hu4jb}Xwe+8_$z^fqtJ958^yT1x_Q%EMN)E3TEq=p6
ogGAgqnp2&W+(0i0)R^d9VWC<nw5$~Nd*}+jTzKvZL)noV;_cJtiy~Dv9fNW@G}LRdIl03BDP@jsOMu=Qi)qXMm+3GUep8~#-&kPBRz6}eC7%0x-}Vhbx}1fVlaAgLMI&ubqkHjgw(T|4zG_dR!|Ejx!?;OCrs22
?9iZrH%T38Zew=s{9mk_{uEiMW%<I=S*zGP>Zo+=`93<9RaWyPt$OFU{geRn;*H<_Xs~Mq1Cb8CX`YgYBXjAgYXPG<leAkS6b}SQ+X4;2lI<2EYaH#)Lx+J&W+@A|>~k|qRivbVmlK8-$9rR-u&A3(PWL8sy~3f@
ZBl7t74Fr@Ac1gTfmgv&7#t*7xj(>ZWm^X|tH~D8t!oTV=SxV+z=N_xt{-V@GZ&<fV<ZM`{GNzsG<A`E*k6KmEzc6=ez!_P?g?m*gM?dI1NxRhaG2`hFuVC-0GgDB{B2F_C+ESO8eJF}sBs=>8@1ld-bNb2kY0f%
qYZM2adQyQ><jO~y~%*)9(xZV$A`WkIqp;BY9KVnLoWz8i<z|DLlg8@vtU(gn;agZj7n1R5&)@sN7F_A&Kkf|KMpW&S2cJAmuo9A$5VgfzSoMLXagL0^5@~0(Rb@avhYU;<|t-RRME&nqdcPlY2_bql%#+YqIaCq
ov?(=BUstvA2tm_FYQ+MU~R8;91(({H-g6tZln!%F}haBtgvUU$ysH9c>yYFd|Lo0vo+Om)YO<Uv0nQthhq&)5fW&aE$AAGZ-H|t=^^oS)!HIT+^O;0<b5e8V+~p()hG2r0rwCQI|6Wo^YsnW;+Ft~@iYT>nvp$;
ay`n*>yS7q7bvyGTDznaFPT%&u8T{|*yZej+F^p6;6?ts##8kL`2?kJ9f=&tP{V7HZ(;YUM@c4V((W!fbll+p6Ll6gmuHSjlr~qvW_)!pcR0nTM?4flcq!lF>xSM{IwMh`uX-b|VuuWCcukmqta)_BhQis84+0pE
6M8E*etPoFs(J9=2kp;PY(LdYQKJ<luC6%XLorAx9jWIip7V(F0^G0%)Qf|%F#j@EyS+g}-jzZl&yFASMauG^0OBVDpZC@~!OtG;j_@P|-TzX>a7>;e1Ys9Us?uQ0z#XQk(WKwdhfL<=t&Ev9F{PucKB3UrBR2|e
79XAiT8J9*itBhXWzeWrwqDyybU?e(-)}FGRx=6OYO6wjoFZyS_-AupOPq-3?<nh)OSvBXolf{fMDXm!nyczuE+v|5#^%`^`-n+LI5c+oR*k2a_EK4!hgX;k{8msLyUPR2B(5EYJnReuoRx;-2@SDY`dUog{3`FL
H^_}g-KlTBtH>268sH|F%br%X_Qln=m<JP6{lBRav!8s|qLYk@mlV$&(eZyC%Ko+C-OMejHBquks~H05wP*hcNYpLtKW~%NmA;X|cuB2Q5g*`vP`eb1x1Tm|nuphOm2#mxUIhoq*AEx?7QlB+;d-wazZ@?d<6>2g
n*Y;c3JhE1k)dIRdA6b7`MZt3l0!RR_>|2c)726==l8{@C?~pZ+sk5nHY@sYNbUg1KnsM7HbQ#^TFIF^+}yF3&+I*lSPfo0Q^{=uT%52Sur^9Nl}WFa7^5f3M7OFMeuI&8KOO7>RUkpLT@)6A>;X0A?8x~CbD#C|
xpnG8V(-_M*NjWZCIH)`;W3uD|GV+|k;|fk7~AnoDtc|H#{CB@URez1aT#uRIZFU=$L-<;i*1+h7D)&#Jb_F(PH9S&&C{#&*L0ro4^Lvx1gfIKPvjKp*M#yWxs1aNK(jMTG2YOE=EQ$L1PGx=BGzLj?nLO-VMiew
DbG3`)pi$PhPTgeLZeS1f%aRl*bo@zCuTiS1~oiFjH$;I=4TQm4Z7AHR$Au~m1vl>Y=fhRH%91Zlov`>5|%Byfys|hLL?cDrizJr@r4n|`QPizWiZn%dqF52PqO)OAv2Dv9tPg(ufv~I1*c+tnoL^AS!*kBL@oFU
Y9%iP1vb{Qdq@y46o`}^aGy#<EebPOSM%_PfI~r?)hHRQPh)hnH(#2PM&qE5s09(R@^;6Kp{51p=Wn~z{uor=5PR*QW(qO!{Lb-EqI%e}LhLeZiU6(pvQBk}6tPp@t4B{sYS8@iWLdsveUAo(cj)AOrl`SWx<c@Y
MAfYX4y}}(#kN$eTUc5^epUwF{8btUpiM3-VMt&EEZuq^I&hAf%Th*I8-il-2lT4jum{!rjgX_{M($M27K`wPAZZ?T6y-J3G1lA84Og1d&riy!V|wisi}`Z~Cxjxs{E{Crl4g5XvCzJ8#qprr&BE6mHi6HyMd6K?
94BA&>fWJ)srW1H;NsHj(>smmc?fXX?#r8lF!vUj?@0-R1q6s8)E%x1T;yy65|H9Qe(^$Q(hn(&8};gJZ>woL@UU6;a)s^YesOPpb%XSmv}`PJkzsWP0JR15Xu3mMUjn|>7GkPGVC2`$@kR)-fcV+%IaN~AT+*Ue
`Y)q^m@Ifk<-tI3;535kLP{=bkc~mu$Q!fy>3l0o)`#LGl-ZQhL~+2Zt!b}RX^Q)`cFrE^jJ3pfdko}Aebw9na}`1)zPW@*Ya*^voH<2g%V_Jt%1f1tPd#o5k^QdJeAUu+n&mj^E8<Lwc0MihTrCq~XOl1H9ezn!
xR%|Qv?~h5uEZH)(fk+yzY+rE+#h3(E7x_1#X#jhQ>HM7af?L^$kd}&7gB*J3Rwlgi6gxFMuqpcw>fG6-_1s7C%>!TC`K0%wH{co`zi9eLANPk1>A^U#8uorMp=uTPeWJsBK4#o1Xi5avIsY*HfUXZ;>pJ6Jc?rO
FH-J+;wQU~^ld(mBR^ywLzdX%Bjjalle?uP2GV+zQ{SV+d5G>7B;}Rc4q&aFX+SvPh!1P5FsB1{vzOi-j%xppVm2h#TkF5~Jp?u{OZnh5H6U{Q=N98H|6-bQT|3AV9e-22E-#&WtXGfw#1a7kHobEAUU^yOS$wks
N(*}N(GG$#hG4(N`DLlEeuNx?xz!3%Ct<ZEc0M$;B)IQcFh?1C$|DXb%OKnt@)YS4U6x@f5ND0^$pU#XI7gDNZ+Q0)%VC^t#O`yP-<Qru2pra<pfvJ41Mt~{GfVdrkiAC0zFlZ#WkM__lw5ObyzE`A5BY*QzE=w=
=XM`gy7?Lu9YRavK=sPoMDCt!*hX|W%1aeC>Ga(FHa2)y)!4-=oiyh(d&1P5Ih9+OVf8%poS4nALo&#4r18JKt7FI1gcxd6Bh=Qw@<!b1Tn(zyy`vB^I%&9XDnwIoJpE2KutLL_d(g4K28#0!z>W=lwuELJI-gQa
sEkks1Ze;s{aMKDUVI~%SQShBGtLxV@Fg_)^{Lq79^hBtPBv~>wfR%1UseU2Y1j$+1ofzqdvzi7)U`O$Q0=VbfvtT@*F*0tJP^k}L+QnBY2F`u5xFN|16gI%-?P;ZZuqyB*^;9qkaPctyoZsib1YdVHWv(^2Eyx^
v7mJlL+&Km%Pj=IzPa`rqoiz~Ya|%sqi$?9Jm}snwvhttD7EW`|Ff?^_+jcjB^&rgDr7;0a}o|L5DBFZ>9Y!5!QmmcWEDZ;fl0qd`PZlHyTaJOGQ{h?cG*7m9@oTK@m1yg?IQp|DZ7m`0~^sFEIJV;=c8mdVMJ#j
|K@*i6-rZ{P{XJ~!`o|~s!P-=*c>9vf}ts#vD3HjdPocjCmq;TT|d365QH5<{>H=%8xO_ig=)IJa4-Ez30u(-fG)+bNDz$=nHPWU<?tMqg*?@r5>ijV&03<2=79oh2MiUrT#Enelf*h<;MB4C_%ACg(HUkg_y6{B
r9<#U1^fe_gdrzK&?Jp!4B5~nz%S`^_CoxntdVc<V!MJxfPl3&`ynAP$%eT5BARa&Vtz?(j6>bfa}?^96zM!mDZvpCV;=WyB94tPQ$C*CpfWQt+tub#i)~Hk2X>A)5kNNHE~PG;{tILp&Vc0D`DxO9AJdOk#Jcwu
>_;;l)GDLWvYv13N$txiQHh!ZkR+DPQeVUkGC}G^y2*W_G^KfJF`u4xpoGR6Q@fVX@o|E2dGyp=z_?9V5$16Vd-tXUMHE;6CF3k|4>@V}&aG*lnM&p|HMoJd$VSqr#xXNqj9KGTlHrID#ow!v7eT5#VX#}4O0=S*
b*w>Fx@c|I=FP3BkJLe+)zeAl8&8+!aElSBH|bFX@NB}WLErS*!%sRr?aW-=z4(Dj5JGB6xY&PNmJM1*Jkq?geiuZfR@FOhHL^=Wqy``++*~|Ve?uIYvx@MPZNi_Q`-jTE#RPy}#PEZs@{`62|I;$g7;jnc+MeV$
Nvtvud{oe;qq;^j4Nq#+yjY>=FNoDyw+>Ujr;wIzctn0Lmad56sF=86?A&zOfqngNN1T6T?D3&9Q{hCqc<2n9CBPNvLF?5N?N$SlPFz50?ntZm-F*5ajVO*Bodwn{#x!>284C&d4y)1oL6zT}ksm{=hT&n>T&r$m
^I?1cj!y_rs76SOe4@%N9>zZlu!f;annZ{O%-21s482#J<dsJ%w0j2E<Fvj_dI?m+&Ok$qw&hqlL@7DOOek=c70g?2{`#PiJk?oP7~a_zAIjQl`?gPYBJyvcRlFDe5PBsbKoy8k$A%pLv{WSBJI+m$qa37f5T2A!
momq%UT-RM+IbtlN39-Pw?rtt?})IE<o+JB4_nr1SMu@}oKJgSJ(EIxvOq%n=cN<!BT(V2t?vDKEhAvh+Hfz)IVtM__`${P-j9FhvV|m}rhVgQkJvRmWaZU&O)to<7dJn`3<x<r!FVUnj(dBJ%CBM(qseEcTAuM@
?Xxo%ki7}S3}XLo<wS9m`>GW5dk<AQ0OSK*oE<L%^H5D1$;Gw3*R(%zC)2_2zv-MVj1lGN0j?2}gSF>BZd~4<2RV5ulo}t8xN9%6HX!3=j0Y!OMF5)lL>ig+UE(PX-zAuh_^gB%m39zhRUaP(FbhmT7z6|8{&i6t
Oc1%Kmwj;?g9}S*4W8Qw4?~}|SAzT*waK3_ru9)$UMG;Q%AB&e$=c6#iWZA&cv`H7FKys%FQs(LzOJKwUS~mI1N%cX&IDwRorVoq7~n;2ubxkq!uPK(JzT7a?8jLVwLG(_4=p&02O9xP;gCv%8ZQ+rY(*v$UCFU?
O;Ud7YHqR`AoP}(DiF-6u-Gt=9sm8+`QP{QqXm4#KD@8--&8gsju1WAK>yIxH8z;6JuVq5R5ovij8W{^zPc9T4lXTM=Ms@6*~s1o``9snCe-)FN*JEhsukgSTqmE<KwK2#v48Mir`ympRaniiPPWR>R#69qOVGRM
{fOsCh0egBwfLQNh5+VBOHS$bH+*4z_9dMyq<gjoqfh$TUd@&POrfF=!Mpk==WDOAT7rzv?Y)AvMEiE(&?HSk->R@wT{=1?x9q@*ASItaZr%M4`4+o0nJS*f#n0+pQ@SPJmzb;EZ8VJ;3?&Mj1LQDSse6vnQQF%R
Pm3}nvE5x^pH(-pDO-h$f4KmNaSpar9%QY85FQiJt6Kx4kQd>&R5PXV(=0cz$aU%OYUA!EaTTv1<=9($wKzu3Y^$4s>|Po?eS@VMUuNt>Yux*?WMgymiidr(86i7X>hEPwT<&Op1R!>iZK{)K$V00>I~|m_>OGy^
F@Ca|xv{%*>7&h`4XUcc3sGSo4Gn)E6Sq+a-Y|w`OnJh-Q%Cu-U(pBP6<1}7Y*;{vk#u4B&(rB7VVy4Y-Qc+O<MzI#3rpJ!?1(thry}}LOMK#Ynb###hVMon=;atS2kb=4^$gi+lH0HhuLt1IvnWo5q&D~TMKV6T
<`kpsd@y{DZ6MSR9?V35=ak_Pw-IC28Qs^jvL%17d-WO$Gb*e{#SrXtOr&qJS$nw@!iRmi^q~SKPKHvqpsLK)Tzm=xuc-*Ip$cf1>0O8>Gr=q@6A>O}^-U>lGEbG;wLOVA++tHG2sU8)m!c#-s3s1507nq{8B<Vh
gqh4zNSQ>1q@PJ^8VxMVo!QC0&9~9sj*rM5uyya@&I?u%Ezf~pl`3shM4ezvx?(s2IBC+g>u<G!PdfSQ>=>L|Wuz)KraLSD=+tEmQ>_{fgd$r4US}d&H={JBe^Jwe;kDr<By!=DF*wdPmO+9hL>r~YGbqg^bgTbN
ST&>;Pfz~xz6A`2hA=rqgtF|zSKXm<qdTad-NRnVXDb7DM5wn?4})lqZJS7}R`~Iw%vt%vyD6nE<nV&8n7P}JZV}Q7rKd-7s`Gd85o3;0t3D4a!-Tdb(u_eY>$~CxZkz}=_1ZKKfBViDGNYRThsOW<o<`^_=}0GB
sL^6ig-FGsvO-I#honE87`8qU7(6fYMqvZvf!F}HB2-jaL&=+cz?2Z7kY4)(bF>6s?8pDrJgo-v)%%yT?)ecQrk<-$xJ))1`#WQ?qu3QMV@77fK?mPnbc_$__>C3qz*T@9l0qjeZmKEC_cC3cwRHF#_8ve}nbuD~
DQetZ!!1AW|B0CMBIYDmAV}CI`EJtlJT92*^##g1;__ce8l5Hw01FCD4PrD7v~A(X_SxS*i^bxJ1d#HW0bs^tMsh2MK$2C`(5%@tL8hoYq!*0;Q5WF1^Kned>SP+68Ht9Y@SoK5^9rSAr}D>@0?#v6T?UrbNT4qo
Ci+eL@y$`}zn^*$JeXYX0#CPBxs#!|vzzlyp{dNR9Jou(M%uh8LcwXJ67O3Zmn4e>Q?G1KlmK#zx>mROY^!kqw5%^XLHj@GTjAs`KlJ*%ZR}EY4)4Qj{&gveMGRi-&pv?Oaq*-23EsUz+lhsAezR}3g}7y(coQs~
qaEZ7PBhzxubIh~>_;o)gnxMkTm&@&(}RLaNZlRhh?$KoE$#6HBmqc&gc^C>JTv0F6L&3y+yf3PmWA?xQ(c^^q2u#|7H|KK^`C2zfY-<{81se?j`T&Zpg4*G%S^t+c5`(5;W;XOu~0X4iEj+fU-2{Uv2wpA)M!CF
)0r8VY!Ml!g8k3E8VQ))Y)E_EGPXO2GUlP$qzxBi)J~UUc~gL<ic@AY*jfP*$IvjACzRm-)*eU1{+3<LXKiUB_v*QR#_y*j1eoc@e9qTkrgzOYv|HOdA69|B;TefuNxkU|#T6l8Iz}5Y3aMMyxi9=dN`#9Y|6m-4
*$oorcj9*#!kKu07YDEoHzk<STu$Sfl(F`9yFro?S`fp9Il3+~p6O;XX9x_f<L=r12n4dm<G)Eq{&Ja&?)+x83~U^UR~|~w2f};o_y~WR4~b>ogtS8*V?NfaMo8}Vj~SpU2b?>38y`vLj}slf`YLGs*?V|^1FWYx
9vU+Bm@HrVQ9_0F+W||QwL`|5%}|n!+8AFegWHHY6fS`Ph~WiWct{Gi)E8Hnk91j@2`vu9Tpe)un*Le4%JX3o3Wdde;l64oB3PyU4$P-YuEy8(KRP$uIo!C)AgSjmdzMJsX%dCr0<{T_6*b;H+_*W(48zIg^pj~0
^y3%kKx;Z0m#fk<Ns~1abir2AsTd#A?xvjit?c$G462PP_LeWNE=o73?0rynhU_$i@*(kccNJg`s$5B;uH{({q!DWv%r9tUv0@pENsKjM7!+HcEqFv74&o%nrvxO?VWHxT{j|R&NIF!%n*Cx#v^n&M<!7e!D1_21
=lKoyzgsW(GWpVA!MdQg)mC0!^a%?;x!@7RaUM@u;o|16^_Reoze<-5<*H>&OR7vV%PR7~+6$y4>e2)$GHt-(wxAUW+uS;(jHRz7^SD}z5v%=wS}E_pS{nh!RJgvodbu#|=AbH``&n576?g|I$n0=b=mKV8S&7TQ
gqa|&@TLyHpea+84f8-a;Cs1kGv;F6xuL4kt5{ekR_D_=7R0~#9YztEB8`LTB+9n0?PDa(R(1wd)4;*>vTe<`+%?`Ot-zMz_HLtDJX#U;`Kh5@0I`|6x5Li>6g~nJ&+n<SX&D3v@x4l;NEp#4zX4@PeG=N*VX%F<
fN^hXXhYC~TjIQ!)~zcICZ^e`8oqWwwd&bwh<s0{fSB=Sg2hjh&vkPP&_Lx=-oJm03=~2f5Yec)=dYo8D)9F--rN;aF#AH{9l58~{YgOkv~%PWvk668)WJ6dG=Tf=lUvs5xB#ps?@JQLqp^x9u(9trBjPrg+&J*?
SJe3)zJ$}&Rqq6TypHy=Yo<&-d&x{zX+|kj%x&dtHtNADwwPe}mG;wMLI%@{Vcy<SVV4UVKGxnK3lLk?5c6!}@Wv{7x}68H;mQc9(%ed@X%cMzZ8&JLQ9HijMTWu$YSdfBFffhhD#vN{V}hka)1XikGdo$`zBP*o
wQ7chci+*cLU$W*Q;Z7g8guu9Q4`n<;(|zRtHpYzn{hu?G|2GbN*&Dd4TgzC!B+3XG|s5#3&>_3`W`1R8kK0u-I|A%{>?aPkCCbS)nhYskaetPx?2kc=S|9A)Hr`$AG=kDa5w(kaFhnmway*)xuFSzG-=tlMD{|8
^vB7JW$BZc6aIi_sj;dp)ZmxkQg(~1-Rt|CfV2z#PO(f}gh?s7Ov0GK9AYW8+T+||;0pu1z_+H+wWI+BIA7u2Z+{$ymI!bx`xeE@7KwnU4oCc{3_%4dlGrQ{9o!ps$-b%>x*<wxQ$NE%8E|V;3W`CrW$#J;x?n!(
i#DBL(PT@BTuFN!dephU$LLZP8LtlYy#yFja{4?Ny+B^2Si=w|A~O*V;GHgjftRB76cPLB<{4gzbtu9l_8tAaD?!Brc6M||3z#QaO3}i1r_A}g!((jKw*&TZO9G$7mOMu6Od#bW1tKbaZNW2NI+PD6uKzrfbW6`W
)(x<eg=bn0=~`cn=4^gKn0IZjJ%Rx6K<N=;5oi^VSBlNZxm8hu*ot>`@p;Ugx0!@-VZ6j$!%Inw;9mxwkRMD6(3esjVRN1Brv5lFO-9{S`<bmFP<vWvTrUxP{is)Lp`r(rZi3_>p+mR_WkuN*Lw!dgZ)b60dJfh`
=CFIJ8SY7y0_yc)*&W%h7>sfxv#yRJkyY=`8mumzNTQeAPBW9>vk&^HkD;Y1on)$r%C2e*@$A@NClnIR%5338F}uy-U>kR8vPbFFZR|r0z4%0<<bfI&U%8h?rf(;|+V*{tHT8X{q<?3+`y5$_7tnPrEqXvO&=8T~
NL<QY-Nb^~JC$2vf9#MdYvcSU+ASJ?rnAz79+t(Esz)y(o?60u$c+Tw%LoJ<U}Io&90W{7)Mrz?x=4(jMYwn!#lk+xYB>CE%1V?>LBQ0URj_g{c5y6JT1i)+QObC<eH!@%58ma}kFd7$%@ET=Ru?z#bS9n)a~X4q
Wa9B)315f=h}Yxo?v4T`QGZWY`H)aJf)obp95o%s@7f(+U1s>UYcY8U7k@Y96qw932pD*AzIAi_o=->%0Oov80-~JK?-kqpu*%=7cqN!B?Czl}@c1P>NjCJ*1CgAZ>ot>>(1`3*fw#WBpe?xVEUo3gm>{xg`(=GV
SYK7r2k#M@q<g#^wsad2&--q_R~VSnMJZg+?Cv7p{62z0M~pq9iJrqMq;1tU)h|9We^Jx)<k9*Y;2`K+O|e6%3+}lGmz_Q>iiDy{#Un+|K*jGl{vpMp*p=X`jHn<&(Vqocj#fnAf?z9mLZ7^G|CXY?@-0S6Fi_Dz
96eaP2^wV6rpk=p{YjNS_wb#CzP#8}NTzP2Hk$|G4M%+z99YdXlSqumcZz_miKkWEaJZ2h8Et=IM;{bqq*tIqOWWsnbP(pVN_nZ7JMD}5l4NU-#w&Xfh3}qzhh&j8TY=C^j@B0%-qnVnp20?{jo>x@wH=g^O=TW$
@x5MMg)~Yqx*3r0kQ)Zn9tEm^if=GL$UE%HP7UG0o%*5z{cUIebB+7AyHoUI(wYJOWKvvu04>rOvBL(z{nZFveQb!WU3m3Ka-kla`d%<%{5OW^-&dPRI@Qg<aNY_vTc-W*krH$L#B$}5L~z$uMF^Kb?&KxY`n|c<
SRKnm4;3UC-Br|-+EK%-x#sH*$!5)Ky%5EklM`yvCjORkT9hu4<uNCp8xukY(G9pM<N))<7Uag&j3$PtN^mVWoxJp{Zht3hXh;q;2a1D&JmI8qBTE1FB)QSeO-eaM**ne)8?s$v(!|EEdPk^7vZgdxz51;=F2g-Z
s#6V;A8TB+zdAc~q1gDTWV~t6BOETHR8@KmSZggApIJ0dg9M17>jBctsu_v-#*vLRtK0*Jon{YP7weHXCj1lOES;*^BfYY1d>cOy-K*#!+i_fAq)V%s`+d&E>*#fO%dRfx#j}&LFt=w3&g4IxobsN&al}ikyW>NU
F^hrHWjz@Q{VK017yOvMi1y{$yrPhVz0q-DKj2VJ@uKoCGeE~96v}Wp`+YawnPTu=4}G1Lx-DN{D7B77!D$e;AKw*b@Vr_6R;6@Yll0lXrm!Vq)AVK9yo)AM@tlG;!Rg<f?R18_>XH2~^jyOa;#c!4h?_*|XSfs)
gydHkD`OiTvwf3Ru77!)Q&mmPH!A7@Wwuj?`{uET;UL-FNl@n_vYsv~l7y$WXS(jWpGEXHMszm6ncIV_FaVbF>(M>%RJ0gUDPOe^WF|+(YH^N@<1x}#&&6{OCfwl<+{k?fbeo)E4Kk{O;YK^wP|Aun2eKa|Rtg3j
+%5JQDPY#w1WIimTuFyP`sD~ZP0xfy*3iL2Spa7JrOANbxGvk;b}&q&JZEWtNxXO6IA9KJ6Rm#}YgBLfd-ONaPh=||68}UT#4>_Yo?Tj)J*BL&s~j$?pi<g#LNCK4AO=T{?zvh|FyTHV-(o<9^TE-Jcu2Syyx))H
teix(T(YF@*6+!fo+8kv(J+U@<k>O-XiSy?%bQo!Xkd#kQ>fgt-&Q2<;>eS!X(0gi&@CKqUhuxzgVPQlu|GBFW>9kW;-@4dT2K)j^v^CQ3h8y(sKFa)c)2XY`C<@HhzCHI!)L_t;TxG45g@yPX*IV{#-*&hbMX%4
m`M)m^8<D306>EFnPV5+v8=2&h{7X<Au5a&>cdKK91FP11v9ud@_nGs3&zu2aU#Qec(RlX+Dwm$7S!d^x#W)t44}E#nPnHD|JUlYjW?76-;N`M!L2yub1mNN6z$|5Hw1&x?Aa&Mz)jR7WGXC~_m4BJ3_$6Tq%!qu
)x5%(eT#}JlAzQxzZXTTOkQ`jGk;TC{SV(`u}w^1qHP&fV~kTjaI8g9ocxc}2<+@jA53h&z&crH6+hlW`x-?*&L5}Uh}y1E4F@4lo5E-aoKWL!Ta(x$8Gzfv<HSngbU_vdG?McTJ=ny9jI9EtNe$~bjzw(A*fDJe
%t)v08LC@{T^o=Lk^F8D#gY;f$HJJ+QbnN|P<6H!w*{*<Xh=p%Q-+1v+X-Bd`T;yjVgMJb&5FSuvoyydLpHLF+Y|uTcMD#JrvGos8%sOQ|HUn_@WZVdWc+iJ#v4YYxzRgttdlHpCJLvJAF{e@D3Jv!2P#ajsMi<a
5ri|D*{JMtO7UVLoo95te<v@XMDjttk`-%Sym7<<)j7S)Kk^F!Mus(7vY$`OT2um_H$wYPn-UrAeSI=227!mHO0ue_B^DINZx76XxnPf#-jYd(t#or4>gz?P4Zc>xH!u+X1uFxAZV+pRD}QA8Juh2Cm(%<3C5Auj
?sn;xX^K#?62=_{7|umCFB|J8I==E&bU<(y;Cev4uVmGu0(eb39>}FVj%Om8@@$T)#0RrL71%D+!^jG(YWf%Di$DZb*?g>hC5F}o?{sK_wNDBlB2{+(eU;`f-3-?+TvM#jYp8tsQ!El$hy^Rt`=pyN?&23Z<N5a|
9OB6fF#{1FJ-dUA>jInt8#9b4r^TmYORM3mHqQ0y;uuU@XJ-fgz+*)7YsYUa3`B!DY%4_jST*$=vo)<#Gx&Z10PrJe+q(FE#F>>CbF~rG<@Qil*qeXLe^_I<lJCH9NFrzmVj0k+7#Fe^cv^`uY5z&?KB>BQta6+Q
pjtrP9GT+c-B@UmnZ{0{@*QZWvd~rbm2UTuaePJ@Y?}0E5UvK`79UA4EPT+cV>d*UWecQrLFb&wA;yRx7-D2~Y>vU~?sR>lxQ`Bml!g0bk7u|t8TtJ|DlC7ZX3S9Uli7LKZpCke56j77*MKGKj}!a?Q)<sxv^P$>
3LkEr+fUlaJf=3b*7#3h)4bzXz*JEnixLpGAwRASk<r=UakfiuAq<lt2P6zxR&GyZ#P5dxC%mIC_!Vh7E;-)qW&vo)sf66<n8Z)t%R7}ozX_twFr~Vaga?)<aml4Jl;ALT9boWW$HvGP|5|cn8*ibMlt}aTTtWQ3
CIrM-65#~dj2{J8%z}-2S021SjS);1<rIDhqK6ysq4!os7)?<$QX}z^w71lkhLQih_QZIwwJprnEN_R8$op@!8J3?YiaA3s!@z{HMpkz&Z+u)rhcnz(%9@W)5h$jDq2=D-g~8E%^!j}}34rBWEeTb3LJ##S_<;#9
(L5UXHJ~G&wbgbZDV(CG|26bP4P7>z+)+mZ$#(1majtY@t*6%czIJ$ZLgg-XknmGF^wuxPUr2Ui&wq`5NN3b$8U4^g7e)daGug#fb>{eH?>M`$(MFHbTX_jKb^)a37l8}6FE0mqL98bcLQBd}J#xseR>bpF9K`~N
C>@ChdnG;jx^K3-UL4|r65o;_Y86{~``y7a_sP`Dw<O7S;EO<|5a|WgLWQ(wH=cQ=o^q?{`_4f(5%SPhO$Se46G0oW+NMQX6WE^kP%ln{U=~^WdN7>TQTwcer2>nFIx~EGG4j$VKj_5u1Hksm=8O2XPZ>KUC;VM-
qYyxadFP7EdazgCw0eu?W)HStKYXNaSB+J06T!2U^1Tz=h`uBieb3at==yonrFwkiYRw6r)Aw#DzkVBFvpMo3*!xnv8WCe($d}?%-+%G`=;~4IMJTl^S&-Q4M9i|C*erR))2T0wC@SbE&Ku-TFfNBi(4jc1OC5Vx
wlNYo#%{WQO`ao+_X#|_tOfsmk0-O2xy)m)Md*K5-Tm9<u@be|G_m=$=GrD}iT|c|Z#^d|6()sQXPyh(4UNgb$Qr6q*SMWcAKAyaj3tiuQ^E$Sntlks)Xi>$esr~g>^#%iKBHv9g`iU&mrxLyJ<0OpK!E}B<xv*R
#+)Et3hAma;IeMmK~r1B4M|zWiZ6_kW38p^o#h75Q!x}%KbGfZSUm4{WL;)1ioDF4*E0=`p)9v>z`0Hn!E3xBJ9_6#LD>F2<K1kkXO;lq+^FVB2&s*-04zi@#br-u_JUXrc5E!D>x4q2<&OhlFmjkP7*g(dQ{3^i
dzULl)tOeZDRbNiu`XS#v{<0F6!Q55<4Sz+G^s5G#tbz7cw)B+wMVGs5_Hr)p~ZyLlj!PwjSYC->V+4X>QazpEujT3H1uOjh#~cs3Gn`{-*0*5o9BKtKNqkhbU*fky7&YFXed7WNDb1$3UcfrW38pP-urRL-^CNT
e^b_-y9v%PC3Am}WiCi**Wbd;wtZorz^`>tNnT42vTQ-#C`sGGtnU|@&x3^eC){2&spzc8z-?`MZSw*}R<eudBsF(bu~6du;-Ar;G13W(Wx9z*`;9kp(}+82WKsu3`Mg8<u{PmO$0S}6(hQkWQT2X~gI@zhC<e>|
@d+plEhDl7nSC>#8x#iB_!(Moun^Ddx|pPK=i5XbCH`9(EBBh9R#?lH-9RdaXu^q7hZVJ_LdNMZ+Oplrm@xV>#BC8GrPYfW`86;)rJ!0(unZj%L=?qUvaD4{76nnJ!C9_$R~B|5ri#GXy9sm5(z(K4)#HZDJ>bO*
Hj(`gVUtF3)LZ>wBmFZEfZ74ft*ZpNQ9q-2g6LSF6f&g(>QlN{fgnd%uRvE#a*ouEpUn<eFr3xG5K=eJHO`)^x3|+fKLUidtBA@3Gd>6cMYRog8PD*F`2?p69qLFWwxkN#xj>PqN+yao7@FZr7`(PalS%{i1fAqV
bc47eoieh0R{FJz%?x`6<fi=moO3@BZ#pB|^MWUGwX7QHLG_FJJdN+#-Q(+Yak!?xIFd`BPidL?9I(<w+ET)r!3}7*)*-Pzw1${K|8f7~rB@(F`Akm`6HxboguP7yd5=3f{`ELTMHXaw-D((~@j<;Bn=Y^xMx=Jt
>F}3tha?du3{dihNDh~=9O?bJPIBO*sWL-OaOb>qNYX=jX1Mf}m@n{DvPqHuzQ4tV=*Iy2hmK^Nor1^+5a2oSqirvN)N5G^7>SMDM31ZwR;FxV=(sj%TlgF2m6E%VTjQV2FlqMLK5kn576W``o2}vyCo{&@lh^UE
{~_zcs?K=u<S9(*#a>`tRSXUo=k67)`|T%^iV!o60%F426^#OiU_xTo;j27QApcpQ#9*bnN9EKQvPAX8VLx^Hq2z2E6M?iluN3&UC$+GScRoHMGd>2gcLL#6H9l#KpP2xsyd&F#xg1;-UIHR(pUZ~24YZ~j7=)%s
DlLtRv@*P%x+W655y{1~%2@3)l^fB-2;`>|k(D8`3tolPxyOU{F0&HBLF04xBy8JC`U?F3+;LOVJ12AE`Aa%zg7>qS)eAy%056@Qc>H*N5mBw>uzL-7^Clq1t6e%GMh{K3rW^X+^{WuLIBV#3;9n)iXK_}lIPaE8
>9>9W^X_1q=2N7==fZHpWBot{ZrWn)es$p%+O`H}Ij}UV8r5<LP@K_W-M*B4HJ3@WzhXyVJqf*XkID+3VRW&)rnef7zlgncYdDBC=T?dj?(e9&fBkF$<=ME7%x0obNMVBq$acx5EEzI>6Fmc+m#8L3^pS!VII=!b
wpFljf}!!siO-<gv{liJkl*XGbIsyNJSbR=h*5J1@pgF1<sk?KPyX?eZ4bQ>MwAe(s@-90IcGrvl_%;5VXi$lbZ-taiR_-CeTo%Nthb+>Q#*)gL{GwL^HU8N(7%b;`wfl`=S}JM1C4NAqw8hkCv76<MQN|Q6E-d*
F1k0lLiO(zB{VdZN8VXr0bCWmcF@pit}c|9UOgYw&g|3H>`6R!NcgGpoK#^}991CgjB9j=6GEan-~a2lve6$x@WZHWh=M)4Zr79wZ?C%O6wepmlGo&eG{S<#mN!Tk_RX;h$dK;+0U05dTS*t6pd-d=KarqoncoGy
Z<KK}<?My2QKT}?21vPH8btBK28`0hGukq$pa;9Y+tG_H4tE^}?R;ZDz1ESBJHlNk^+qTx=s|aj`LQWrBd<CX6@VO5iRA#NCqO#o<L_<WFhub*VpoFd?Ze8;3a#=cONZbnBMu-mw?HJbrKO)MmP@Qk&-HvR0}(Nc
BVC(2>wQU@`zbIG`W_woC)+_8Ny;rLSB`06u+h-CI$1Z{N}3u!w>+^2IXxxCL0_;DUkna!hEr~T*H#<ih<5Q^Q!=D-JhvG7@z(RS1&SrhTc!JDl_?}ZaE?oUfM1HcbL+K@R9o9HtZog?i_cxL#Lm@W;ynG9Y;YgN
o+~;(fKWwgU@}J@n&OAZbnwOjQEVSc!`x~TAr#W~xam{QL#EUWA=iD7yimXe?ON&3OkYk_=dIRExlQhmH9l?D?1rFsizwQp+G)ERX05+5_JhZOfP4fo^Iv26dQtWl|96!|V#$Ff;+nLM*E=-HrNDfTMP-raMQjYa
?3~cF&TSa%LbxsjYs3nW1+2>N<jWkDt&D0>sO+1E_dv(H^!=48;x~2-63+J=B}dwFkMIAG!7W@0I@~xD=-Nz{0&9a|zga+IF82A?{mc2t{6&***FsnaF-*+$757^Ak38-;qp?Ozb(~Bx=1)S2May>d_NOCsjeF}x
%&+L|!P#>)<7!5A5aVu8!--4Wny08qZcy%s0R{jarK5g{CfE9wVx^qy^iH=&_f;v?V0kdNbH1Y2x@^V*R2FlA1-+KXE{;I`)P<A&f~HR67Y1Cwji0`qadZx?8w$>pAyodNlF>nnU=bNQv73PB%;s#CRK1j$0H`j(
Cg{aWd92sT4F3pK683u6>BfH2U`<p5HMHa%JtzIKeJR1fb&Q+U{pGA~|NVS<PBPRLqhKPVlR`C$B+W(~vSeay-g>igaBI3p6^zt3`mGX<+uuXC{Nj<1%a<Ia-q~;H)xtP%^&w}2w2`w07GjdgKo9|)!<iA0v(-}l
{XaG>L9|644^?uv=UFJF_tVwBd-^UKtz<rVb*sJZDMA8Mj!N^Cy7mIFbMO`D_AEEmPXh6}w3o<96TveA83`J<+!-_~szX*fSIhYdnKg!aoT<H{;zb)~xrEDQuVK{%0=wb~NDyKG0_<X@qTye8;}CI|jFbOB(J=5M
pmI;lWwMl)AbgZWR0V82t^+o&Z@TWqpi(`jYJ^FqPfZR(;!KRfP!|W2az?fie2kT6!>G$(RFSz2wGqPo=Z{jeDqK`ITC8hrTV_vL1pd_z5eXjv^SGpQ8cHAxT}3HffREiqik%~D=}^|<DjY_Rq}b!hXM}kb25w;q
-O$#qnOw8MWd^#F6{PUhm#R@AsTEED5v}1F<*tD;Kmv{S;IyxkD9LCh-FQh(&DOMb2@2B_H-k25R@!2rPMk3l<fu{*!$ju~%c#y&H%U5(B{vtDxM=y61r5TU6w&AkTF0O{aDr*4@+&2+mwOkxl3YJ=63*Y42HEHj
`$`p7@gayTam;LaY#$#F8w96ZAaKsjU|s);^LaJAhgyR4Kx$rsALQi$sVp{9->;}IZB^fs<}CS2clsJiS)#hRwwnexi62mb9u_EmUa@(C`0QvX>~*MS;T9+ajso5!2Db-*@jEOomFD*rAFDv0Ae=Ga;2g2PdXd8*
1v5+lTV%Y^NY|ov32ws<<>w`Aj_nf@dx&spk)FsKvONK_7mSo>bsuGuakC>SC)ZWiU$xl9<}*QdbfZuZMsRC4LVvc3JNt!h)3JElNKM^`fr?ijbz<ihOf{3^UyctliO&Hy*g5H#QWoZQ!dD)rvbl_qO!Pq`V-4oH
fqgJIPcK(&hQDMREA_2ykbnatKKf0R=ZT^_wDEnqT>6Ggi6y(qN3odIP^`u6U<4Bvq?u_y|NE3&Tn5+wo&zR!q@oObSBCx>rvJ-z2(}$xFDOwHUaaU8P}fbtV}+97dw~&6PcqLQRT_F5`7i`tr?;`MXH%q$>?2CQ
j86Ezp)#U|V(7O`>MnX8HOM}2Sca-br7d9C7pY}o-S1BuQmviE;)$|_tdiVRjWHj-8s6(&K<YOL4ciM%ny>GHsB%p9=l`+}Xyo&;9$y;pnd3pD2s1uzrt|jZ?!FAEUu1t{E;;W_zuy&mo@_9SzGbxOjiDF8#$i|x
Hr1mVTBv`^&=SMW1bqXY<%=h$Al?bD<AH_bKFUBlaC>dk{Z9O}ls8ofRK#24)6&@L1A2uh#bKrKbW9i84DVx@1>La<Pp?UKUaOxt7iPNh=KQ<ztt^LeEcq4)uylJEZS*=vHe=53bTqeS;KfqE4779?DDVz>DJ2Hm
zs(7kfT|_3u<BUxk86&c3`J|XtZ=fgvWPi!qN}=qz@aG|NNB6<1*{(Zoz2`nSwI8!rgQRgVhNN;O42$zsc`LX;Kr>P#}snM2lp-4X=HvyX{fp9P(b)zY4&Y=4w`&JRy?TW*CE#$Fyh&>fb2EOkZ|th;d7H_TR?~_
d}t&=tZRamI0`{8szqHa8>ufTxn5TDEg3_{PM=2>%#{8l&8|xJdD{jA{3nsRUW@!+Gp-l!H|g?bs#EEp1*7IqTT?KkVK|WfAAhxQKdBAt>2PdmEVuy(@`lq^4$)Q-D@09TvH64fYT(z|RW!e0Urr_82T6Wh@Ko@t
Z<w%)Y)$TTx`mW3P-}D$3;$pib%<$&!I-{=K_AY99-<Q}$4Mku2*t3QWJhEDf1Pib%8<8*I>w-T_D2IVn}bOA{!IsQdUiPj9R(<u3AV%s0k?JFJA9N@bQO;wsjZJ813DoO3`&d^-neYcPMn&YRD2l;WHl&<5tufN
k-RO>uX%wG+S?-T2)Cx$Yjanm%1h4tC|~&hOBlPDRWt(!bOHO6Pg0KE&3L}pjn2^YZm_@v^q--NWU!-5DxC`Hps&@=fHY|sjAeU%%XrVX8o!*k6E~own*UUdyv)D+!D#CcEuh#WIrhGCo%g!y?lrh(2hylOaEu0@
7}l$k$F>nx*l{O!Jh}Jhv9zdba5;BEM>7|hcld>mzHS7=QI|=M7Z^*UbTj49J^o6Ee>;o5g-;o{k^kq6q+_*OOnF|`(*`0c_GsS<+Mm#8@OyW_*)oyJ2Z~SIxd}30HzxgUh8kXvq~JyxP85kvJj+@%p+i>^V!B1f
!rJ-qWoygy*`VRPy-~`>_vI2sNFFCIX=rMx!yS2Y6hq<YDXL5eCOaW>23PlZLJw+br^c~1^9RHey(gK_K7Ah;dFG%PUiP%+nk>fiD+D#Q`5h39nR8RE;Gd9FEJXe>$8rs90n;dkZ_S8=>FG~Fs`^e+rB>SN(-y{4
CqpC#`*}h1tcIubjQ(dPdB-m87{FbrR~ytD`M+oMF$PJ_K>BIrQT5!S$NuE|T3YqqTDVKs&#_t%e)eN-3Y^X4y}oq8@$NaHFfM9e^dBDSzU3c-UNLB^GGR)FM_Y-!j+p|Eu}fP8ABwK*50ld6nseQ69L!9zX;PRO
f^7{7C>O_oC25of=gTpld@4|0O0YY$7tSa>tP0iLu2FLL*YIAMB;Ji<TXtN2$t=Q8x*rd=;Q~*vhNM|XBfqN#o(VPGSf`)16%Iu#!Y8xtT?qxhG!LjPj7pG4kp6wu;PhY_y1Z54f+&7J=J98TFZm(FHIhth;YwF-
V05A`g%XNbF2=N?rA}e^`CpqCmFLqsqbQ`MF4(Ck#LEfQjM&+{`<k%$o*)DlJ-kJQ+Zo`?|80o=*Wmu5=$YITtR{~*vVtf?&6;@|ZYJbgxsBuxY#NMMPz3d%l0#AXIOB~#g9f=`P|BCh@#xmTjpm$>EZ0ER_z`@>
Wbc+YVlCm1T}d{o3%}X2dLB*mf7}g_ryB?I%RL%I2#)V4Ldh#M5C$>_Xp&(}vB>3ei}vOk<Q;}Su9=XQ97=+;d!O3t<9mm7wx;;4RbJu)o-3N|r!2)&ORiE-yy_iG42-z+#+lA^vz?;Ol@(~nxG@=&T)$rWGxlez
l)(iUh+Zle{-4J~XYgmPC;<(vnyAxdH|sbpP+nxL0NlLtnPGP;aBJ_-!H0Q7AwiL)zY@G+ENbF(riX^R_p+Dn!&$o!(_xXZ5OH5+5Bl=4cdc%q0@{9J%;yP%%lAWelvM&t9hmr4R5A!FF3Pq*l~9o%_Qtu~lb;M_
tNbr1U)8^vcs?%Mtk#2y$)T!=1|w2g<iFzD9Sj5P)t<8x=@ht1&YvqAx)Ly*%w=X>67QM&Ye*aB?F@92-Q{nEsr4Bn6|GRae$qg>{W8Hyj)-Aeb24Ju$=j^0k=&N8n95J%+t3RF!725{wYt|d9ANlKz0UyET%qB7
ObNmwMqTpPpD{KiD=Td8ClK(Me!G&YdZ4o=8zTQHh>h9%XaQCwC-o&5DLlz!q&=JPg)&cPR*J$$|0stcV5V`J@LCF!YFToyc(yL$;s0+)5{eR^kNE=6`9<Q^1PdKLC^}1Mu+5J4Bkd#Qlsg6nyI5ZN-*I#>grWU<
9!H~hM}V-wlF&93U8AB8xb8snfh{4mKh`Fr{kQn5!l>|n8>DRFNdZx^phVN2Z*hJUqoH5_;*#|66G~hLF+CG>XC&wqLv#d`)`kY17IKIdk!j|vNXj)NySKV8TryR8=LL-yeW7wAaR2}StgAF`2;<eF00HaQ1BtK(
xft|yvBYQl0ssI200dcD
"""
raw = lzma.decompress(base64.b85decode("".join(packed.split())))
del packed


UNIT = 1000
EDGE = 15508
FACE = -78664
ENTRY = Fraction(773,1000)
HUNDRED = 500
SCALE = 1000000000
EULER = 831817148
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
MOVES = np.frombuffer(unpack(b"{Wp48S^xk9=GL@E0stWa761SMbT8$j-~$T*z+C_U0C*`U;<uDKjUVeI^2xwP97{XW?+lJK%3_SGNF?J$N)^?Mrqf!-Do<yfThX@Zv+5Ug+V9u(eg5J~c&hU{-*vHqN)+<T%2iKrr-#Y)800{Jcf~`5m9`T(6Xg=gbxv`XsNnEfO{m*wm&+N5=f6sA)r<|NEW4}n<Dy(NBknDjQho5RVP|&j{D;qBd3aqK#WW8W<JW!U=y68@A%Sh(g*=YTc-e_)0N*F+<`tX-0DyGhvXuQ_uH{vbisTetsFBVnq7r6G>vPwH({Y-lB5kY!VY~@+$AQXJLaHvDAn#^PWfJ1YI9>X$-QNty36%<)4qiNtY_yklEu(`~wZ?>h0;1nh0))Np=KChN6ft4qQ+8vq)auc?vhAo95+5Q4KPAu{3t?o)4RV*de`GVDK3#92Hp@J4{KYuLKNN^XWk&p+@poO%oZybM&H}>}i6Ap+>qOUqTa@37y~IP@WSI(2|E#i^e{qY?;l@j81k%;Vg>YDC6;piO$yABfv{yRfV-+}9+u5W%#Zjktv|0mbS+uo|C=V>v!To%9j;MUDkuj>ayiV4(%;ka#->E*+$jvYSQ?=`6hOJ<100G<sj0OMzXa@^IvBYQl0ssI200dcD"),np.int8).reshape(-1,4).tolist()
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
