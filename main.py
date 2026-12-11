"""Chromatic Blitz entry: exact chromatic number of every graph in a batch.

Python 3.13, standard library only.  I/O contract (make.fun kit):
  read  $MAKEFUN_INPUT_DIR/<id>.in   (fallback /input)
  write $MAKEFUN_OUTPUT_DIR/<id>.out (fallback /output)
stdin/stdout are used only when the input directory does not exist.

Algorithm: components -> dominated-vertex removal -> DSATUR upper bound ->
exact max-clique lower bound -> for k = lb..ub-1 decide k-colourability by
DSATUR backtracking with forward checking on bitmasks.  N <= 32, so every
vertex set fits in one int.
"""
import os
import sys

_pc = int.bit_count

# bit lists of each byte, pre-shifted for the 4 bytes of a 32-bit mask
_T0, _T1, _T2, _T3 = [[[i + 8 * k for i in range(8) if x >> i & 1] for x in range(256)] for k in range(4)]


def _bits(m):
    """Indices of set bits (ascending) of a mask below 2**32."""
    return _T0[m & 255] + _T1[m >> 8 & 255] + _T2[m >> 16 & 255] + _T3[m >> 24]


def _induced(adj, verts):
    """Relabel the subgraph induced by `verts` to 0..len-1."""
    pos = [0] * 32
    vmask = 0
    for i, v in enumerate(verts):
        pos[v] = i
        vmask |= 1 << v
    res = []
    for v in verts:
        m = 0
        for u in _bits(adj[v] & vmask):
            m |= 1 << pos[u]
        res.append(m)
    return res


def _components(n, adj):
    left = (1 << n) - 1
    comps = []
    while left:
        comp = frontier = left & -left
        while frontier:
            nxt = 0
            for v in _bits(frontier):
                nxt |= adj[v]
            frontier = nxt & ~comp
            comp |= frontier
        left &= ~comp
        comps.append(_bits(comp))
    return comps


def _remove_dominated(adj):
    """Drop u when a non-adjacent v has N(u) subset of N(v): u can take v's colour."""
    alive = (1 << len(adj)) - 1
    changed = True
    while changed:
        changed = False
        for u in _bits(alive):
            nu = adj[u] & alive
            for v in _bits(alive & ~nu & ~(1 << u)):
                if nu & ~adj[v] == 0:
                    alive &= ~(1 << u)
                    changed = True
                    break
    return _bits(alive)


def _max_clique(n, adj):
    """Exact maximum clique, Tomita-style greedy-colour bound."""
    best = []

    def expand(R, P):
        order = []
        bounds = []
        Q = P
        k = 0
        while Q:
            k += 1
            avail = Q
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                avail &= ~adj[v] & ~b
                Q &= ~b
                order.append(v)
                bounds.append(k)
        lr = len(R)
        for i in range(len(order) - 1, -1, -1):
            if lr + bounds[i] <= len(best):
                return
            v = order[i]
            NP = P & adj[v]
            if NP:
                expand(R + [v], NP)
            elif lr + 1 > len(best):
                best[:] = R + [v]
            P &= ~(1 << v)

    expand([], (1 << n) - 1)
    return best


def _dsatur_ub(n, adj):
    """Colours used by one DSATUR pass (saturation, then uncoloured degree)."""
    sat = [0] * n
    unc = (1 << n) - 1
    k = 0
    pc = _pc
    while unc:
        bestv = -1
        bkey = -1
        for v in _bits(unc):
            key = pc(sat[v]) * 64 + pc(adj[v] & unc)
            if key > bkey:
                bkey = key
                bestv = v
        s = sat[bestv]
        c = (~s & (s + 1)).bit_length() - 1
        if c >= k:
            k = c + 1
        unc &= ~(1 << bestv)
        b = 1 << c
        for u in _bits(adj[bestv] & unc):
            sat[u] |= b
    return k


def _peel(adj, k):
    """Vertices left after repeatedly removing those of degree < k."""
    alive = (1 << len(adj)) - 1
    changed = True
    while changed:
        changed = False
        for v in _bits(alive):
            if _pc(adj[v] & alive) < k:
                alive &= ~(1 << v)
                changed = True
    return _bits(alive)


def _k_colorable(adj, k, clique):
    """True iff the (peeled) graph is k-colourable; clique pre-coloured 0..len-1."""
    n = len(adj)
    dom = [(1 << k) - 1] * n
    unc = (1 << n) - 1
    for i, v in enumerate(clique):
        b = 1 << i
        if not dom[v] & b:
            return False
        dom[v] = b
        unc &= ~(1 << v)
        for u in _bits(adj[v] & unc):
            d = dom[u] & ~b
            if not d:
                return False
            dom[u] = d
    pc = _pc
    bits = _bits

    def search(dom, unc, used):
        if not unc:
            return True
        bestv = -1
        bs = 99
        bd = -1
        for v in bits(unc):
            s = pc(dom[v])
            if s < bs:
                bs = s
                bd = pc(adj[v] & unc)
                bestv = v
                if s == 1:
                    break
            elif s == bs:
                d = pc(adj[v] & unc)
                if d > bd:
                    bd = d
                    bestv = v
        v = bestv
        unc2 = unc & ~(1 << v)
        nbrs = bits(adj[v] & unc2)
        cands = dom[v]
        if used < k:
            cands &= (1 << (used + 1)) - 1  # unused colours are symmetric
        while cands:
            b = cands & -cands
            cands ^= b
            nd = dom[:]
            nd[v] = b
            for u in nbrs:
                d = nd[u] & ~b
                if not d:
                    break
                nd[u] = d
            else:
                c1 = b.bit_length()
                if search(nd, unc2, used if used >= c1 else c1):
                    return True
        return False

    return search(dom, unc, len(clique))


def _chi_connected(adj, floor=0):
    """chi of a connected graph; may return any value <= floor if chi <= floor."""
    n = len(adj)
    if n == 1:
        return 1
    if all(_pc(a) == n - 1 for a in adj):
        return n
    keep = _remove_dominated(adj)
    if len(keep) < n:
        adj = _induced(adj, keep)
        n = len(adj)
    ub = _dsatur_ub(n, adj)
    if ub <= floor or ub <= 2:
        return ub
    clique = _max_clique(n, adj)
    lb = max(len(clique), floor)
    if lb >= ub:
        return ub
    for k in range(lb, ub):
        keep = _peel(adj, k)
        if not keep:
            return k
        sub = _induced(adj, keep)
        if len(keep) == n:
            cl = clique
        else:
            kmask = 0
            for v in keep:
                kmask |= 1 << v
            if all(kmask >> v & 1 for v in clique):
                cl = [keep.index(v) for v in clique]
            else:
                cl = _max_clique(len(sub), sub)
        if _k_colorable(sub, k, cl):
            return k
    return ub


def chromatic_number(n, adj):
    """Exact chromatic number. adj: list of n int bitmasks."""
    if n <= 0:
        return 0
    adj = [adj[v] & ~(1 << v) & ((1 << n) - 1) for v in range(n)]
    if not any(adj):
        return 1
    comps = _components(n, adj)
    comps.sort(key=len, reverse=True)
    best = 1
    for comp in comps:
        if len(comp) <= best:
            break  # chi(component) <= its size
        sub = adj if len(comp) == n else _induced(adj, comp)
        c = _chi_connected(sub, best)
        if c > best:
            best = c
    return best


def solve(data):
    """data: raw bytes of one batch file. Returns the answer text (LF lines)."""
    tok = list(map(int, data.split()))
    t = tok[0]
    i = 1
    out = []
    for _ in range(t):
        n = tok[i]
        m = tok[i + 1]
        i += 2
        adj = [0] * n
        for j in range(i, i + 2 * m, 2):
            u = tok[j]
            v = tok[j + 1]
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        i += 2 * m
        out.append(chromatic_number(n, adj))  # self-loops are masked off there
    return "".join("%d\n" % x for x in out)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    if not os.path.isdir(in_dir):
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as f:
                ans = solve(f.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w", newline="\n") as f:
                f.write(ans)


if __name__ == "__main__":
    main()
