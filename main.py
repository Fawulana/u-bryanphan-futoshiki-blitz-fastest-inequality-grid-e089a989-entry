import os

# Domain masks: bit (v-1) set means value v is still possible in the cell.
# KEEP_GT[v] keeps values > v, KEEP_LT[v] keeps values < v.
# CSQ[m] is the squared candidate count of a mask (branching key numerator),
# MINV/MAXV[m] its smallest/largest value, DOMT[(lo<<4)|hi] the mask of
# the value range lo..hi. Tables replace bit_length() calls in hot loops.
KEEP_GT = [~((1 << v) - 1) for v in range(10)]
KEEP_LT = [(1 << (v - 1)) - 1 if v else 0 for v in range(10)]
CSQ = [i.bit_count() ** 2 for i in range(256)]
MINV = [(i & -i).bit_length() if i else 0 for i in range(256)]
MAXV = [i.bit_length() for i in range(256)]
DOMT = [0] * 256
for _lo in range(1, 10):
    for _hi in range(_lo, 10):
        DOMT[(_lo << 4) | _hi] = ((1 << (_hi - _lo + 1)) - 1) << (_lo - 1)
TOPO = {}  # n -> (peers, units, cell_dirty); shared by every puzzle of a size


def topo(n):
    t = TOPO.get(n)
    if t is None:
        peers = []
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        cell_dirty = []
        for r in range(n):
            for c in range(n):
                peers.append(tuple(
                    [r * n + j for j in range(n) if j != c]
                    + [j * n + c for j in range(n) if j != r]))
                cell_dirty.append((1 << r) | (1 << (n + c)))
        t = TOPO[n] = (peers, units, cell_dirty)
    return t


def solve(n, grid, ineq):
    """grid: n*n ints (0 = empty); ineq: flat [r1,c1,r2,c2, ...] with
    grid[r1][c1] < grid[r2][c2]. Returns n*n singleton domain masks."""
    mc = n * n
    peers, units, cell_dirty = topo(n)
    full = (1 << n) - 1
    kg = KEEP_GT
    kl = KEEP_LT
    csq = CSQ
    minv = MINV
    maxv = MAXV
    # Inequality adjacency, built on demand (None = no neighbours).
    greater = [None] * mc
    smaller = [None] * mc
    indeg = [0] * mc
    # Weighted-degree branching weights, learned from contradictions:
    # cells involved in a wipe-out get heavier and are branched on sooner
    # (key = candidates^2 / weight). Inequality wipe-outs bump harder:
    # they proved the most informative conflicts on hard puzzles.
    weight = [1] * mc
    for t in range(0, len(ineq), 4):
        a = ineq[t] * n + ineq[t + 1]
        b = ineq[t + 2] * n + ineq[t + 3]
        g = greater[a]
        if g is None:
            greater[a] = [b]
        else:
            g.append(b)
        s = smaller[b]
        if s is None:
            smaller[b] = [a]
        else:
            s.append(a)
        indeg[b] += 1
        weight[a] += 1
        weight[b] += 1

    # Longest-chain bounds with givens folded in: lo[i] is 1 + the longest
    # chain of '<' ending at i (a given pushes its value along the chain),
    # hi[i] likewise from the other end. Domains start bound-consistent.
    # root_dirty collects the rows/columns that hold a given or a
    # bound-trimmed cell; other units start with full domains everywhere
    # and cannot hold a hidden single, so they need no first scan.
    lo = [1] * mc
    hi = [n] * mc
    root_dirty = 0
    for i, v in enumerate(grid):
        if v:
            lo[i] = hi[i] = v
            root_dirty |= cell_dirty[i]
    order = [i for i in range(mc) if not indeg[i]]
    for a in order:  # Kahn topological order; order grows while iterating
        la = lo[a] + 1
        for b in greater[a] or ():
            if lo[b] < la:
                lo[b] = la
                root_dirty |= cell_dirty[b]
            indeg[b] -= 1
            if not indeg[b]:
                order.append(b)
    for b in reversed(order):
        hb = hi[b] - 1
        for a in smaller[b] or ():
            if hi[a] > hb:
                hi[a] = hb
                root_dirty |= cell_dirty[a]
    domt = DOMT
    dom = [domt[(l << 4) | h] for l, h in zip(lo, hi)]

    def propagate(dom, stack):
        # Queue codes are cell | flags<<6: flag 1 = became a singleton
        # (clear it from row/column), flag 2 = minimum rose (push the
        # cells that must be greater), flag 4 = maximum fell (push the
        # cells that must be smaller). A shrink that moves no extreme
        # and is not a singleton queues nothing. Returns a bitmask of
        # rows/columns whose cells shrank, or -1 on contradiction.
        peers_l = peers
        cd = cell_dirty
        greater_l = greater
        smaller_l = smaller
        weight_l = weight
        kg_l = kg
        kl_l = kl
        minv_l = minv
        maxv_l = maxv
        append = stack.append
        pop = stack.pop
        dirty = 0
        while stack:
            code = pop()
            i = code & 63
            f = code >> 6
            m = dom[i]
            if f & 1:
                bit = m
                for p in peers_l[i]:
                    pm = dom[p]
                    if pm & bit:
                        nm = pm ^ bit
                        if not nm:
                            weight_l[i] += 1
                            weight_l[p] += 1
                            return -1
                        dom[p] = nm
                        dirty |= cd[p]
                        if nm & (nm - 1):
                            if bit > nm:        # maximum fell
                                append(p | 256)
                            elif not nm & (bit - 1):  # minimum rose
                                append(p | 128)
                        elif bit > nm:
                            append(p | 320)     # singleton + maximum fell
                        else:
                            append(p | 192)     # singleton + minimum rose
            if f & 2:
                g = greater_l[i]
                if g:
                    keep = kg_l[minv_l[m]]
                    for b in g:
                        bm = dom[b]
                        nm = bm & keep
                        if nm != bm:
                            if not nm:
                                weight_l[i] += 3
                                weight_l[b] += 3
                                return -1
                            dom[b] = nm
                            dirty |= cd[b]
                            append(b | (192 if not nm & (nm - 1) else 128))
            if f & 4:
                s = smaller_l[i]
                if s:
                    keep = kl_l[maxv_l[m]]
                    for a in s:
                        am = dom[a]
                        nm = am & keep
                        if nm != am:
                            if not nm:
                                weight_l[i] += 3
                                weight_l[a] += 3
                                return -1
                            dom[a] = nm
                            dirty |= cd[a]
                            append(a | (320 if not nm & (nm - 1) else 256))
        return dirty

    def hidden(dom, dirty):
        # Hidden singles in the dirty rows/columns only, to a fixpoint:
        # a value that fits in exactly one cell of a unit is forced there.
        # once/twice bit tricks find those values in one pass per unit.
        while dirty:
            u = (dirty & -dirty).bit_length() - 1
            dirty &= dirty - 1
            unit = units[u]
            once = twice = singles = 0
            for i in unit:
                m = dom[i]
                if m & (m - 1):
                    twice |= once & m
                    once |= m
                else:
                    singles |= m
            if once | singles != full:  # a value fits nowhere in the unit
                for j in unit:
                    weight[j] += 1
                return -1
            hs = once & ~twice & ~singles
            if hs:
                stack = []
                while hs:
                    inter = hs & -hs
                    hs ^= inter
                    for i in unit:
                        if dom[i] & inter:
                            break
                    else:  # two hidden singles wanted the same cell
                        for j in unit:
                            weight[j] += 1
                        return -1
                    old = dom[i]
                    if old == inter:
                        continue
                    dom[i] = inter
                    dirty |= cell_dirty[i]
                    f = 64  # singleton
                    if maxv[old] > maxv[inter]:
                        f |= 256
                    if minv[old] < minv[inter]:
                        f |= 128
                    stack.append(i | f)
                if stack:
                    d = propagate(dom, stack)
                    if d < 0:
                        return -1
                    dirty |= d
        return 0

    def search(dom, dirty):
        if hidden(dom, dirty) < 0:
            return None
        # Branch on the smallest candidates^2 / weight, compared by
        # cross-multiplication to keep the scan in integers.
        best = -1
        best_num = 0
        best_w = 1
        for i, m in enumerate(dom):
            if m & (m - 1):
                num = csq[m]
                w = weight[i]
                if best < 0 or num * best_w < best_num * w:
                    best_num = num
                    best_w = w
                    best = i
        if best < 0:
            return dom
        m = dom[best]
        while m:
            bit = m & -m
            m ^= bit
            nd = dom[:]
            nd[best] = bit
            d = propagate(nd, [best | 448])
            if d >= 0:
                r = search(nd, d | cell_dirty[best])
                if r is not None:
                    return r
        return None

    # Queue every initially-singleton cell, not just the givens: a cell
    # the chain bounds already pin to one value must still clear that
    # value from its row and column before the search starts.
    d = propagate(dom, [i | 448 for i in range(mc) if lo[i] == hi[i]])
    return search(dom, root_dirty | d)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(in_dir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineq = nums[pos:pos + 4 * k]
        pos += 4 * k
        dom = solve(n, grid, ineq)
        vals = [" 12345678"[d.bit_length()] for d in dom]
        for r in range(n):
            out.append(" ".join(vals[r * n:(r + 1) * n]))
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
