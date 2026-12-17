import os

# Domain masks: bit (v-1) set means value v is still possible in the cell.
# KEEP_GT[v] keeps values > v, KEEP_LT[v] keeps values < v.
KEEP_GT = [~((1 << v) - 1) for v in range(10)]
KEEP_LT = [(1 << (v - 1)) - 1 if v else 0 for v in range(10)]
POP = [i.bit_count() for i in range(256)]  # candidate count of a mask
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
    greater = [[] for _ in range(mc)]
    smaller = [[] for _ in range(mc)]
    indeg = [0] * mc
    for t in range(0, len(ineq), 4):
        a = ineq[t] * n + ineq[t + 1]
        b = ineq[t + 2] * n + ineq[t + 3]
        greater[a].append(b)
        smaller[b].append(a)
        indeg[b] += 1
    greater = [tuple(g) for g in greater]
    smaller = [tuple(s) for s in smaller]
    # Weighted-degree branching weights, learned from contradictions:
    # when a row/column/inequality wipes a cell out, its cells get heavier
    # and are branched on sooner (key = candidates^2 / weight).
    weight = [1 + len(greater[i]) + len(smaller[i]) for i in range(mc)]

    # Longest-chain bounds with givens folded in: lo[i] is 1 + the longest
    # chain of '<' ending at i (a given pushes its value along the chain),
    # hi[i] likewise from the other end. Domains start bound-consistent.
    lo = [1] * mc
    hi = [n] * mc
    for i, v in enumerate(grid):
        if v:
            lo[i] = hi[i] = v
    order = [i for i in range(mc) if not indeg[i]]
    for a in order:  # Kahn topological order; order grows while iterating
        la = lo[a] + 1
        for b in greater[a]:
            if lo[b] < la:
                lo[b] = la
            indeg[b] -= 1
            if not indeg[b]:
                order.append(b)
    for b in reversed(order):
        hb = hi[b] - 1
        for a in smaller[b]:
            if hi[a] > hb:
                hi[a] = hb
    dom = [((1 << (hi[i] - lo[i] + 1)) - 1) << (lo[i] - 1) for i in range(mc)]

    def propagate(dom, stack):
        # Queue codes are cell | flags<<6: flag 1 = became a singleton
        # (clear it from row/column), flag 2 = minimum rose (push the
        # cells that must be greater), flag 4 = maximum fell (push the
        # cells that must be smaller). A shrink that moves no extreme
        # and is not a singleton queues nothing. Returns a bitmask of
        # rows/columns whose cells shrank, or -1 on contradiction.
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
                for p in peers[i]:
                    pm = dom[p]
                    if pm & bit:
                        nm = pm ^ bit
                        if not nm:
                            for j in units[i // n] if p // n == i // n \
                                    else units[n + i % n]:
                                weight[j] += 1
                            return -1
                        dom[p] = nm
                        dirty |= cell_dirty[p]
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
                g = greater[i]
                if g:
                    keep = KEEP_GT[(m & -m).bit_length()]
                    for b in g:
                        bm = dom[b]
                        nm = bm & keep
                        if nm != bm:
                            if not nm:
                                weight[i] += 1
                                weight[b] += 1
                                return -1
                            dom[b] = nm
                            dirty |= cell_dirty[b]
                            append(b | (192 if not nm & (nm - 1) else 128))
            if f & 4:
                s = smaller[i]
                if s:
                    keep = KEEP_LT[m.bit_length()]
                    for a in s:
                        am = dom[a]
                        nm = am & keep
                        if nm != am:
                            if not nm:
                                weight[i] += 1
                                weight[a] += 1
                                return -1
                            dom[a] = nm
                            dirty |= cell_dirty[a]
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
                for i in unit:
                    inter = dom[i] & hs
                    if inter and inter != dom[i]:
                        if inter & (inter - 1):
                            for j in unit:
                                weight[j] += 1
                            return -1
                        old = dom[i]
                        dom[i] = inter
                        dirty |= cell_dirty[i]
                        f = 64  # singleton
                        if old.bit_length() > inter.bit_length():
                            f |= 256
                        if (old & -old) < inter:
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
        best = -1
        best_key = 1e18
        for i, m in enumerate(dom):
            c = POP[m]
            if c > 1:
                key = c * c / weight[i]
                if key < best_key:
                    best_key = key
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

    propagate(dom, [i | 448 for i, v in enumerate(grid) if v])
    return search(dom, (1 << (2 * n)) - 1)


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
        vals = [str(d.bit_length()) for d in dom]
        for r in range(n):
            out.append(" ".join(vals[r * n:(r + 1) * n]))
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
