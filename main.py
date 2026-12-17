import os
import sys

_tables = {}


def _tables_for(n):
    t = _tables.get(n)
    if t is None:
        m = n * n
        peers = []
        unitmask = []
        for i in range(m):
            r, c = divmod(i, n)
            peers.append(tuple(
                [r * n + j for j in range(n) if j != c]
                + [j * n + c for j in range(n) if j != r]))
            unitmask.append((1 << r) | (1 << (n + c)))
        units = tuple(
            [tuple(r * n + j for j in range(n)) for r in range(n)]
            + [tuple(j * n + c for j in range(n)) for c in range(n)])
        t = (tuple(peers), units, tuple(unitmask), (1 << n) - 1)
        _tables[n] = t
    return t


def solve(n, givens, ineq):
    peers, units, unitmask, full = _tables_for(n)
    m = n * n
    gt = [[] for _ in range(m)]  # gt[i]: cells that must be greater than i
    lt = [[] for _ in range(m)]  # lt[i]: cells that must be smaller than i
    for a, b in ineq:
        gt[a].append(b)
        lt[b].append(a)
    deg = [len(gt[i]) + len(lt[i]) for i in range(m)]
    maxdeg = max(deg)
    gt = [x or None for x in gt]
    lt = [x or None for x in lt]
    dom0 = [full] * m
    stack0 = []
    dirty0 = 0
    seen = bytearray(m)
    for i, v in enumerate(givens):
        if v:
            dom0[i] = 1 << (v - 1)
            stack0.append(i)
            seen[i] = 1
            dirty0 |= unitmask[i]
    for a, b in ineq:
        if not seen[a]:
            seen[a] = 1
            stack0.append(a)
        if not seen[b]:
            seen[b] = 1
            stack0.append(b)

    def propagate(dom, ann, stack, dirty):
        # ann: announced state per cell (singleton / min / max already pushed),
        # so each deduction is pushed once even if a cell shrinks repeatedly.
        single, amin, amax = ann
        inq = bytearray(m)
        for i in stack:
            inq[i] = 1
        push = stack.append
        pop = stack.pop
        while True:
            while stack:
                i = pop()
                inq[i] = 0
                d = dom[i]
                if d & (d - 1) == 0 and not single[i]:
                    single[i] = 1
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            pd &= ~d
                            if not pd:
                                return False
                            dom[p] = pd
                            dirty |= unitmask[p]
                            if not inq[p]:
                                inq[p] = 1
                                push(p)
                g = gt[i]
                if g:
                    mn = (d & -d).bit_length()
                    if mn != amin[i]:
                        amin[i] = mn
                        keep = full & ~((1 << mn) - 1)
                        for j in g:
                            jd = dom[j]
                            nd = jd & keep
                            if nd != jd:
                                if not nd:
                                    return False
                                dom[j] = nd
                                dirty |= unitmask[j]
                                if not inq[j]:
                                    inq[j] = 1
                                    push(j)
                s = lt[i]
                if s:
                    mx = d.bit_length()
                    if mx != amax[i]:
                        amax[i] = mx
                        keep = (1 << (mx - 1)) - 1
                        for j in s:
                            jd = dom[j]
                            nd = jd & keep
                            if nd != jd:
                                if not nd:
                                    return False
                                dom[j] = nd
                                dirty |= unitmask[j]
                                if not inq[j]:
                                    inq[j] = 1
                                    push(j)
            if not dirty:
                return True
            # Hidden singles, only in rows/columns touched since last scan:
            # a value with exactly one home in the unit is forced there.
            todo = dirty
            dirty = 0
            while todo:
                bit = todo & -todo
                todo ^= bit
                unit = units[bit.bit_length() - 1]
                once = twice = singles = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        singles |= d
                if once != full:
                    return False
                hid = once & ~twice & ~singles
                while hid:
                    b = hid & -hid
                    hid ^= b
                    for i in unit:
                        if dom[i] & b:
                            if dom[i] != b:
                                dom[i] = b
                                dirty |= unitmask[i]
                                if not inq[i]:
                                    inq[i] = 1
                                    push(i)
                            break

    def search(dom, ann, stack, dirty, depth=0, ready=False):
        if not ready and not propagate(dom, ann, stack, dirty):
            return None
        # MRV branch cell, inequality degree breaks ties.
        best = -1
        bestc = n + 1
        bestdeg = -1
        for i, d in enumerate(dom):
            c = d.bit_count()
            if c > 1 and (c < bestc or (c == bestc and deg[i] > bestdeg)):
                bestc = c
                best = i
                bestdeg = deg[i]
                if c == 2 and bestdeg == maxdeg:
                    break
        if best < 0:
            return dom
        d = dom[best]
        bits = []
        while d:
            b = d & -d
            d ^= b
            bits.append(b)
        if depth < 2:
            # Impact ordering near the root: try each value, keep the
            # propagated child, and search the most constrained first.
            scored = []
            for bit in bits:
                nd = dom[:]
                nd[best] = bit
                nann = [bytearray(ann[0]), bytearray(ann[1]), bytearray(ann[2])]
                if propagate(nd, nann, [best], 0):
                    scored.append((sum(map(int.bit_count, nd)), nd, nann))
            scored.sort(key=lambda t: t[0])
            for _, nd, nann in scored:
                r = search(nd, nann, [], 0, depth + 1, True)
                if r is not None:
                    return r
            return None
        for bit in bits:
            nd = dom[:]
            nd[best] = bit
            r = search(nd, [bytearray(ann[0]), bytearray(ann[1]),
                            bytearray(ann[2])], [best], 0, depth + 1)
            if r is not None:
                return r
        return None

    sol = search(dom0, [bytearray(m), bytearray(m), bytearray(m)],
                 stack0, dirty0)
    return [d.bit_length() for d in sol]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for f in os.listdir(in_dir):
            if f.endswith(".in"):
                name = f
                break
    except OSError:
        pass
    if name is None:
        data = sys.stdin.buffer.read()
        out = sys.stdout.buffer
    else:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out = None
    nums = list(map(int, data.split()))
    pos = 1
    buf = bytearray()
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, givens, ineq)
        for r in range(n):
            row = sol[r * n:(r + 1) * n]
            buf += b" ".join(bytes((48 + v,)) for v in row)
            buf += b"\n"
    if out is not None:
        out.write(buf)
    else:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(buf)


main()
