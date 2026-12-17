# Futoshiki Blitz solver (v1):
# - Packed state list [dom | row_fixed | col_fixed] for single-slice copy + zero-copy last branch
# - Split singleton / inequality-bound work queues with O(1) END_BITS bound-change filter
# - Dirty-unit bitwise hidden-single & coverage-contradiction scan with unrolled N=7/8 unpacking
# - Dedicated zero-inequality fast path for pure Latin-square puzzles
# - Zero heavy stdlib imports (os, sys only) for minimal cold-start CPU overhead
import os
import sys

PC = tuple(i.bit_count() for i in range(256))
TRIM_LT = tuple(((1 << (i.bit_length() - 1)) - 1) if i else 0 for i in range(256))
TRIM_GT = tuple((255 ^ ((i & -i) | ((i & -i) - 1))) if i else 0 for i in range(256))
END_BITS = tuple(((i & -i) | (1 << (i.bit_length() - 1))) if i else 0 for i in range(256))
BITS = tuple(tuple(1 << b for b in range(8) if i & (1 << b)) for i in range(256))
LSB_IDX = tuple((i & -i).bit_length() - 1 if i else 0 for i in range(256))
BIT_STR = {1 << b: str(b + 1) for b in range(8)}

_GEOM_CACHE = {}


def _get_geom(n):
    g = _GEOM_CACHE.get(n)
    if g is not None:
        return g
    nn = n * n
    row_slices = tuple((r * n, r * n + n) for r in range(n))
    peers = tuple(
        tuple(
            [r * n + cc for cc in range(n) if cc != c]
            + [rr * n + c for rr in range(n) if rr != r]
        )
        for r in range(n)
        for c in range(n)
    )
    row_of = tuple(i // n for i in range(nn))
    col_of = tuple(i % n for i in range(nn))
    row_bit = tuple(1 << (i // n) for i in range(nn))
    col_bit = tuple(1 << (i % n) for i in range(nn))
    g = (nn, (1 << n) - 1, row_slices, peers, row_of, col_of, row_bit, col_bit)
    _GEOM_CACHE[n] = g
    return g


def solve_puzzle(n, vals, ineqs):
    nn, full, row_slices, peers, row_of, col_of, row_bit, col_bit = _get_geom(n)
    rf_off = nn
    cf_off = nn + n
    dom = [full] * nn + [0] * (2 * n)

    tl = TRIM_LT
    tg = TRIM_GT
    eb = END_BITS
    pc = PC
    bits_tbl = BITS
    lsb = LSB_IDX

    if ineqs:
        lt = [None] * nn
        gt = [None] * nn
        has_iq = [False] * nn
        for r1, c1, r2, c2 in ineqs:
            a = r1 * n + c1
            b = r2 * n + c2
            la = lt[a]
            if la is None:
                lt[a] = [b]
            else:
                la.append(b)
            gb = gt[b]
            if gb is None:
                gt[b] = [a]
            else:
                gb.append(a)
            has_iq[a] = True
            has_iq[b] = True

        def prop(d, sq, iq, dr, dc):
            s_pop = sq.pop
            s_app = sq.append
            i_pop = iq.pop
            i_app = iq.append
            while True:
                while sq or iq:
                    while sq:
                        u = s_pop()
                        m = d[u]
                        if not m:
                            return False
                        d[rf_off + row_of[u]] |= m
                        d[cf_off + col_of[u]] |= m
                        nm_m = ~m
                        for p in peers[u]:
                            pm = d[p]
                            if pm & m:
                                nm = pm & nm_m
                                if not nm:
                                    return False
                                d[p] = nm
                                dr |= row_bit[p]
                                dc |= col_bit[p]
                                if not (nm & (nm - 1)):
                                    s_app(p)
                                elif has_iq[p] and (m & eb[pm]):
                                    i_app(p)
                        lu = lt[u]
                        if lu is not None:
                            x = tg[m]
                            for b in lu:
                                bm = d[b]
                                nm = bm & x
                                if nm != bm:
                                    if not nm:
                                        return False
                                    d[b] = nm
                                    dr |= row_bit[b]
                                    dc |= col_bit[b]
                                    if not (nm & (nm - 1)):
                                        s_app(b)
                                    else:
                                        i_app(b)
                        gu = gt[u]
                        if gu is not None:
                            x = tl[m]
                            for a in gu:
                                am = d[a]
                                nm = am & x
                                if nm != am:
                                    if not nm:
                                        return False
                                    d[a] = nm
                                    dr |= row_bit[a]
                                    dc |= col_bit[a]
                                    if not (nm & (nm - 1)):
                                        s_app(a)
                                    else:
                                        i_app(a)
                    while iq:
                        u = i_pop()
                        m = d[u]
                        if not (m & (m - 1)):
                            continue
                        lu = lt[u]
                        if lu is not None:
                            x = tg[m]
                            for b in lu:
                                bm = d[b]
                                nm = bm & x
                                if nm != bm:
                                    if not nm:
                                        return False
                                    d[b] = nm
                                    dr |= row_bit[b]
                                    dc |= col_bit[b]
                                    if not (nm & (nm - 1)):
                                        s_app(b)
                                    else:
                                        i_app(b)
                        gu = gt[u]
                        if gu is not None:
                            x = tl[m]
                            for a in gu:
                                am = d[a]
                                nm = am & x
                                if nm != am:
                                    if not nm:
                                        return False
                                    d[a] = nm
                                    dr |= row_bit[a]
                                    dc |= col_bit[a]
                                    if not (nm & (nm - 1)):
                                        s_app(a)
                                    else:
                                        i_app(a)

                while dr:
                    rb = dr & -dr
                    dr ^= rb
                    r = lsb[rb]
                    fixed = d[rf_off + r]
                    if fixed == full:
                        continue
                    s0, s1 = row_slices[r]
                    if n == 8:
                        a0, a1, a2, a3, a4, a5, a6, a7 = d[s0:s1]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        t6 = (o5 & a6) | t5
                        o6 = o5 | a6
                        twice = (o6 & a7) | t6
                        once = o6 | a7
                    elif n == 7:
                        a0, a1, a2, a3, a4, a5, a6 = d[s0:s1]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        twice = (o5 & a6) | t5
                        once = o5 | a6
                    else:
                        once = 0
                        twice = 0
                        for m in d[s0:s1]:
                            twice |= once & m
                            once |= m
                    if once != full:
                        return False
                    hs = (once & ~twice) & ~fixed
                    if hs:
                        for idx in range(s0, s1):
                            hit = d[idx] & hs
                            if hit:
                                if hit & (hit - 1):
                                    return False
                                d[idx] = hit
                                s_app(idx)
                                dc |= col_bit[idx]
                                hs ^= hit
                                if not hs:
                                    break
                if sq or iq:
                    continue

                while dc:
                    cb = dc & -dc
                    dc ^= cb
                    c = lsb[cb]
                    fixed = d[cf_off + c]
                    if fixed == full:
                        continue
                    if n == 8:
                        a0, a1, a2, a3, a4, a5, a6, a7 = d[c:nn:8]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        t6 = (o5 & a6) | t5
                        o6 = o5 | a6
                        twice = (o6 & a7) | t6
                        once = o6 | a7
                    elif n == 7:
                        a0, a1, a2, a3, a4, a5, a6 = d[c:nn:7]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        twice = (o5 & a6) | t5
                        once = o5 | a6
                    else:
                        once = 0
                        twice = 0
                        for m in d[c:nn:n]:
                            twice |= once & m
                            once |= m
                    if once != full:
                        return False
                    hs = (once & ~twice) & ~fixed
                    if hs:
                        for idx in range(c, nn, n):
                            hit = d[idx] & hs
                            if hit:
                                if hit & (hit - 1):
                                    return False
                                d[idx] = hit
                                s_app(idx)
                                dr |= row_bit[idx]
                                hs ^= hit
                                if not hs:
                                    break
                if not sq and not iq:
                    return True

        sq = []
        iq = []
        for i, v in enumerate(vals):
            if v:
                dom[i] = 1 << (v - 1)
                sq.append(i)
            elif has_iq[i]:
                iq.append(i)
        prop(dom, sq, iq, full, full)

        def dfs(d):
            bi = -1
            bc = 9
            for r in range(n):
                if d[rf_off + r] == full:
                    continue
                s0, s1 = row_slices[r]
                for i in range(s0, s1):
                    c = pc[d[i]]
                    if c > 1 and c < bc:
                        bc = c
                        bi = i
                        if c == 2:
                            break
                if bc == 2:
                    break
            if bi == -1:
                return d
            rb = row_bit[bi]
            cb = col_bit[bi]
            cand = bits_tbl[d[bi]]
            last = len(cand) - 1
            for k in range(last):
                nd = d[:]
                nd[bi] = cand[k]
                if prop(nd, [bi], [], rb, cb):
                    res = dfs(nd)
                    if res is not None:
                        return res
            # Zero-copy last branch (mutates d directly)
            d[bi] = cand[last]
            if prop(d, [bi], [], rb, cb):
                return dfs(d)
            return None

        sol = dfs(dom)
    else:
        def prop0(d, sq, dr, dc):
            s_pop = sq.pop
            s_app = sq.append
            while True:
                while sq:
                    u = s_pop()
                    m = d[u]
                    if not m:
                        return False
                    d[rf_off + row_of[u]] |= m
                    d[cf_off + col_of[u]] |= m
                    nm_m = ~m
                    for p in peers[u]:
                        pm = d[p]
                        if pm & m:
                            nm = pm & nm_m
                            if not nm:
                                return False
                            d[p] = nm
                            dr |= row_bit[p]
                            dc |= col_bit[p]
                            if not (nm & (nm - 1)):
                                s_app(p)
                while dr:
                    rb = dr & -dr
                    dr ^= rb
                    r = lsb[rb]
                    fixed = d[rf_off + r]
                    if fixed == full:
                        continue
                    s0, s1 = row_slices[r]
                    if n == 8:
                        a0, a1, a2, a3, a4, a5, a6, a7 = d[s0:s1]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        t6 = (o5 & a6) | t5
                        o6 = o5 | a6
                        twice = (o6 & a7) | t6
                        once = o6 | a7
                    elif n == 7:
                        a0, a1, a2, a3, a4, a5, a6 = d[s0:s1]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        twice = (o5 & a6) | t5
                        once = o5 | a6
                    else:
                        once = 0
                        twice = 0
                        for m in d[s0:s1]:
                            twice |= once & m
                            once |= m
                    if once != full:
                        return False
                    hs = (once & ~twice) & ~fixed
                    if hs:
                        for idx in range(s0, s1):
                            hit = d[idx] & hs
                            if hit:
                                if hit & (hit - 1):
                                    return False
                                d[idx] = hit
                                s_app(idx)
                                dc |= col_bit[idx]
                                hs ^= hit
                                if not hs:
                                    break
                if sq:
                    continue
                while dc:
                    cb = dc & -dc
                    dc ^= cb
                    c = lsb[cb]
                    fixed = d[cf_off + c]
                    if fixed == full:
                        continue
                    if n == 8:
                        a0, a1, a2, a3, a4, a5, a6, a7 = d[c:nn:8]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        t6 = (o5 & a6) | t5
                        o6 = o5 | a6
                        twice = (o6 & a7) | t6
                        once = o6 | a7
                    elif n == 7:
                        a0, a1, a2, a3, a4, a5, a6 = d[c:nn:7]
                        o1 = a0 | a1
                        t1 = a0 & a1
                        t2 = (o1 & a2) | t1
                        o2 = o1 | a2
                        t3 = (o2 & a3) | t2
                        o3 = o2 | a3
                        t4 = (o3 & a4) | t3
                        o4 = o3 | a4
                        t5 = (o4 & a5) | t4
                        o5 = o4 | a5
                        twice = (o5 & a6) | t5
                        once = o5 | a6
                    else:
                        once = 0
                        twice = 0
                        for m in d[c:nn:n]:
                            twice |= once & m
                            once |= m
                    if once != full:
                        return False
                    hs = (once & ~twice) & ~fixed
                    if hs:
                        for idx in range(c, nn, n):
                            hit = d[idx] & hs
                            if hit:
                                if hit & (hit - 1):
                                    return False
                                d[idx] = hit
                                s_app(idx)
                                dr |= row_bit[idx]
                                hs ^= hit
                                if not hs:
                                    break
                if not sq:
                    return True

        sq = []
        for i, v in enumerate(vals):
            if v:
                dom[i] = 1 << (v - 1)
                sq.append(i)
        prop0(dom, sq, full, full)

        def dfs0(d):
            bi = -1
            bc = 9
            for r in range(n):
                if d[rf_off + r] == full:
                    continue
                s0, s1 = row_slices[r]
                for i in range(s0, s1):
                    c = pc[d[i]]
                    if c > 1 and c < bc:
                        bc = c
                        bi = i
                        if c == 2:
                            break
                if bc == 2:
                    break
            if bi == -1:
                return d
            rb = row_bit[bi]
            cb = col_bit[bi]
            cand = bits_tbl[d[bi]]
            last = len(cand) - 1
            for k in range(last):
                nd = d[:]
                nd[bi] = cand[k]
                if prop0(nd, [bi], rb, cb):
                    res = dfs0(nd)
                    if res is not None:
                        return res
            d[bi] = cand[last]
            if prop0(d, [bi], rb, cb):
                return dfs0(d)
            return None

        sol = dfs0(dom)

    bstr = BIT_STR
    return "\n".join(
        " ".join(bstr[sol[r * n + c]] for c in range(n)) for r in range(n)
    )


def solve_text(text):
    toks = text.split()
    if not toks:
        return ""
    it = iter(map(int, toks))
    t = next(it)
    out = []
    for _ in range(t):
        n = next(it)
        k = next(it)
        vals = [next(it) for _ in range(n * n)]
        ineqs = [(next(it), next(it), next(it), next(it)) for _ in range(k)]
        out.append(solve_puzzle(n, vals, ineqs))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if os.path.isdir(in_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        if names:
            os.makedirs(out_dir, exist_ok=True)
            for name in sorted(names):
                with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
                    res = solve_text(fh.read())
                out_path = os.path.join(out_dir, name[:-3] + ".out")
                with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
                    fh.write(res)
            return
    data = sys.stdin.read()
    if data.strip():
        sys.stdout.write(solve_text(data))


if __name__ == "__main__":
    main()
