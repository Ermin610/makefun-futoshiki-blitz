# Futoshiki Blitz baseline solver (v0): bitmask domains + queue propagation + MRV backtracking.
import os
import sys

PC = tuple(bin(i).count("1") for i in range(256))
TRIM_LT = tuple(((1 << (i.bit_length() - 1)) - 1) if i else 0 for i in range(256))
TRIM_GT = tuple((255 ^ ((i & -i) | ((i & -i) - 1))) if i else 0 for i in range(256))
BITS = tuple(tuple(1 << b for b in range(8) if i & (1 << b)) for i in range(256))
BIT_STR = {1 << b: str(b + 1) for b in range(8)}


def solve_puzzle(n, grid_vals, ineqs):
    nn = n * n
    full = (1 << n) - 1
    dom = [full] * nn

    less_to = [[] for _ in range(nn)]
    greater_to = [[] for _ in range(nn)]
    for r1, c1, r2, c2 in ineqs:
        a = r1 * n + c1
        b = r2 * n + c2
        less_to[a].append(b)
        greater_to[b].append(a)

    peers = []
    for r in range(n):
        row_base = r * n
        for c in range(n):
            idx = row_base + c
            p = [row_base + cc for cc in range(n) if cc != c]
            p.extend(rr * n + c for rr in range(n) if rr != r)
            peers.append(tuple(p))

    lt_t = tuple(tuple(x) for x in less_to)
    gt_t = tuple(tuple(x) for x in greater_to)
    trim_lt = TRIM_LT
    trim_gt = TRIM_GT
    pc = PC
    bits_tbl = BITS

    def propagate(d, queue):
        q_pop = queue.pop
        q_app = queue.append
        while queue:
            u = q_pop()
            m = d[u]
            if not m:
                return False
            if (m & (m - 1)) == 0:
                not_m = ~m
                for p in peers[u]:
                    pm = d[p]
                    if pm & m:
                        nm = pm & not_m
                        if not nm:
                            return False
                        d[p] = nm
                        q_app(p)
            t_gt = trim_gt[m]
            for b in lt_t[u]:
                bm = d[b]
                nm = bm & t_gt
                if nm != bm:
                    if not nm:
                        return False
                    d[b] = nm
                    q_app(b)
            t_lt = trim_lt[m]
            for a in gt_t[u]:
                am = d[a]
                nm = am & t_lt
                if nm != am:
                    if not nm:
                        return False
                    d[a] = nm
                    q_app(a)
        return True

    init_q = []
    for idx, v in enumerate(grid_vals):
        if v:
            dom[idx] = 1 << (v - 1)
            init_q.append(idx)
    for r1, c1, r2, c2 in ineqs:
        init_q.append(r1 * n + c1)
        init_q.append(r2 * n + c2)

    propagate(dom, init_q)

    def search(d):
        best_idx = -1
        best_cnt = 9
        for i in range(nn):
            c = pc[d[i]]
            if c > 1:
                if c < best_cnt:
                    best_cnt = c
                    best_idx = i
                    if c == 2:
                        break
        if best_idx == -1:
            return d
        m = d[best_idx]
        for bit in bits_tbl[m]:
            nd = d[:]
            nd[best_idx] = bit
            if propagate(nd, [best_idx]):
                res = search(nd)
                if res is not None:
                    return res
        return None

    sol = search(dom)
    out_lines = []
    for r in range(n):
        base = r * n
        out_lines.append(" ".join(BIT_STR[sol[base + c]] for c in range(n)))
    return "\n".join(out_lines)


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
