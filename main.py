"""Minimum vertex cover sizes for a batch of graphs (N <= 40), exactly.

cover = N - alpha(G), alpha(G) the maximum independent set size.

Pipeline per graph:
  1. parse    -- each edge line "u v" is looked up whole in a table and sets
                 one bit of a 64x64 bit matrix held in a single int; the
                 matrix is symmetrised by OR-ing its transpose (6 delta swaps)
  2. relabel  -- vertices are renumbered by ascending degree with one more
                 transpose (cost independent of the edge count)
  3. kernel   -- vertices with at most one neighbour left join the
                 independent set (degree-0/1 rule) until none is left
  4. split    -- connected components are solved apart
  5. search   -- alpha of a component = maximum clique of its complement, by
                 branch and bound whose bound is a greedy colouring of the
                 complement; a colour class is a clique of G, grown as one
                 bitmask, and only classes able to beat the incumbent are
                 branched on.
"""
import os

BITS = [1 << i for i in range(64)]


# ---------------------------------------------------------------- parse ----
def _edge_table():
    """b"u v" -> (u, 1 << v) for every pair of vertex numbers below 40."""
    names = [str(i) for i in range(40)]
    keys = "\n".join([a + " " + b for a in names for b in names]).encode().split(b"\n")
    return dict(zip(keys, [(u, BITS[v]) for u in range(40) for v in range(40)]))


def _transpose_masks():
    """Delta-swap (shift, mask) pairs transposing a 64x64 matrix, row i at bits 64i.."""
    out = []
    for j in (32, 16, 8, 4, 2, 1):
        colpat = 0
        for c in range(64):
            if c & j:
                colpat |= BITS[c]
        rows = int.from_bytes(b"".join([b"\x01\0\0\0\0\0\0\0" if not i & j else bytes(8)
                                        for i in range(64)]), "little")
        out.append((63 * j, rows * colpat))
    return out


TMASKS = _transpose_masks()


def transpose(X):
    for d, m in TMASKS:
        t = ((X >> d) ^ X) & m
        X ^= t | (t << d)
    return X


def pack(rows):
    return int.from_bytes(b"".join([r.to_bytes(8, "little") for r in rows]), "little")


def unpack(X):
    return memoryview(X.to_bytes(512, "little")).cast("Q").tolist()


# --------------------------------------------------------------- search ----
def max_clique_complement(P, A, C):
    """alpha(G[P]) as the maximum clique of the complement within mask P.

    A[b] = G-neighbours of the vertex with bit b, C[b] = its complement
    neighbours.  A colour class of the complement is a clique of G, so it is
    grown with Q &= A[b].
    """
    best = 0

    def rec(r, P):
        nonlocal best
        kmin = best - r
        U = P
        c = 0
        # classes that cannot lift r past best are coloured but never branched on
        while c < kmin:
            if not U:
                return
            c += 1
            Q = U
            while (b := Q & -Q):
                U ^= b
                Q &= A[b]
        if not U:
            return
        classes = []
        while U:
            c += 1
            Q = U
            cls = 0
            while (b := Q & -Q):
                cls |= b
                Q &= A[b]
            U ^= cls
            classes.append(cls)
        for cls in reversed(classes):
            while cls:
                if r + c <= best:
                    return
                b = cls & -cls
                cls ^= b
                NP = P & C[b]
                if NP:
                    rec(r + 1, NP)
                elif r >= best:
                    best = r + 1
                P ^= b
            c -= 1

    rec(0, P)
    return best


def independence_number(n, adj):
    """alpha(G) for adjacency bitmasks adj (vertex i <-> bit i)."""
    P = (1 << n) - 1
    alpha = 0
    # kernel: a vertex of degree 0 or 1 is in some maximum independent set
    changed = True
    while changed:
        changed = False
        m = P
        while m:
            b = m & -m
            m ^= b
            a = adj[b.bit_length() - 1] & P
            if a & (a - 1) == 0:
                alpha += 1
                P &= ~(b | a)
                m &= P
                changed = True
    if not P:
        return alpha
    A = dict(zip(BITS, adj))
    C = {b: P ^ (a & P) ^ b for b, a in A.items()}
    # connected components
    while P:
        comp = P & -P
        frontier = comp
        while frontier:
            nb = 0
            while frontier:
                b = frontier & -frontier
                frontier ^= b
                nb |= A[b]
            frontier = nb & P & ~comp
            comp |= frontier
        P ^= comp
        alpha += max_clique_complement(comp, A, C)
    return alpha


# ----------------------------------------------------------------- main ----
def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        lines = fh.read().split(b"\n")
    get = _edge_table().__getitem__
    t = int(lines[0])
    pos = 1
    out = []
    for _ in range(t):
        n, m = map(int, lines[pos].split())
        pos += 1
        D = [0] * 64
        for u, bv in map(get, lines[pos:pos + m]):
            D[u] |= bv
        pos += m
        X = pack(D)
        R = unpack(X | transpose(X))
        # relabel by ascending degree: low labels are coloured first
        order = sorted(range(n), key=[a.bit_count() for a in R[:n]].__getitem__)
        T = unpack(transpose(pack([R[v] for v in order])))
        out.append(n - independence_number(n, [T[v] for v in order]))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(map(str, out)) + "\n")


main()
