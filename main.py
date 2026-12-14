"""Minimum vertex cover sizes for a batch of graphs (N <= 40).

Answer = N - (maximum independent set). The MIS is found by an exact
bitmask search: degree-0/1 vertices are taken greedily, connected
components are solved apart, and otherwise a vertex of most neighbours
is either dropped or taken (dropping its neighbours). Results are memoised
per vertex mask.
"""
import os
import sys


def solve_graph(n, adj):
    memo = {}

    def mis(mask):
        # reduce: take every vertex with at most one neighbour left
        taken = 0
        while True:
            m = mask
            best_v = -1
            best_d = -1
            changed = False
            while m:
                b = m & -m
                m ^= b
                v = b.bit_length() - 1
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    taken += 1
                    mask &= ~(b | adj[v])
                    m &= mask
                    changed = True
                elif d > best_d:
                    best_d = d
                    best_v = v
            if not changed:
                break
        if not mask:
            return taken
        r = memo.get(mask)
        if r is not None:
            return taken + r
        # component split
        low = mask & -mask
        comp = low
        frontier = low
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nb |= adj[b.bit_length() - 1]
            nb &= mask & ~comp
            comp |= nb
            frontier = nb
        if comp != mask:
            r = mis(comp) + mis(mask & ~comp)
        else:
            v = best_v
            a = mis(mask & ~(1 << v))
            c = 1 + mis(mask & ~((1 << v) | adj[v]))
            r = a if a > c else c
        memo[mask] = r
        return taken + r

    return n - mis((1 << n) - 1)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for f in os.listdir(in_dir):
        if f.endswith(".in"):
            name = f
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    t = int(data[0])
    pos = 1
    out = []
    for _ in range(t):
        n = int(data[pos])
        m = int(data[pos + 1])
        pos += 2
        adj = [0] * n
        for i in range(pos, pos + 2 * m, 2):
            u = int(data[i])
            v = int(data[i + 1])
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        pos += 2 * m
        out.append(str(solve_graph(n, adj)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
