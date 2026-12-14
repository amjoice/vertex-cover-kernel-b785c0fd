"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Method: minimum vertex cover = N - maximum independent set, and a maximum
independent set is a maximum clique in the complement graph.  Each connected
component is solved with a bitmask branch-and-bound maximum-clique search
(greedy colouring bound, vertices as bits of a Python int).  Sparse,
irregular components are first relabelled by increasing degree, which makes
the colouring bound much tighter there; dense or regular components keep
their labels, where relabelling would only add overhead.

Input:  /input/<id>.in  (the only file in /input), or standard input when
        there is no /input directory (local sample check).
Output: /output/<id>.out, or standard output in the local case.
One integer per graph, in input order.
"""

import os
import sys

BIT = [1 << i for i in range(64)]


def alpha_mcs(n, adj):
    """Size of a maximum independent set of the graph (n, adj bitmasks)."""
    degs = [a.bit_count() for a in adj]
    full = (1 << n) - 1
    if sum(degs) <= 8 * n and min(degs) <= 2:
        # Relabel by increasing degree: in the complement the colouring
        # then picks high-degree vertices first.
        order = sorted(range(n), key=degs.__getitem__)
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        cadj = [0] * n
        for i, v in enumerate(order):
            m = adj[v]
            row = 0
            while m:
                lsb = m & -m
                row |= BIT[pos[lsb.bit_length() - 1]]
                m ^= lsb
            cadj[i] = full ^ BIT[i] ^ row
        greedy_order = range(n)
    else:
        cadj = [full ^ BIT[v] ^ adj[v] for v in range(n)]
        greedy_order = sorted(range(n), key=degs.__getitem__)

    # Greedy clique in the complement: initial lower bound.
    cand = full
    best = 0
    for v in greedy_order:
        if (cand >> v) & 1:
            best += 1
            cand &= cadj[v]
            if not cand:
                break

    def expand(r, p):
        nonlocal best
        # Greedy colouring of p in the complement graph: verts[i] can
        # extend the current clique by at most cols[i] vertices.
        verts = []
        cols = []
        uncolored = p
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                cols.append(color)
                uncolored ^= lsb
                avail &= ~(cadj[v] | lsb)
        for i in range(len(verts) - 1, -1, -1):
            if r + cols[i] <= best:
                return
            v = verts[i]
            newp = p & cadj[v]
            if newp:
                expand(r + 1, newp)
            elif r + 1 > best:
                best = r + 1
            p ^= BIT[v]

    expand(0, full)
    return best


def alpha(n, adj):
    """Maximum independent set size, summed over connected components."""
    alive = (1 << n) - 1
    total = 0
    while alive:
        lsb = alive & -alive
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            m = frontier
            while m:
                b = m & -m
                m ^= b
                nb |= adj[b.bit_length() - 1]
            frontier = nb & alive & ~comp
            comp |= frontier
        alive &= ~comp
        s = comp.bit_count()
        if s == 1:
            total += 1
        elif s == n:
            total += alpha_mcs(n, adj)
        else:
            verts = []
            m = comp
            while m:
                b = m & -m
                verts.append(b.bit_length() - 1)
                m ^= b
            pos = {v: i for i, v in enumerate(verts)}
            sub = [0] * s
            for i, v in enumerate(verts):
                mm = adj[v] & comp
                row = 0
                while mm:
                    b = mm & -mm
                    row |= BIT[pos[b.bit_length() - 1]]
                    mm ^= b
                sub[i] = row
            total += alpha_mcs(s, sub)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    i = 1
    out = []
    bit = BIT
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        out.append(str(n - alpha(n, adj)))
    return "\n".join(out) + "\n"


def main():
    if os.path.isdir("/input"):
        name = os.listdir("/input")[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as f:
            f.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
