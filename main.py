"""Minimum vertex cover sizes for a batch of undirected graphs (exact).

For every graph the answer is ``n - alpha`` where ``alpha`` is the size of
a largest independent set.  An independent set in the input graph is a
clique in its complement, so each hard piece is handed to a bitmask
branch-and-bound clique search whose bound comes from a greedy colouring
of the candidate set (Tomita-style, vertices packed into Python ints).

Before searching, the graph is shrunk with two safe kernel rules: an
isolated vertex always belongs to some maximum independent set, and so
does a leaf (its sole neighbour can always be swapped out for it), which
lets both the leaf and that neighbour be deleted.  Whatever survives the
kernel is split into connected components and solved piece by piece.
Sparse, irregular components are relabelled by increasing degree first,
because that ordering makes the colouring bound far tighter there;
dense or regular components keep their original labels.

Batch format: the first integer is the graph count; each graph is then
``n m`` followed by ``m`` endpoint pairs.  In grading the batch is read
from the single file under ``/input`` and answers go to the matching
``.out`` file under ``/output``; locally (no ``/input``) the batch is
read from standard input and answers written to standard output, one
integer per graph in input order.
"""

import os
import sys

_POW2 = tuple(1 << k for k in range(64))


def _induced_rows(adj, keep_mask):
    """Adjacency rows of the subgraph induced by ``keep_mask``, relabelled.

    Returns ``(size, rows)`` where row ``i`` is the neighbour bitmask of
    the ``i``-th kept vertex in the new labelling.
    """
    kept = []
    rest = keep_mask
    while rest:
        low = rest & -rest
        kept.append(low.bit_length() - 1)
        rest ^= low
    slot = [0] * keep_mask.bit_length()
    for index, vertex in enumerate(kept):
        slot[vertex] = index
    pow2 = _POW2
    rows = []
    for v in kept:
        nbrs = adj[v] & keep_mask
        row = 0
        while nbrs:
            low = nbrs & -nbrs
            row |= pow2[slot[low.bit_length() - 1]]
            nbrs ^= low
        rows.append(row)
    return len(kept), rows


def _greedy_clique(rows, full_mask, sequence):
    """Size of the clique built by scanning ``sequence`` greedily."""
    candidates = full_mask
    taken = 0
    pow2 = _POW2
    for v in sequence:
        if candidates & pow2[v]:
            taken += 1
            candidates &= rows[v]
            if not candidates:
                break
    return taken


def _component_alpha(size, adj, degrees=None):
    """Largest independent set size of one connected component."""
    if degrees is None:
        degrees = [row.bit_count() for row in adj]
    full_mask = (1 << size) - 1
    pow2 = _POW2

    if sum(degrees) <= 8 * size and min(degrees) <= 2:
        # Sparse and irregular: relabel by increasing degree so that, in
        # the complement, the colouring meets high-degree vertices early.
        relabelled = sorted(range(size), key=degrees.__getitem__)
        position = [0] * size
        for new_index, old_vertex in enumerate(relabelled):
            position[old_vertex] = new_index
        comp_rows = [0] * size
        for new_index, old_vertex in enumerate(relabelled):
            nbrs = adj[old_vertex]
            mapped = 0
            while nbrs:
                low = nbrs & -nbrs
                mapped |= pow2[position[low.bit_length() - 1]]
                nbrs ^= low
            comp_rows[new_index] = full_mask ^ pow2[new_index] ^ mapped
        scan = list(range(size))
    else:
        comp_rows = [full_mask ^ pow2[v] ^ adj[v] for v in range(size)]
        scan = sorted(range(size), key=degrees.__getitem__)

    # A greedy clique along the scan order seeds the lower bound that
    # the branch-and-bound search then has to beat.
    best = _greedy_clique(comp_rows, full_mask, scan)

    rows = comp_rows

    def branch(depth, candidates):
        nonlocal best
        # Colour the candidates in the complement graph.  The vertex at
        # position i of `order` can extend the current clique by at most
        # `bound[i]` vertices, which is what makes pruning possible.
        order = []
        bound = []
        push_vertex = order.append
        push_bound = bound.append
        uncoloured = candidates
        colour = 0
        while uncoloured:
            colour += 1
            available = uncoloured
            while available:
                low = available & -available
                vertex = low.bit_length() - 1
                push_vertex(vertex)
                push_bound(colour)
                uncoloured ^= low
                available &= ~(rows[vertex] | low)
        remaining = candidates
        for index in range(len(order) - 1, -1, -1):
            if depth + bound[index] <= best:
                return
            vertex = order[index]
            narrowed = remaining & rows[vertex]
            if narrowed:
                branch(depth + 1, narrowed)
            elif depth + 1 > best:
                best = depth + 1
            remaining ^= pow2[vertex]

    branch(0, full_mask)
    return best


def _kernelise(size, adj):
    """Apply the isolated-vertex and leaf rules until neither fires.

    Returns ``(banked, alive_mask)``: ``banked`` independent-set vertices
    are already accounted for, and ``alive_mask`` marks the vertices of
    the residual graph that still has to be searched.
    """
    alive = (1 << size) - 1
    banked = 0
    shrank = True
    while shrank and alive:
        shrank = False
        rest = alive
        while rest:
            low = rest & -rest
            vertex = low.bit_length() - 1
            rest ^= low
            neighbours = adj[vertex] & alive
            degree = neighbours.bit_count()
            if degree == 0:
                banked += 1
                alive ^= low
                shrank = True
            elif degree == 1:
                # Some maximum independent set contains this leaf, so
                # bank it and delete both it and its only neighbour.
                banked += 1
                alive &= ~(low | neighbours)
                shrank = True
                break
    return banked, alive


def _alpha(size, adj):
    """Largest independent set size of the graph ``(size, adj)``."""
    if size == 0:
        return 0
    degrees = [row.bit_count() for row in adj]
    if min(degrees) >= 2:
        # No isolated vertex and no leaf: the kernel cannot shrink
        # anything, so go straight to the component split.
        total, alive = 0, (1 << size) - 1
    else:
        total, alive = _kernelise(size, adj)
        degrees = None
    while alive:
        # Peel off one connected component of the residual graph by
        # expanding a frontier mask until it stops growing, then solve
        # that component on its own.
        frontier = alive & -alive
        component = frontier
        while frontier:
            reached = 0
            scan = frontier
            while scan:
                low = scan & -scan
                scan ^= low
                reached |= adj[low.bit_length() - 1]
            frontier = reached & alive & ~component
            component |= frontier
        alive &= ~component
        if component == (1 << size) - 1:
            # Nothing was kernelised away and the graph is connected:
            # search the original labelling directly, no relabel pass.
            total += _component_alpha(size, adj, degrees)
        else:
            comp_size, comp_rows = _induced_rows(adj, component)
            total += _component_alpha(comp_size, comp_rows)
    return total


def solve_batch(data):
    """Answer text for one batch: one cover size per line."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    graph_count = numbers[0]
    cursor = 1
    answers = []
    pow2 = _POW2
    for _ in range(graph_count):
        vertex_count = numbers[cursor]
        edge_count = numbers[cursor + 1]
        cursor += 2
        adj = [0] * vertex_count
        forced = 0
        for _ in range(edge_count):
            left = numbers[cursor]
            right = numbers[cursor + 1]
            cursor += 2
            if left == right:
                # A loop can only be covered by its own endpoint.
                forced |= pow2[left]
            else:
                adj[left] |= pow2[right]
                adj[right] |= pow2[left]
        if forced:
            rest_size, rest_rows = _induced_rows(
                adj, ((1 << vertex_count) - 1) & ~forced
            )
            cover = forced.bit_count() + rest_size - _alpha(rest_size, rest_rows)
        else:
            cover = vertex_count - _alpha(vertex_count, adj)
        answers.append(str(cover))
    return "\n".join(answers) + "\n"


def main():
    if os.path.isdir("/input"):
        entry = sorted(os.listdir("/input"))[0]
        with open(os.path.join("/input", entry), "rb") as handle:
            payload = handle.read()
        rendered = solve_batch(payload)
        os.makedirs("/output", exist_ok=True)
        stem = entry[:-3] if entry.endswith(".in") else entry
        with open(os.path.join("/output", stem + ".out"), "w") as handle:
            handle.write(rendered)
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
