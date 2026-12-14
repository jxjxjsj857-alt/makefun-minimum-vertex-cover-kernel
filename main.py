"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Minimum vertex cover = N - (maximum independent set).  The solver first
applies a leaf/isolate kernel (a degree-0 vertex, and a degree-1 vertex
together with its neighbour, can always be settled greedily for a maximum
independent set), splits what remains into connected components, and solves
each component exactly with a Tomita-style branch and bound for maximum
clique on the complement graph: candidates are greedily coloured (a colour
class is a clique of the original graph, so it contributes at most one
vertex to an independent set), which gives the pruning bound.  All sets are
Python integer bitmasks.  Sparse components with a wide degree spread are
relabelled by ascending degree first, which makes the greedy colouring
bound much tighter there.

Reads the single batch file in $MAKEFUN_INPUT_DIR (default /input) and
writes one answer per line to the matching file in $MAKEFUN_OUTPUT_DIR
(default /output).
"""
import os

BIT = [1 << i for i in range(64)]


def mis_branch(adj, mask, deg):
    """Size of a maximum independent set of the subgraph induced by mask."""
    comp = [0] * len(adj)
    verts = []
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts.append(v)
        comp[v] = mask & ~adj[v] & ~lsb
    # Greedy independent set, lowest degree first: the initial lower bound.
    blocked = 0
    best = 0
    for v in sorted(verts, key=deg.__getitem__):
        if not (blocked >> v) & 1:
            best += 1
            blocked |= adj[v] | BIT[v]
    box = [best]

    def expand(rsize, pmask):
        # Greedy colouring of the complement graph: order[] with colour
        # numbers colors[] (non-decreasing).  rsize + colors[i] bounds any
        # independent set extending the current one through order[:i+1].
        order = []
        colors = []
        uncolored = pmask
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored ^= lsb
                avail &= ~(comp[v] | lsb)
        p = pmask
        bb = box[0]
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= bb:
                return
            v = order[i]
            newmask = p & comp[v]
            if newmask:
                expand(rsize + 1, newmask)
                bb = box[0]
            elif rsize + 1 > bb:
                bb = rsize + 1
                box[0] = bb
            p ^= BIT[v]

    expand(0, mask)
    return box[0]


def relabel_mis(adj, mask, deg, n):
    """mis_branch after relabelling the component by ascending degree."""
    verts = []
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts.append(v)
    verts.sort(key=deg.__getitem__)
    pos = [0] * n
    for i, v in enumerate(verts):
        pos[v] = i
    k = len(verts)
    adj2 = [0] * k
    for i, v in enumerate(verts):
        mm = adj[v] & mask
        nm = 0
        while mm:
            lsb = mm & -mm
            u = lsb.bit_length() - 1
            mm ^= lsb
            nm |= BIT[pos[u]]
        adj2[i] = nm
    return mis_branch(adj2, (1 << k) - 1, [deg[v] for v in verts])


def solve_graph(adj, n):
    """Size of a minimum vertex cover of the graph given by adjacency masks."""
    deg = [a.bit_count() for a in adj]
    dmin = min(deg)
    if dmin > 1:
        if sum(deg) <= 12 * n and max(deg) - dmin >= 5:
            return n - relabel_mis(adj, (1 << n) - 1, deg, n)
        return n - mis_branch(adj, (1 << n) - 1, deg)
    # Kernel: repeatedly take degree-0 vertices, and degree-1 vertices
    # (removing each leaf together with its only neighbour), into the
    # independent set.  Both moves preserve the optimum.
    alive = (1 << n) - 1
    taken = 0
    stack = [v for v in range(n) if deg[v] <= 1]
    while stack:
        v = stack.pop()
        if not (alive >> v) & 1:
            continue
        dv = deg[v]
        if dv == 0:
            taken += 1
            alive ^= BIT[v]
        elif dv == 1:
            taken += 1
            u = (adj[v] & alive).bit_length() - 1
            alive &= ~(BIT[v] | BIT[u])
            nb = adj[u] & alive
            while nb:
                lsb = nb & -nb
                w = lsb.bit_length() - 1
                nb ^= lsb
                deg[w] -= 1
                if deg[w] <= 1:
                    stack.append(w)
    if not alive:
        return n - taken
    total_is = taken
    remaining = alive
    while remaining:
        # One connected component of the remaining graph.
        comp_mask = remaining & -remaining
        frontier = comp_mask
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nb |= adj[v]
            if (comp_mask | nb) & remaining == remaining:
                comp_mask = remaining
                break
            frontier = nb & remaining & ~comp_mask
            comp_mask |= frontier
        remaining &= ~comp_mask
        k = comp_mask.bit_count()
        if k == 1:
            total_is += 1
            continue
        cmin = 99
        cmax = -1
        csum = 0
        m = comp_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = deg[v]
            csum += d
            if d < cmin:
                cmin = d
            if d > cmax:
                cmax = d
        if csum <= 12 * k and cmax - cmin >= 5:
            total_is += relabel_mis(adj, comp_mask, deg, n)
        else:
            total_is += mis_branch(adj, comp_mask, deg)
    return n - total_is


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    idx = 0
    t = nums[idx]
    idx += 1
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_graph(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
