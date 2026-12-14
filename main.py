import os
import sys
sys.setrecursionlimit(10000)
BIT = [1 << i for i in range(64)]


def alpha_bb(adj, n):
    # Exact maximum independent set size; adj[v] is a neighbour bitmask.
    full = (1 << n) - 1
    taken = 0
    m = full
    # Leaf reduction: a vertex of degree <= 1 can always be taken,
    # removing it and its neighbour from the remaining graph.
    while True:
        leaf = -1
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            if (adj[v] & m).bit_count() <= 1:
                leaf = v
                break
            mm ^= b
        if leaf < 0:
            break
        taken += 1
        m &= ~(adj[leaf] | BIT[leaf])
        if not m:
            return taken
    # Lower bound: repeatedly take a minimum-degree vertex.
    best = 0
    p = m
    while p:
        bv = -1
        bd = 99
        pp = p
        while pp:
            b = pp & -pp
            v = b.bit_length() - 1
            d = (adj[v] & p).bit_count()
            if d < bd:
                bd = d
                bv = v
            pp ^= b
        best += 1
        p &= ~(adj[bv] | BIT[bv])

    # Colour-sort of the complement graph by bitmask: each colour class
    # is a clique of this graph, built by intersecting neighbour masks.
    # The colour number of a vertex bounds any independent set drawn
    # from the vertices up to it in the ordering.
    def colour_sort(cands, cap=99):
        ordered = []
        colors = []
        oa = ordered.append
        ca = colors.append
        color = 0
        uncol = cands
        while uncol:
            if color >= cap:
                # Colours past the cap cannot prune anything, so stop
                # colouring and mark the rest with a huge colour that
                # never prunes (best may still rise during the search).
                mm = uncol
                while mm:
                    b = mm & -mm
                    oa(b.bit_length() - 1)
                    ca(99)
                    mm ^= b
                break
            color += 1
            avail = uncol
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                oa(v)
                ca(color)
                uncol &= ~b
                avail &= adj[v]
        return ordered, colors

    ov, oc = colour_sort(m, best + 1)
    if oc[-1] <= best:
        return taken + best
    non = [full & ~adj[v] & ~BIT[v] for v in range(n)]

    # Tomita-style branch and bound: a maximum clique of the complement
    # graph is a maximum independent set of this graph.
    def expand(cand_mask, cands, colours, depth):
        nonlocal best
        for i in range(len(cands) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = cands[i]
            new = cand_mask & non[v]
            if new and depth + 1 + new.bit_count() > best:
                nv, nc = colour_sort(new, best - depth)
                expand(new, nv, nc, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand_mask &= ~BIT[v]

    expand(m, ov, oc, 0)
    return taken + best


def bipartite_tau(adj, comp, seed):
    # If the component is bipartite, Koenig's theorem gives the cover
    # size as a maximum matching size; return None if it is not.
    sides = [seed, 0]
    front = seed
    cur = 0
    seen = seed
    while front:
        nxt = 0
        f = front
        while f:
            b = f & -f
            nxt |= adj[b.bit_length() - 1]
            f ^= b
        nxt &= comp
        if nxt & sides[cur]:
            return None
        front = nxt & ~seen
        sides[1 - cur] |= front
        seen |= front
        cur = 1 - cur
    # Hopcroft-Karp maximum matching from the smaller side.
    left_mask = sides[0] if sides[0].bit_count() <= sides[1].bit_count() else sides[1]
    left = []
    nbrs = {}
    mm = left_mask
    while mm:
        b = mm & -mm
        u = b.bit_length() - 1
        mm ^= b
        left.append(u)
        lst = []
        nn = adj[u] & comp
        while nn:
            bb = nn & -nn
            lst.append(bb.bit_length() - 1)
            nn ^= bb
        nbrs[u] = lst
    pair_u = {}
    pair_v = {}
    dist = {}

    def bfs():
        queue = []
        for u in left:
            if u not in pair_u:
                dist[u] = 0
                queue.append(u)
            else:
                dist[u] = -1
        found = False
        for u in queue:
            for v in nbrs[u]:
                w = pair_v.get(v)
                if w is None:
                    found = True
                elif dist[w] < 0:
                    dist[w] = dist[u] + 1
                    queue.append(w)
        return found

    def dfs(u):
        for v in nbrs[u]:
            w = pair_v.get(v)
            if w is None or (dist[w] == dist[u] + 1 and dfs(w)):
                pair_u[u] = v
                pair_v[v] = u
                return True
        dist[u] = -1
        return False

    matching = 0
    while bfs():
        for u in left:
            if u not in pair_u and dfs(u):
                matching += 1
    return matching


def solve_one(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    tau = 0
    while active:
        # One connected component, grown by bitmask frontier expansion.
        seed = active & -active
        comp = seed
        front = seed
        while front:
            nxt = 0
            f = front
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            front = nxt & active & ~comp
            comp |= front
        active &= ~comp
        size = comp.bit_count()
        if size == 1:
            continue
        verts = []
        degsum = 0
        mm = comp
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            verts.append(v)
            degsum += (adj[v] & comp).bit_count()
            mm ^= b
        if degsum <= 6 * size:
            bt = bipartite_tau(adj, comp, seed)
            if bt is not None:
                tau += bt
                continue
        if degsum > 16 * size and comp == (1 << size) - 1:
            # Dense component: vertex order barely matters for the
            # colour-sort, so skip the relabelling pass.
            tau += size - alpha_bb(adj, size)
            continue
        # Relabel by increasing degree so the colour-sort, which picks
        # the lowest set bit first, starts from low-degree vertices.
        verts.sort(key=lambda v: (adj[v] & comp).bit_count())
        pos = [0] * n
        for i, v in enumerate(verts):
            pos[v] = i
        ladj = [0] * size
        for i, v in enumerate(verts):
            mm = adj[v] & comp
            mask = 0
            while mm:
                b = mm & -mm
                mask |= BIT[pos[b.bit_length() - 1]]
                mm ^= b
            ladj[i] = mask
        tau += size - alpha_bb(ladj, size)
    return tau


def main():
    in_name = None
    try:
        names = [x for x in os.listdir('/input') if x.endswith('.in')]
    except OSError:
        names = []
    if names:
        in_name = sorted(names)[0]
        with open('/input/' + in_name, 'rb') as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(solve_one(adj, n)))
    text = '\n'.join(out) + '\n'
    if in_name is not None:
        with open('/output/' + in_name[:-3] + '.out', 'w') as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
