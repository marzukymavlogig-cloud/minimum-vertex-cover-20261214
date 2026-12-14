"""Exact minimum vertex cover for batches of up to 64 graphs (N <= 40).

Hybrid bitmask kernel, chosen per connected component:
  * bipartite components -> Koenig: cover size = maximum matching
    (Hopcroft-Karp), which also settles every tree and forest;
  * dense non-bipartite components -> maximum clique on the complement
    graph with a greedy-colouring bound (Tomita MCS), since the cover
    complement is a maximum independent set;
  * sparse non-bipartite components -> branch-and-reduce maximum
    independent set search: isolated vertices and leaves are taken at
    once, otherwise branch on a vertex of most neighbours, memoised
    on the remaining-vertex mask.
Duplicate edges collapse into the adjacency bitmasks, so repeated or
reversed edge lines cost nothing beyond parsing.
"""
from os import listdir

def matching_cover(adj, verts, side):
    # Hopcroft-Karp maximum matching on a bipartite component.
    # side: dict vertex -> 0/1 colour.  Returns matching size.
    left = [v for v in verts if side[v] == 0]
    nbrs = {}
    for v in left:
        m = adj[v]
        lst = []
        while m:
            b = m & -m
            lst.append(b.bit_length() - 1)
            m ^= b
        nbrs[v] = lst
    pair_u = dict.fromkeys(left, -1)
    pair_v = {}
    dist = {}

    def bfs():
        q = []
        found = False
        for u in left:
            if pair_u[u] < 0:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = -1
        head = 0
        while head < len(q):
            u = q[head]
            head += 1
            for w in nbrs[u]:
                pu = pair_v.get(w, -1)
                if pu < 0:
                    found = True
                elif dist[pu] < 0:
                    dist[pu] = dist[u] + 1
                    q.append(pu)
        return found

    def dfs(u):
        for w in nbrs[u]:
            pu = pair_v.get(w, -1)
            if pu < 0 or (dist[pu] == dist[u] + 1 and dfs(pu)):
                pair_u[u] = w
                pair_v[w] = u
                return True
        dist[u] = -1
        return False

    size = 0
    while bfs():
        for u in left:
            if pair_u[u] < 0 and dfs(u):
                size += 1
    return size

def bipartite_side(adj, comp):
    # Two-colour a connected component with bitmask frontier expansion.
    # Returns dict vertex -> colour, or None when an odd cycle shows up.
    side = {}
    first = (comp & -comp).bit_length() - 1
    side[first] = 0
    coloured = 1 << first
    frontier = coloured
    colour = 0
    while frontier:
        neigh = 0
        f = frontier
        while f:
            b = f & -f
            neigh |= adj[b.bit_length() - 1]
            f ^= b
        neigh &= comp
        if neigh & coloured:
            # an edge back into the same layer (or the previous one is
            # fine only if it lands on the opposite colour)
            back = neigh & coloured
            while back:
                b = back & -back
                if side[b.bit_length() - 1] == colour:
                    return None
                back ^= b
        new = neigh & ~coloured
        colour ^= 1
        f = new
        while f:
            b = f & -f
            side[b.bit_length() - 1] = colour
            f ^= b
        coloured |= new
        frontier = new
    return side

def alpha_sparse(adj, comp):
    # Maximum independent set size by branch-and-reduce on bitmasks.
    memo = {}

    def solve(mask):
        taken = 0
        while True:
            if not mask:
                return taken
            # reductions: isolated vertex taken, leaf taken with parent
            m = mask
            reduced = False
            best_v = -1
            best_deg = -1
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                nb = adj[v] & mask
                deg = nb.bit_count()
                if deg == 0:
                    taken += 1
                    mask ^= b
                    reduced = True
                    break
                if deg == 1:
                    taken += 1
                    mask &= ~(b | nb)
                    reduced = True
                    break
                if deg > best_deg:
                    best_deg = deg
                    best_v = v
            if not reduced:
                break
        got = memo.get(mask)
        if got is not None:
            return taken + got
        v = best_v
        without = solve(mask & ~(1 << v))
        with_v = 1 + solve(mask & ~((1 << v) | adj[v]))
        ans = with_v if with_v > without else without
        memo[mask] = ans
        return taken + ans

    return solve(comp)

def alpha_dense(adj, comp, verts):
    # Maximum independent set = maximum clique of the complement graph.
    # Tomita MCS over bitmasks: a greedy colouring of the complement
    # candidate set (colour classes are cliques of the original graph)
    # bounds how much the current clique can still grow.
    cadj = [0] * 64
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~(1 << v)
    # greedy independent set (fewest neighbours first) seeds the bound
    order = sorted(verts, key=lambda v: (adj[v] & comp).bit_count())
    blocked = 0
    best = 0
    for v in order:
        if not (blocked >> v) & 1:
            best += 1
            blocked |= (1 << v) | adj[v]
    best_box = [best]

    def expand(rsize, p):
        ordered = []
        colours = []
        uncoloured = p
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                ordered.append(v)
                colours.append(colour)
                uncoloured ^= b
                avail &= ~cadj[v] & ~b
        for i in range(len(ordered) - 1, -1, -1):
            if rsize + colours[i] <= best_box[0]:
                return
            v = ordered[i]
            new_p = p & cadj[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > best_box[0]:
                best_box[0] = rsize + 1
            p &= ~(1 << v)

    expand(0, comp)
    return best_box[0]

def cover_size(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    rest = active
    while rest:
        # one connected component by frontier expansion
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            neigh = 0
            f = frontier
            while f:
                b = f & -f
                neigh |= adj[b.bit_length() - 1]
                f ^= b
            frontier = neigh & rest & ~comp
            comp |= frontier
        rest &= ~comp
        verts = []
        m = comp
        edge_ends = 0
        min_deg = 99
        while m:
            b = m & -m
            v = b.bit_length() - 1
            verts.append(v)
            deg = (adj[v] & comp).bit_count()
            edge_ends += deg
            if deg < min_deg:
                min_deg = deg
            m ^= b
        nc = len(verts)
        if edge_ends == 2:            # a single edge
            total += 1
            continue
        side = bipartite_side(adj, comp)
        if side is not None:
            total += matching_cover(adj, verts, side)
        elif edge_ends <= 7 * nc // 2 or (min_deg <= 2 and edge_ends <= 6 * nc):
            # sparse, or leafy: branch-and-reduce reductions bite here
            total += nc - alpha_sparse(adj, comp)
        else:
            total += nc - alpha_dense(adj, comp, verts)
    return total

def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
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
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    return "\n".join(out) + "\n"

def main():
    try:
        name = listdir("/input")[0]
    except Exception:
        import sys
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write(solve_batch(data))

if __name__ == "__main__":
    main()
