"""Exact minimum vertex cover sizes for a batch of small graphs.

Strategy (hybrid, chosen per connected component):
  * bipartite component  -> Koenig: cover size = maximum matching size
  * dense component      -> maximum clique on the complement graph
                            (Tomita MCQ colouring bound); cover = n - alpha
  * otherwise            -> maximum independent set branch-and-bound over
                            int bitmasks: degree<=1 forced reductions,
                            degree-2 triangle reduction and folding branch,
                            max-degree branching, greedy clique-cover bound
                            with a greedy independent-set incumbent.
Answers are exact; only the size is reported.
Input contract: first integer T, then per graph "N M" and M edge lines
with 0-based vertices; duplicate or reversed edges collapse into the
adjacency bitmasks, and isolated vertices never join a cover. One
answer line is written per graph, in input order.
"""

import os
import sys

BITS = [1 << i for i in range(64)]
BITIDX = {1 << i: i for i in range(64)}


def bipartite_cover(mask, adj):
    """Maximum matching size if the component is bipartite, else -1."""
    color0 = 0
    color1 = 0
    rem = mask
    while rem:
        frontier = rem & -rem
        cur = 0
        while frontier:
            f = frontier
            while f:
                b = f & -f
                if adj[BITIDX[b]] & frontier:
                    return -1
                f ^= b
            if cur:
                color1 |= frontier
            else:
                color0 |= frontier
            rem &= ~frontier
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[BITIDX[b]]
                f ^= b
            frontier = nb & rem
            cur ^= 1
    # Kuhn matching, greedy warm start, left side in ascending degree.
    left = []
    m = color0
    while m:
        b = m & -m
        left.append(BITIDX[b])
        m ^= b
    left.sort(key=lambda v: (adj[v] & color1).bit_count())
    match_to = {}
    matched_left = 0
    for v in left:
        nb = adj[v] & color1
        while nb:
            b = nb & -nb
            u = BITIDX[b]
            nb ^= b
            if u not in match_to:
                match_to[u] = v
                matched_left |= BITS[v]
                break

    def aug(v, seen):
        nb = adj[v] & color1
        while nb:
            b = nb & -nb
            u = BITIDX[b]
            nb ^= b
            if u in seen:
                continue
            seen.add(u)
            if u not in match_to or aug(match_to[u], seen):
                match_to[u] = v
                return True
        return False

    size = len(match_to)
    for v in left:
        if not (matched_left >> v) & 1 and aug(v, set()):
            size += 1
    return size


def alpha_mcq(comp, adj):
    """Maximum independent set size via max-clique search on the complement."""
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(BITIDX[b])
        m ^= b
    cadj = [0] * 64
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~BITS[v]
    verts.sort(key=lambda v: cadj[v].bit_count())
    # Greedy clique in the complement (= greedy independent set) as incumbent.
    cand = comp
    best = [0]
    g = 0
    while cand:
        bv = -1
        bd = -1
        mm = cand
        while mm:
            b = mm & -mm
            v = BITIDX[b]
            mm ^= b
            d = (cadj[v] & cand).bit_count()
            if d > bd:
                bd = d
                bv = v
        g += 1
        cand &= cadj[bv]
    best[0] = g

    def color_sort(p):
        classes = []
        cmasks = []
        for v in p:
            cv = cadj[v]
            k = 0
            while k < len(cmasks) and (cmasks[k] & cv):
                k += 1
            if k == len(cmasks):
                cmasks.append(0)
                classes.append([])
            cmasks[k] |= BITS[v]
            classes[k].append(v)
        order = []
        colors = []
        for k, cl in enumerate(classes):
            order.extend(cl)
            colors.extend([k + 1] * len(cl))
        return order, colors

    def expand(rsize, p, colors):
        while p:
            if rsize + colors[-1] <= best[0]:
                return
            v = p.pop()
            colors.pop()
            nb = cadj[v]
            new_p = [u for u in p if nb & BITS[u]]
            if new_p:
                o, c = color_sort(new_p)
                expand(rsize + 1, o, c)
            elif rsize + 1 > best[0]:
                best[0] = rsize + 1

    o, c = color_sort(verts)
    expand(0, o, c)
    return best[0]


def alpha_branch(mask0, adj):
    """Maximum independent set size, bitmask branch-and-bound."""
    cand = mask0
    g = 0
    while cand:
        bv = -1
        bd = 99
        mm = cand
        while mm:
            b = mm & -mm
            v = BITIDX[b]
            mm ^= b
            d = (adj[v] & cand).bit_count()
            if d < bd:
                bd = d
                bv = v
        g += 1
        cand &= ~(adj[bv] | BITS[bv])
    best = [g]

    def rec(mask, cur):
        deg2v = -1
        while True:
            if not mask:
                if cur > best[0]:
                    best[0] = cur
                return
            leaf = -1
            bestv = -1
            bestd = -1
            deg2v = -1
            mm = mask
            while mm:
                b = mm & -mm
                v = BITIDX[b]
                mm ^= b
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d == 2 and deg2v < 0:
                    deg2v = v
                if d > bestd:
                    bestd = d
                    bestv = v
            if leaf >= 0:
                cur += 1
                mask &= ~(adj[leaf] | BITS[leaf])
                continue
            if deg2v >= 0:
                nb = adj[deg2v] & mask
                a = BITIDX[nb & -nb]
                bb = BITIDX[nb ^ BITS[a]]
                if (adj[a] >> bb) & 1:  # triangle: one of the three, forced
                    cur += 1
                    mask &= ~(nb | BITS[deg2v])
                    continue
            break
        # Greedy clique-cover upper bound on alpha(mask), early stop.
        limit = best[0] - cur
        cnt = 0
        mm = mask
        while mm:
            cnt += 1
            if cnt > limit:
                break
            b = mm & -mm
            mm ^= b
            cand = adj[BITIDX[b]] & mm
            while cand:
                b2 = cand & -cand
                mm ^= b2
                cand &= adj[BITIDX[b2]]
        if cnt <= limit:
            return
        if deg2v >= 0:
            # Folding branch: v in the set, or both its neighbours are.
            nb = adj[deg2v] & mask
            a = BITIDX[nb & -nb]
            bb = BITIDX[nb ^ BITS[a]]
            rec(mask & ~(nb | BITS[deg2v]), cur + 1)
            rec(mask & ~((adj[a] | adj[bb] | BITS[a] | BITS[bb]
                          | BITS[deg2v]) & mask), cur + 2)
            return
        b = BITS[bestv]
        rec(mask & ~(adj[bestv] | b), cur + 1)
        rec(mask & ~b, cur)

    rec(mask0, 0)
    return best[0]


def cover_size(n, adj):
    total = 0
    rem = 0
    for v in range(n):
        if adj[v]:
            rem |= BITS[v]
    while rem:
        lsb = rem & -rem
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[BITIDX[b]]
                f ^= b
            frontier = nb & rem & ~comp
            comp |= frontier
        rem &= ~comp
        bc = bipartite_cover(comp, adj)
        if bc >= 0:
            total += bc
            continue
        sz = comp.bit_count()
        degsum = 0
        m = comp
        while m:
            b = m & -m
            degsum += (adj[BITIDX[b]] & comp).bit_count()
            m ^= b
        if degsum >= 13 * sz:
            total += sz - alpha_mcq(comp, adj)
        else:
            total += sz - alpha_branch(comp, adj)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    i = 1
    out = []
    for _ in range(nums[0]):
        n, m = nums[i], nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u, v = nums[i], nums[i + 1]
            i += 2
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        out.append(str(cover_size(n, adj)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            result = solve(fh.read())
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
