#!/usr/bin/env python3
# Revision: dense graphs now route to the complement-clique solver
# after timing showed branch and bound crawling above p=0.5.
"""Exact minimum vertex cover for many small graphs (N <= 40).

Hybrid exact solver, standard library only, no network:

* Dense graphs: minimum vertex cover = N - maximum independent set, and the
  independent-set problem is solved as a maximum clique on the complement
  graph with a Tomita-style branch-and-bound (greedy colouring bound over
  bitmasks). Colouring bounds are very strong exactly where vertex-cover
  branching is weak.
* Sparse graphs: direct vertex-cover branch-and-bound over bitmasks with
  kernel-style reductions (isolated vertices dropped, leaf rule: a leaf's
  neighbour is in some optimum), connected-component decomposition,
  a maximal-matching lower bound, greedy upper bounds, memoisation of
  visited masks, and branching on a maximum-degree vertex
  (take it, or take all of its neighbours).

Input : /input/<id>.in (the only .in file there), else stdin.
        Format: T, then per graph "N M" followed by M lines "u v"
        (vertices are 0-based or 1-based; detected per graph).
Output: /output/<id>.out if /output exists, else stdout.
        One line per graph: the exact minimum vertex-cover size.
"""

import os
import sys

sys.setrecursionlimit(100000)


# --------------------------------------------------------------------------
# Maximum clique on a bitmask graph (used on the complement of dense graphs)
# --------------------------------------------------------------------------

def max_clique_size(adj, n):
    """Exact maximum clique size. adj[v] is a bitmask of neighbours of v."""
    if n == 0:
        return 0
    full = (1 << n) - 1

    # Greedy clique from every start vertex (highest degree first) for a
    # strong initial lower bound.
    order = sorted(range(n), key=lambda v: -bin(adj[v]).count("1"))
    best = 0
    for s in order:
        size = 0
        cand = full
        while cand:
            # pick the candidate with most neighbours inside cand
            pick, pick_deg = -1, -1
            m = cand
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                d = bin(adj[v] & cand).count("1")
                if d > pick_deg:
                    pick, pick_deg = v, d
                m ^= lsb
            size += 1
            cand &= adj[pick]
        if size > best:
            best = size
            if best == n:
                return best

    # Tomita MCQ: colour-sort candidates, branch from the largest colour.
    def colour_sort(p_mask):
        verts = []
        colours = []
        colour = 0
        rest = p_mask
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colours.append(colour)
                rest ^= lsb
                avail ^= lsb
                avail &= ~adj[v]
        return verts, colours

    def expand(r_size, p_mask):
        nonlocal best
        verts, colours = colour_sort(p_mask)
        p = p_mask
        for i in range(len(verts) - 1, -1, -1):
            if r_size + colours[i] <= best:
                return
            v = verts[i]
            new_p = p & adj[v]
            if new_p:
                expand(r_size + 1, new_p)
            elif r_size + 1 > best:
                best = r_size + 1
            p ^= 1 << v

    expand(0, full)
    return best


# --------------------------------------------------------------------------
# Sparse vertex-cover branch and bound
# --------------------------------------------------------------------------

class SparseVC:
    def __init__(self, adj, n):
        self.adj = adj
        self.n = n

    def components(self, mask):
        comps = []
        rest = mask
        adj = self.adj
        while rest:
            lsb = rest & -rest
            comp = 0
            stack = lsb
            seen = lsb
            while stack:
                b = stack & -stack
                v = b.bit_length() - 1
                comp |= b
                nbrs = adj[v] & rest & ~seen
                seen |= nbrs
                stack = (stack ^ b) | nbrs
            comps.append(comp)
            rest &= ~comp
        return comps

    def matching_lb(self, mask):
        """Size of a greedy maximal matching: a valid lower bound."""
        adj = self.adj
        used = 0
        count = 0
        rest = mask
        while rest:
            lsb = rest & -rest
            v = lsb.bit_length() - 1
            nbrs = adj[v] & mask & ~used & ~lsb
            if nbrs:
                u_bit = nbrs & -nbrs
                used |= lsb | u_bit
                count += 1
            else:
                used |= lsb
            rest &= ~used
        return count

    def greedy_ub(self, mask):
        """Best of a few deterministic greedy covers of the induced subgraph."""
        adj = self.adj
        best = bin(mask).count("1")

        # 1) repeatedly take a maximum-degree vertex
        rest, taken = mask, 0
        while True:
            pick, pick_deg = -1, 0
            m = rest
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                d = bin(adj[v] & rest).count("1")
                if d > pick_deg:
                    pick, pick_deg = v, d
                m ^= lsb
            if pick_deg == 0:
                break
            taken += 1
            rest ^= 1 << pick
        best = min(best, taken)

        # 2) maximal matching endpoints (2-approximation, sometimes better
        #    after pruning redundant endpoints)
        rest, cover = mask, 0
        m = rest
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            nbrs = adj[v] & rest & ~lsb
            if nbrs:
                u_bit = nbrs & -nbrs
                cover |= lsb | u_bit
                rest &= ~(lsb | u_bit)
            else:
                rest ^= lsb
            m = rest
        # prune: drop any cover vertex whose neighbours are all covered
        c = cover
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            if adj[v] & mask & ~cover == 0:
                cover ^= lsb
            c ^= lsb
        best = min(best, bin(cover).count("1"))
        return best

    def solve(self, mask):
        if mask == 0:
            return 0
        comps = self.components(mask)
        if len(comps) > 1:
            return sum(self.solve_component(c) for c in comps)
        return self.solve_component(mask)

    def solve_component(self, mask):
        adj = self.adj
        best = [self.greedy_ub(mask)]
        if self.matching_lb(mask) >= best[0]:
            return best[0]
        memo = {}

        def dfs(mask, chosen):
            # --- reductions: isolated vertices and the leaf rule ---
            while True:
                if mask == 0:
                    if chosen < best[0]:
                        best[0] = chosen
                    return
                reduced = False
                m = mask
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    nbrs = adj[v] & mask
                    deg = bin(nbrs).count("1")
                    if deg == 0:
                        mask ^= lsb
                        reduced = True
                    elif deg == 1:
                        # leaf v: its sole neighbour is in some optimum
                        mask &= ~(lsb | nbrs)
                        chosen += 1
                        reduced = True
                        break
                    m ^= lsb
                if not reduced:
                    break

            if chosen + self.matching_lb(mask) >= best[0]:
                return
            seen_at = memo.get(mask)
            if seen_at is not None and seen_at <= chosen:
                return
            memo[mask] = chosen

            # --- split if reductions disconnected the graph ---
            comps = self.components(mask)
            if len(comps) > 1:
                total = chosen + sum(self.solve_component(c) for c in comps)
                if total < best[0]:
                    best[0] = total
                return

            # --- branch on a maximum-degree vertex ---
            pick, pick_deg, pick_nbrs = -1, -1, 0
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                nbrs = adj[v] & mask
                d = bin(nbrs).count("1")
                if d > pick_deg:
                    pick, pick_deg, pick_nbrs = v, d, nbrs
                m ^= lsb

            # take the vertex
            dfs(mask ^ (1 << pick), chosen + 1)
            # or leave it out, which forces all of its neighbours in
            dfs(mask & ~((1 << pick) | pick_nbrs), chosen + pick_deg)

        dfs(mask, 0)
        return best[0]


# --------------------------------------------------------------------------
# Per-graph dispatch
# --------------------------------------------------------------------------

def min_vertex_cover(n, edges):
    if n <= 0:
        return 0
    adj = [0] * n
    forced = 0
    alive = (1 << n) - 1
    for u, v in edges:
        if u == v:
            if alive >> u & 1:
                forced += 1
                alive ^= 1 << u
            continue
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    if alive == 0:
        return forced
    # restrict to alive vertices, relabelled densely
    verts = [v for v in range(n) if alive >> v & 1]
    k = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    sub = [0] * k
    edge_count = 0
    for i, v in enumerate(verts):
        mask = 0
        m = adj[v] & alive
        while m:
            lsb = m & -m
            mask |= 1 << pos[lsb.bit_length() - 1]
            m ^= lsb
        sub[i] = mask
        edge_count += bin(mask).count("1")
    edge_count //= 2
    if edge_count == 0:
        return forced

    avg_deg = 2.0 * edge_count / k
    # Dense: colouring bounds on the complement win by a wide margin.
    # Sparse: leaf/component reductions win. Threshold tuned on random
    # graphs at N=40 (both sides stay in the millisecond range there).
    if avg_deg > 7.0:
        full = (1 << k) - 1
        comp_adj = [full ^ sub[v] ^ (1 << v) for v in range(k)]
        return forced + k - max_clique_size(comp_adj, k)
    return forced + SparseVC(sub, k).solve((1 << k) - 1)


# --------------------------------------------------------------------------
# I/O
# --------------------------------------------------------------------------

def solve_text(text):
    nums = list(map(int, text.split()))
    if not nums:
        return []
    it = iter(nums)
    t = next(it)
    out = []
    for _ in range(t):
        try:
            n = next(it)
            m = next(it)
        except StopIteration:
            break
        raw = []
        lo = None
        hi = None
        for _ in range(m):
            try:
                u = next(it)
                v = next(it)
            except StopIteration:
                break
            raw.append((u, v))
            lo = u if lo is None else min(lo, u, v)
            hi = v if hi is None else max(hi, u, v)
        # 1-based labels: smallest label is 1 and largest reaches N.
        base = 1 if (lo == 1 and hi == n) else 0
        edges = []
        for u, v in raw:
            u -= base
            v -= base
            if 0 <= u < n and 0 <= v < n:
                edges.append((u, v))
        out.append(str(min_vertex_cover(n, edges)))
    return out


def main():
    in_path = None
    if os.path.isdir("/input"):
        names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
        if names:
            in_path = os.path.join("/input", names[0])
    if in_path is not None:
        with open(in_path, "r") as fh:
            text = fh.read()
    else:
        text = sys.stdin.read()

    result = "\n".join(solve_text(text))
    if result:
        result += "\n"

    if in_path is not None and os.path.isdir("/output"):
        stem = os.path.splitext(os.path.basename(in_path))[0]
        with open(os.path.join("/output", stem + ".out"), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(result)


if __name__ == "__main__":
    main()
