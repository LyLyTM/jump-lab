"""Jump number of two-dimensional (interval) orders: exact oracles,
the paper's guillotine-partition 3-approximation, Mitas tableaux, and
heuristics.

Reference: Soto & Telha, "The Jump Number of Two-Dimensional Interval
Orders is NP-Complete", arXiv:2612.29080 (17 Dec 2026).

Definitions used throughout (paper, Section 1 and 4):
  * A linear extension lists the elements so that x < y comes first.
    Consecutive comparable pair = bump, incomparable pair = jump.
    J = minimum number of jumps = N - 1 - (maximum bumps).
  * A 2D order is the dominance order of points in general position:
    p < q iff p_x < q_x and p_y < q_y.
  * An interval order: x < y iff interval x ends before y starts;
    equivalently no induced 2+2.
  * rho(S) = minimum number of chains in a partition of S whose
    bounding boxes are pairwise disjoint; Ceroi: rho(S) = J(S) + 1.
  * A guillotine partition recursively cuts the bounding box with full
    horizontal/vertical cuts avoiding S until every leaf is a chain;
    its cost rho_g satisfies rho <= rho_g <= 3*rho (Theorem 5), and
    running it on three translated copies turns the additive slack
    into a clean factor-3 approximation of J (Corollary 1).
  * Mitas tableau of an interval order: canonical cells [l(p), r(p)];
    every linear extension L has jumps = N - e + |U_row(L)| where e is
    the number of levels and U_row the unused rows (Lemma 1).
"""
from __future__ import annotations

import itertools
import math
import random
from functools import lru_cache


# ---------------------------------------------------------------- posets
class Poset:
    """Finite poset given by predecessor bitmasks (transitively closed)."""

    def __init__(self, pred):
        self.n = len(pred)
        self.pred = list(pred)
        self.succ = [0] * self.n
        for v in range(self.n):
            m = self.pred[v]
            u = 0
            while m:
                if m & 1:
                    self.succ[u] |= 1 << v
                m >>= 1
                u += 1
        self.comp = [[bool((self.pred[j] >> i) & 1) or bool((self.pred[i] >> j) & 1)
                      for j in range(self.n)] for i in range(self.n)]

    def comparable(self, i, j):
        return self.comp[i][j]

    def is_chain(self, idxs):
        return all(self.comp[a][b] for a, b in itertools.combinations(idxs, 2))

    def height(self):
        memo = {}

        def h(v):
            if v not in memo:
                ps = [u for u in range(self.n) if (self.pred[v] >> u) & 1]
                memo[v] = 1 + max((h(u) for u in ps), default=0)
            return memo[v]

        return max((h(v) for v in range(self.n)), default=0)


def poset_from_points(pts):
    """Dominance order of points in general position."""
    n = len(pts)
    pred = [0] * n
    for i in range(n):
        for j in range(n):
            if pts[j][0] < pts[i][0] and pts[j][1] < pts[i][1]:
                pred[i] |= 1 << j
    return Poset(pred)


def poset_from_intervals(intervals):
    """x < y iff interval x ends strictly before y starts."""
    n = len(intervals)
    pred = [0] * n
    for i in range(n):
        for j in range(n):
            if intervals[j][1] < intervals[i][0]:
                pred[i] |= 1 << j
    return Poset(pred)


def poset_from_cells(cells):
    """Tableau cells [l, r]: p < q iff r(p) < l(q)  (paper eq. (1))."""
    return poset_from_intervals([(l, r) for (l, r) in cells])


def poset_from_relations(n, pairs):
    """Transitive closure of the given generating relations a < b."""
    reach = [[False] * n for _ in range(n)]
    for a, b in pairs:
        reach[a][b] = True
    for k in range(n):
        for i in range(n):
            if reach[i][k]:
                rk = reach[k]
                ri = reach[i]
                for j in range(n):
                    ri[j] = ri[j] or rk[j]
    pred = [0] * n
    for i in range(n):
        for j in range(n):
            if reach[j][i]:
                pred[i] |= 1 << j
    return Poset(pred)


def is_linear_extension(poset, order):
    if sorted(order) != list(range(poset.n)):
        return False
    pos = [0] * poset.n
    for i, v in enumerate(order):
        pos[v] = i
    return all(pos[u] < pos[v]
               for v in range(poset.n)
               for u in range(poset.n) if (poset.pred[v] >> u) & 1)


def jumps_of(poset, order):
    return sum(0 if poset.comp[a][b] else 1
               for a, b in zip(order, order[1:]))


def has_induced_2plus2(poset):
    """Interval orders are exactly the (2+2)-free posets."""
    n = poset.n
    for a, b, c, d in itertools.combinations(range(n), 4):
        for (p, q), (r, s) in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
            if poset.comp[p][q] and poset.comp[r][s] and not any(
                    poset.comp[u][v] for u in (p, q) for v in (r, s)):
                return True
    return False


# ---------------------------------------------------------------- oracles
def exact_jump_number(poset):
    """DP[mask][last] = min jumps of a linear extension of mask ending
    at last.  Returns (J, one optimal order, number of optimal orders
    capped at 10**9).  Practical for n <= 16."""
    n = poset.n
    if n == 0:
        return 0, [], 1
    full = (1 << n) - 1
    INF = 10 ** 9
    dp = [[INF] * n for _ in range(1 << n)]
    cnt = [[0] * n for _ in range(1 << n)]
    par = [[-1] * n for _ in range(1 << n)]
    for v in range(n):
        if poset.pred[v] == 0:
            dp[1 << v][v] = 0
            cnt[1 << v][v] = 1
    for mask in range(1 << n):
        row = dp[mask]
        if all(x == INF for x in row):
            continue
        rest = full ^ mask
        for v in range(n):
            if not (rest >> v) & 1:
                continue
            if poset.pred[v] & rest & ~(1 << v):
                continue  # a predecessor of v is still unplaced
            if poset.pred[v] & ~mask:
                continue
            for last in range(n):
                cur = row[last]
                if cur == INF:
                    continue
                add = 0 if poset.comp[last][v] else 1
                nmask = mask | (1 << v)
                if cur + add < dp[nmask][v]:
                    dp[nmask][v] = cur + add
                    cnt[nmask][v] = cnt[mask][last]
                    par[nmask][v] = last
                elif cur + add == dp[nmask][v]:
                    cnt[nmask][v] = min(10 ** 9, cnt[nmask][v] + cnt[mask][last])
    best = min(dp[full])
    total = min(10 ** 9, sum(cnt[full][v] for v in range(n) if dp[full][v] == best))
    last = min(range(n), key=lambda v: dp[full][v])
    order = []
    mask = full
    while last != -1:
        order.append(last)
        prev = par[mask][last]
        mask ^= 1 << last
        last = prev
    order.reverse()
    return best, order, total


def brute_jump_number(poset):
    best = None
    for perm in itertools.permutations(range(poset.n)):
        if is_linear_extension(poset, perm):
            j = jumps_of(poset, perm)
            if best is None or j < best:
                best = j
    return best


def count_linear_extensions(poset):
    n = poset.n
    dp = [0] * (1 << n)
    dp[0] = 1
    for mask in range(1 << n):
        if not dp[mask]:
            continue
        for v in range(n):
            if not (mask >> v) & 1 and poset.pred[v] & ~mask == 0:
                dp[mask | (1 << v)] += dp[mask]
    return dp[(1 << n) - 1]


# ------------------------------------------------- chain partitions / rho
def _box(pts, idxs):
    xs = [pts[i][0] for i in idxs]
    ys = [pts[i][1] for i in idxs]
    return (min(xs), max(xs), min(ys), max(ys))


def _boxes_disjoint(b1, b2):
    return b1[1] < b2[0] or b2[1] < b1[0] or b1[3] < b2[2] or b2[3] < b1[2]


def rho_exact(pts):
    """Exact rho(S): min chains in a partition with pairwise disjoint
    bounding boxes, by recursion over chains containing the lowest
    uncovered point.  Practical for n <= 14."""
    poset = poset_from_points(pts)
    n = len(pts)
    chains = []  # (mask, box) for every nonempty chain
    for mask in range(1, 1 << n):
        idxs = [i for i in range(n) if (mask >> i) & 1]
        if poset.is_chain(idxs):
            chains.append((mask, _box(pts, idxs)))
    by_first = {}
    for mask, box in chains:
        by_first.setdefault((mask & -mask).bit_length() - 1, []).append((mask, box))
    best = [n]

    def rec(covered, chosen_boxes, k):
        if k >= best[0]:
            return
        if covered == (1 << n) - 1:
            best[0] = k
            return
        first = next(i for i in range(n) if not (covered >> i) & 1)
        for mask, box in by_first[first]:
            if mask & covered:
                continue
            if any(not _boxes_disjoint(box, b) for b in chosen_boxes):
                continue
            rec(covered | mask, chosen_boxes + [box], k + 1)

    rec(0, [], 0)
    return best[0]


def convex_chain_family_weight(pts):
    """Ceroi Theorem 7 oracle: max total weight sum(|C|-1) over families
    of convex chains with pairwise disjoint boxes.  Should equal
    N - 1 - J(S)."""
    poset = poset_from_points(pts)
    n = len(pts)
    chains = []
    for mask in range(1, 1 << n):
        idxs = [i for i in range(n) if (mask >> i) & 1]
        if not poset.is_chain(idxs):
            continue
        box = _box(pts, idxs)
        inside = [i for i in range(n)
                  if box[0] <= pts[i][0] <= box[1] and box[2] <= pts[i][1] <= box[3]]
        if set(inside) == set(idxs):  # convex: box contains no other point
            chains.append((mask, box, len(idxs) - 1))
    best = [0]

    def rec(start, used_mask, boxes, weight):
        best[0] = max(best[0], weight)
        for i in range(start, len(chains)):
            mask, box, w = chains[i]
            if mask & used_mask:
                continue
            if any(not _boxes_disjoint(box, b) for b in boxes):
                continue
            rec(i + 1, used_mask | mask, boxes + [box], weight + w)

    rec(0, 0, [], 0)
    return best[0]


def min_chain_partition(poset):
    """Dilworth via bipartite matching; returns list of chains.
    len = width.  No box-disjointness requirement (contrast rho)."""
    n = poset.n
    match_r = [-1] * n  # right copy -> left copy

    def augment(u, seen):
        for v in range(n):
            if (poset.succ[u] >> v) & 1 and not seen[v]:
                seen[v] = True
                if match_r[v] == -1 or augment(match_r[v], seen):
                    match_r[v] = u
                    return True
        return False

    for u in range(n):
        augment(u, [False] * n)
    nxt = {}
    has_prev = [False] * n
    for v in range(n):
        if match_r[v] != -1:
            nxt[match_r[v]] = v
            has_prev[v] = True
    chains = []
    for u in range(n):
        if not has_prev[u]:
            chain = []
            cur = u
            while True:
                chain.append(cur)
                if cur not in nxt:
                    break
                cur = nxt[cur]
            chains.append(chain)
    return chains


# ------------------------------------------------------- guillotine (paper)
def guillotine_partition(pts):
    """Optimal guillotine partition by DP over subsets reachable by
    recursive full cuts (Lemma 8).  Returns (rho_g, leaves, n_states)
    where leaves are lists of point indices, each a chain."""
    poset = poset_from_points(pts)
    n = len(pts)
    memo = {}

    def solve(idxs):
        key = idxs
        if key in memo:
            return memo[key]
        idx_list = sorted(idxs)
        if poset.is_chain(idx_list):
            memo[key] = (1, [idx_list])
            return memo[key]
        best = None
        for axis in (0, 1):
            coords = sorted({pts[i][axis] for i in idx_list})
            for c in coords[:-1]:
                left = frozenset(i for i in idx_list if pts[i][axis] <= c)
                right = idxs - left
                if not left or not right:
                    continue
                cl, ll = solve(left)
                cr, lr = solve(right)
                if best is None or cl + cr < best[0]:
                    best = (cl + cr, ll + lr)
        memo[key] = best
        return best

    cost, leaves = solve(frozenset(range(n)))
    return cost, leaves, len(memo)


def chains_to_extension(pts, chains):
    """Lemma 11: order chains topologically by the 'precedes' relation
    on their boxes; the result is a linear extension with <= k-1 jumps."""
    poset = poset_from_points(pts)
    boxes = [_box(pts, c) for c in chains]
    k = len(chains)
    before = [[False] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            if i != j and boxes[i][0] < boxes[j][1] and boxes[i][2] < boxes[j][3]:
                before[i][j] = True
    order_chains = []
    done = [False] * k
    for _ in range(k):
        for i in range(k):
            if not done[i] and not any(before[j][i] and not done[j] for j in range(k)):
                order_chains.append(i)
                done[i] = True
                break
    ext = []
    for i in order_chains:
        ext.extend(sorted(chains[i], key=lambda v: pts[v][0]))
    return ext


def guillotine_extension(pts):
    """Paper's algorithm on one copy: jumps <= rho_g - 1 <= 3J + 2."""
    cost, leaves, states = guillotine_partition(pts)
    ext = chains_to_extension(pts, leaves)
    return jumps_of(poset_from_points(pts), ext), cost, states


def three_copy_approx(pts):
    """Corollary 1: run guillotine on three diagonally translated
    copies, restrict to the copy with fewest jumps; guarantee <= 3J."""
    span_x = max(p[0] for p in pts) - min(p[0] for p in pts) + 1
    span_y = max(p[1] for p in pts) - min(p[1] for p in pts) + 1
    big = []
    for t in range(3):
        big.extend((x + t * span_x, y + t * span_y) for (x, y) in pts)
    cost, leaves, states = guillotine_partition(big)
    ext = chains_to_extension(big, leaves)
    poset = poset_from_points(pts)
    n = len(pts)
    best = None
    for t in range(3):
        sub = [v - t * n for v in ext if t * n <= v < (t + 1) * n]
        j = jumps_of(poset, sub)
        if best is None or j < best:
            best = j
    return best, cost, states


# ------------------------------------------------------------- heuristics
def available(poset, placed_mask):
    return [v for v in range(poset.n)
            if not (placed_mask >> v) & 1 and poset.pred[v] & ~placed_mask == 0]


def random_extension(poset, rng):
    order, mask = [], 0
    while len(order) < poset.n:
        v = rng.choice(available(poset, mask))
        order.append(v)
        mask |= 1 << v
    return order


def greedy_bump(poset, tie="min_succ", rng=None):
    """Always extend by a comparable successor of the last element when
    one is available; tie-breaking decides which.  When stuck (jump
    forced), restart from an available element by the same rule."""
    rng = rng or random.Random(0)
    order, mask = [], 0

    def key(v):
        if tie == "min_succ":
            return bin(poset.succ[v]).count("1")
        if tie == "max_succ":
            return -bin(poset.succ[v]).count("1")
        if tie == "min_pred":
            return bin(poset.pred[v]).count("1")
        if tie == "max_pred":
            return -bin(poset.pred[v]).count("1")
        return rng.random()

    while len(order) < poset.n:
        avail = available(poset, mask)
        if order:
            bumps = [v for v in avail if poset.comp[order[-1]][v]]
            if bumps:
                avail = bumps
        v = min(avail, key=key)
        order.append(v)
        mask |= 1 << v
    return order


def local_search(poset, order):
    """Hill climbing with adjacent swaps of incomparable neighbours
    (always keeps a linear extension) and feasible insertion moves."""
    order = list(order)
    best = jumps_of(poset, order)
    improved = True
    while improved:
        improved = False
        # adjacent swaps
        for i in range(len(order) - 1):
            a, b = order[i], order[i + 1]
            if poset.comp[a][b]:
                continue
            order[i], order[i + 1] = b, a
            j = jumps_of(poset, order)
            if j < best:
                best, improved = j, True
            else:
                order[i], order[i + 1] = a, b
        # insertion moves within the feasible window; restart the scan
        # after each improvement so positions stay consistent
        moved = True
        while moved:
            moved = False
            pos = {v: i for i, v in enumerate(order)}
            for i, v in enumerate(order):
                lo = max([pos[u] for u in range(poset.n)
                          if (poset.pred[v] >> u) & 1], default=-1) + 1
                hi = min([pos[u] for u in range(poset.n)
                          if (poset.succ[v] >> u) & 1], default=len(order)) - 1
                for target in range(lo, hi + 1):
                    if target == i:
                        continue
                    cand = order[:i] + order[i + 1:]
                    cand.insert(target, v)
                    j = jumps_of(poset, cand)
                    if j < best:
                        order, best = cand, j
                        improved = moved = True
                        break
                if moved:
                    break
    return order, best


def heuristic_best(poset, rng, restarts=40):
    """Greedy variants + random restarts, each polished by local search."""
    cands = [greedy_bump(poset, t, rng)
             for t in ("min_succ", "max_succ", "min_pred", "max_pred")]
    cands += [random_extension(poset, rng) for _ in range(restarts)]
    best = None
    for c in cands:
        _, j = local_search(poset, c)
        if best is None or j < best:
            best = j
    return best


# ---------------------------------------------------------------- tableau
def canonical_cells(poset):
    """Mitas canonical tableau cells [l(p), r(p)] of an interval order,
    from nested predecessor/successor sets (paper Section 2).
    Returns (cells, e)."""
    n = poset.n
    pred_sets = [frozenset(u for u in range(n) if (poset.pred[v] >> u) & 1)
                 for v in range(n)]
    succ_sets = [frozenset(u for u in range(n) if (poset.succ[v] >> u) & 1)
                 for v in range(n)]
    distinct_pred = sorted(set(pred_sets), key=len)
    distinct_succ = sorted(set(succ_sets), key=len)
    e = len(distinct_pred)
    cells = []
    for v in range(n):
        l = distinct_pred.index(pred_sets[v])
        r = sum(1 for s in distinct_succ if succ_sets[v] < s)
        cells.append((l, r))
    return cells, e


def unused_rows(cells, e, order):
    """U_row(L): rows 1..e-1 not used by any bump of L (Lemma 1)."""
    poset = poset_from_cells(cells)
    used = set()
    for a, b in zip(order, order[1:]):
        if poset.comp[a][b]:
            lo, hi = (a, b) if (poset.pred[b] >> a) & 1 else (b, a)
            used.add(cells[hi][0])
    return [k for k in range(1, e) if k not in used]


def tableau_components(cells, e):
    """Connected components of the tableau graph and how many are
    unsaturated (no cycle, no diagonal/row-0/col-(e-1) cell, no
    multiply-occupied cell)."""
    n = len(cells)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    edges = []
    for axis in (0, 1):
        lines = {}
        for i, c in enumerate(cells):
            lines.setdefault(c[axis], []).append(i)
        for line, idxs in lines.items():
            idxs.sort(key=lambda i: cells[i][1 - axis])
            for a, b in zip(idxs, idxs[1:]):
                edges.append((a, b))
                parent[find(a)] = find(b)
    comps = {}
    for i in range(n):
        comps.setdefault(find(i), []).append(i)
    edge_count = {root: 0 for root in comps}
    for a, b in edges:
        edge_count[find(a)] += 1
    cell_count = {}
    for c in cells:
        cell_count[c] = cell_count.get(c, 0) + 1
    unsaturated = 0
    for root, idxs in comps.items():
        saturated = (
            edge_count[root] >= len(idxs)  # contains a cycle
            or any(cells[i][0] == cells[i][1] for i in idxs)
            or any(cells[i][0] == 0 for i in idxs)
            or any(cells[i][1] == e - 1 for i in idxs)
            or any(cell_count[cells[i]] > 1 for i in idxs)
        )
        if not saturated:
            unsaturated += 1
    return len(comps), unsaturated


# ------------------------------------------------------------- generators
def random_points(n, corr, rng):
    """Points (i, rank of corr*i + noise): corr=0 is a random
    permutation (antichain-leaning), large corr a near-chain."""
    scores = [corr * i + rng.gauss(0, 1) for i in range(n)]
    rank = {v: r for r, v in enumerate(sorted(range(n), key=lambda i: scores[i]))}
    return [(float(i), float(rank[i])) for i in range(n)]


def random_intervals(n, width, rng):
    out = []
    for _ in range(n):
        a = rng.uniform(0, 1)
        out.append((a, a + width * rng.uniform(0.2, 1.0)))
    return out


def grid_points(a, b):
    """Product of two chains [a] x [b] as perturbed points."""
    return [(i + 0.01 * j, j + 0.01 * i) for i in range(a) for j in range(b)]


def crown_poset(k):
    """Crown: a_i < b_j iff i != j.  Height 2, width k."""
    pairs = [(i, k + j) for i in range(k) for j in range(k) if i != j]
    return poset_from_relations(2 * k, pairs)


def two_chains_poset(a, b, cross="none"):
    """Two chains; cross='stair' adds a_i < b_i and b_i < a_{i+1}."""
    pairs = [(i, i + 1) for i in range(a - 1)] + [(a + i, a + i + 1) for i in range(b - 1)]
    if cross == "stair":
        for i in range(min(a, b)):
            pairs.append((i, a + i))
            if i + 1 < a:
                pairs.append((a + i, i + 1))
    return poset_from_relations(a + b, pairs)


def vertex_cover_exact(n, edges):
    for k in range(n + 1):
        for cover in itertools.combinations(range(n), k):
            s = set(cover)
            if all(u in s or v in s for u, v in edges):
                return k
    return n
