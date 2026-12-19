"""Benchmarks for jump-lab.  Run: python3 benchmarks/bench_jump.py
Each table prints exact-oracle numbers next to the paper's guarantees
(Soto & Telha, arXiv:2612.29080): rho = J+1 (Ceroi), rho <= rho_g <=
3*rho (Theorem 5), three-copy factor 3 for J (Corollary 1), tableau
identity jumps = N-e+|U_row| (Lemma 1), reduction J = 3n/2+2+VC(G)
on N = 11n/2+6 elements (Theorem 2; gadget itself not reimplemented).
"""
import os
import random
import statistics as st
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from jump_lab.core import *  # noqa: E402,F403


def mean(xs):
    return sum(xs) / len(xs)


def table1_corr_sweep():
    print("\n== 1. Random 2D points n=12, correlation sweep (40 instances each) ==")
    print("corr   J    width rho  rho_g  greedy  sortx sorty  randExt  heur  J/(n-1)")
    rng = random.Random(101)
    for corr in (0.0, 0.1, 0.2, 0.4, 0.8, 1.6):
        rows = []
        for _ in range(40):
            pts = random_points(12, corr, rng)
            p = poset_from_points(pts)
            j = exact_jump_number(p)[0]
            rows.append((
                j, len(min_chain_partition(p)), rho_exact(pts),
                guillotine_partition(pts)[0],
                jumps_of(p, greedy_bump(p, "min_succ", rng)),
                jumps_of(p, sorted(range(12), key=lambda i: pts[i][0])),
                jumps_of(p, sorted(range(12), key=lambda i: pts[i][1])),
                mean([jumps_of(p, random_extension(p, rng)) for _ in range(20)]),
                heuristic_best(p, rng, restarts=15),
            ))
        m = [mean([r[k] for r in rows]) for k in range(9)]
        print(f"{corr:<5} {m[0]:.2f}  {m[1]:.2f}  {m[2]:.2f} {m[3]:.2f}   {m[4]:.2f}   "
              f"{m[5]:.2f}  {m[6]:.2f}   {m[7]:.2f}    {m[8]:.2f}  {m[0]/11:.2f}")


def table2_guillotine_gap():
    print("\n== 2. Guillotine gap rho_g - rho on random permutations ==")
    rng = random.Random(202)
    for n in (8, 10, 12):
        gaps, ratios, jr = [], [], []
        for _ in range(200):
            pts = random_points(n, 0.0, rng)
            rho = rho_exact(pts)
            rg = guillotine_partition(pts)[0]
            gaps.append(rg - rho)
            ratios.append(rg / rho)
            j = rho - 1
            if j > 0:
                jr.append((rg - 1) / j)
        hist = {g: gaps.count(g) for g in sorted(set(gaps))}
        print(f"n={n}: gap hist {hist}  mean rho_g/rho={mean(ratios):.3f} "
              f"max={max(ratios):.3f}  mean (rho_g-1)/J={mean(jr):.3f} max={max(jr):.3f}")


def table3_adversarial():
    print("\n== 3. Adversarial hill-climbing for rho_g - rho (permutation swaps) ==")
    rng = random.Random(303)
    for n, restarts, steps in ((10, 12, 250), (12, 8, 200)):
        best = (0, None, None, None)
        found = 0
        for _ in range(restarts):
            perm = list(range(n))
            rng.shuffle(perm)

            def gap(pm):
                pts = [(float(i), float(pm[i])) for i in range(n)]
                return guillotine_partition(pts)[0] - rho_exact(pts)

            cur = gap(perm)
            for _ in range(steps):
                i, j = rng.sample(range(n), 2)
                perm[i], perm[j] = perm[j], perm[i]
                s = gap(perm)
                if s >= cur:
                    cur = s
                else:
                    perm[i], perm[j] = perm[j], perm[i]
            if cur > 0:
                found += 1
            if cur > best[0]:
                pts = [(float(i), float(perm[i])) for i in range(n)]
                best = (cur, tuple(perm), rho_exact(pts), guillotine_partition(pts)[0])
        print(f"n={n}: restarts ending gap>0: {found}/{restarts}; best gap={best[0]} "
              f"rho={best[2]} rho_g={best[3]} perm={best[1]}")


def table4_three_copy():
    print("\n== 4. One copy (<=3J+2) vs three copies (<=3J), n=8 ==")
    rng = random.Random(404)
    for corr in (0.0, 0.3, 1.0):
        rows = []
        for _ in range(25):
            pts = random_points(8, corr, rng)
            j = exact_jump_number(poset_from_points(pts))[0]
            one = guillotine_extension(pts)[0]
            three = three_copy_approx(pts)[0]
            rows.append((j, one, three))
        print(f"corr={corr}: mean J={mean([r[0] for r in rows]):.2f} "
              f"one-copy={mean([r[1] for r in rows]):.2f} (max excess "
              f"{max(r[1]-r[0] for r in rows)}) three-copy={mean([r[2] for r in rows]):.2f} "
              f"(max excess {max(r[2]-r[0] for r in rows)}); "
              f"one-copy > 3J in {sum(1 for r in rows if r[1] > 3*r[0])}/25, "
              f"three-copy > 3J in {sum(1 for r in rows if r[2] > 3*r[0])}/25")


def table5_identities():
    print("\n== 5. Identity checks: rho=J+1, Ceroi weight=N-1-J, Lemma 1 ==")
    rng = random.Random(505)
    ok_rho = ok_ceroi = tot = 0
    for _ in range(120):
        pts = random_points(10, rng.choice([0, 0.2, 0.6]), rng)
        j = exact_jump_number(poset_from_points(pts))[0]
        ok_rho += rho_exact(pts) == j + 1
        ok_ceroi += convex_chain_family_weight(pts) == 9 - j
        tot += 1
    ok_lem = tot_lem = 0
    for _ in range(60):
        p = poset_from_intervals(random_intervals(11, rng.choice([0.2, 0.5, 1.0]), rng))
        cells, e = canonical_cells(p)
        for _ in range(10):
            order = random_extension(p, rng)
            ok_lem += jumps_of(p, order) == 11 - e + len(unused_rows(cells, e, order))
            tot_lem += 1
    print(f"rho=J+1: {ok_rho}/{tot}; Ceroi weight: {ok_ceroi}/{tot}; "
          f"Lemma 1 jumps=N-e+|U_row|: {ok_lem}/{tot_lem}")


def table6_width_vs_rho():
    print("\n== 6. Dilworth width vs rho (price of disjoint boxes), n=12 ==")
    rng = random.Random(606)
    for corr in (0.0, 0.2, 0.5):
        gaps, wr, rr = [], [], []
        for _ in range(40):
            pts = random_points(12, corr, rng)
            w = len(min_chain_partition(poset_from_points(pts)))
            rho = rho_exact(pts)
            gaps.append(rho - w)
            wr.append(w)
            rr.append(rho)
        print(f"corr={corr}: mean width={mean(wr):.2f} rho={mean(rr):.2f} "
              f"gap mean={mean(gaps):.2f} max={max(gaps)} "
              f"gap>0 in {sum(1 for g in gaps if g > 0)}/40")


def table7_intervals():
    print("\n== 7. Interval orders n=14, interval width sweep (40 each) ==")
    print("width   e    N-e   J    J-(N-e)  unsat  greedy heur  greedy/J")
    rng = random.Random(707)
    for width in (0.1, 0.25, 0.5, 1.0, 2.0):
        rows = []
        for _ in range(40):
            p = poset_from_intervals(random_intervals(14, width, rng))
            cells, e = canonical_cells(p)
            j = exact_jump_number(p)[0]
            _, unsat = tableau_components(cells, e)
            rows.append((e, 14 - e, j, j - (14 - e), unsat,
                         jumps_of(p, greedy_bump(p, "min_succ", rng)),
                         heuristic_best(p, rng, restarts=10)))
        m = [mean([r[k] for r in rows]) for k in range(7)]
        ratio = mean([r[5] / r[2] for r in rows if r[2] > 0]) if any(r[2] for r in rows) else float("nan")
        print(f"{width:<6} {m[0]:.1f}  {m[1]:.2f}  {m[2]:.2f}   {m[3]:.2f}     {m[4]:.2f}   "
              f"{m[5]:.2f}  {m[6]:.2f}   {ratio:.3f}")


def table8_unused_rows():
    print("\n== 8. |U_row|: optimal vs random extension (interval orders n=12) ==")
    rng = random.Random(808)
    for width in (0.25, 0.5, 1.0):
        opt, rnd = [], []
        for _ in range(40):
            p = poset_from_intervals(random_intervals(12, width, rng))
            cells, e = canonical_cells(p)
            _, order, _ = exact_jump_number(p)
            opt.append(len(unused_rows(cells, e, order)))
            rnd.append(mean([len(unused_rows(cells, e, random_extension(p, rng)))
                             for _ in range(20)]))
        print(f"width={width}: mean |U| optimal={mean(opt):.2f} random={mean(rnd):.2f}")


def table9_structured():
    print("\n== 9. Structured families ==")
    rng = random.Random(909)
    cases = []
    cases.append(("chain n=12", poset_from_points([(float(i), float(i)) for i in range(12)])))
    cases.append(("antichain n=12", poset_from_points([(float(i), float(11 - i)) for i in range(12)])))
    for a, b in ((3, 5), (4, 4)):
        cases.append((f"grid {a}x{b}", poset_from_points(grid_points(a, b))))
    for k in (4, 6, 8):
        cases.append((f"crown k={k}", crown_poset(k)))
    cases.append(("two chains 7+7", two_chains_poset(7, 7)))
    cases.append(("two chains stair 7+7", two_chains_poset(7, 7, "stair")))
    for name, p in cases:
        j, _, nopt = exact_jump_number(p)
        print(f"{name:<22} n={p.n:<3} J={j:<3} width={len(min_chain_partition(p)):<3} "
              f"height={p.height():<3} greedy={jumps_of(p, greedy_bump(p, 'min_succ', rng)):<3} "
              f"heur={heuristic_best(p, rng, restarts=10):<3} #opt={nopt}")


def table10_height2():
    print("\n== 10. Height-2 posets (poly-time class in 2D): heuristic exactness ==")
    rng = random.Random(1010)
    for density in (0.2, 0.4, 0.7):
        exact_g = exact_h = tot = 0
        gap_g = []
        for _ in range(40):
            pairs = [(i, 7 + j) for i in range(7) for j in range(7)
                     if rng.random() < density]
            p = poset_from_relations(14, pairs)
            j = exact_jump_number(p)[0]
            g = jumps_of(p, greedy_bump(p, "min_succ", rng))
            exact_g += g == j
            gap_g.append(g - j)
            exact_h += heuristic_best(p, rng, restarts=10) == j
            tot += 1
        print(f"density={density}: greedy exact {exact_g}/{tot} (mean gap "
              f"{mean(gap_g):.2f}, max {max(gap_g)}), heur exact {exact_h}/{tot}")


def table11_2d_interval():
    print("\n== 11. How often is a random 2D order an interval order? ==")
    rng = random.Random(1111)
    for n in (6, 8, 10, 12):
        for corr in (0.0, 0.5):
            free = 0
            js = []
            for _ in range(100):
                p = poset_from_points(random_points(n, corr, rng))
                if not has_induced_2plus2(p):
                    free += 1
                    js.append(exact_jump_number(p)[0])
            print(f"n={n} corr={corr}: 2+2-free {free}/100"
                  + (f", mean J there {mean(js):.2f}" if js else ""))


def table12_scaling():
    print("\n== 12. Scaling: guillotine DP states/time, exact DP time ==")
    rng = random.Random(1212)
    for n in (16, 24, 32, 48, 64):
        pts = random_points(n, 0.3, rng)
        t = time.time()
        cost, _, states = guillotine_partition(pts)
        print(f"guillotine n={n}: rho_g={cost} states={states} "
              f"({states / n ** 2:.1f}/n^2) {time.time() - t:.2f}s")
    for n in (10, 12, 14, 16):
        p = poset_from_points(random_points(n, 0.3, rng))
        t = time.time()
        j = exact_jump_number(p)[0]
        print(f"exact DP n={n}: J={j} {time.time() - t:.2f}s")


def table13_optimal_share():
    print("\n== 13. Share of optimal extensions among all extensions, n=10 ==")
    rng = random.Random(1313)
    for corr in (0.0, 0.3, 1.0):
        shares, counts = [], []
        for _ in range(30):
            p = poset_from_points(random_points(10, corr, rng))
            _, _, nopt = exact_jump_number(p)
            total = count_linear_extensions(p)
            shares.append(nopt / total)
            counts.append(total)
        print(f"corr={corr}: mean #extensions={mean(counts):.0f} "
              f"mean optimal share={mean(shares):.4f} median={st.median(shares):.4f}")


def table14_ablation():
    print("\n== 14. Heuristic ablation, random permutations n=13 (40 instances) ==")
    rng = random.Random(1414)
    names = ["greedy min_succ", "greedy max_succ", "greedy+LS",
             "random+LS x1", "random+LS x20", "heur (all)"]
    gaps = {name: [] for name in names}
    for _ in range(40):
        p = poset_from_points(random_points(13, 0.0, rng))
        j = exact_jump_number(p)[0]
        gaps["greedy min_succ"].append(jumps_of(p, greedy_bump(p, "min_succ", rng)) - j)
        gaps["greedy max_succ"].append(jumps_of(p, greedy_bump(p, "max_succ", rng)) - j)
        gaps["greedy+LS"].append(local_search(p, greedy_bump(p, "min_succ", rng))[1] - j)
        gaps["random+LS x1"].append(local_search(p, random_extension(p, rng))[1] - j)
        gaps["random+LS x20"].append(
            min(local_search(p, random_extension(p, rng))[1] for _ in range(20)) - j)
        gaps["heur (all)"].append(heuristic_best(p, rng, restarts=20) - j)
    for name in names:
        g = gaps[name]
        print(f"{name:<16} mean gap={mean(g):.2f} max={max(g)} exact={sum(1 for x in g if x == 0)}/40")


def table15_reduction():
    print("\n== 15. Reduction arithmetic (Thm 2): N=11n/2+6, J=3n/2+2+VC(G) ==")
    graphs = {}
    graphs["triangular prism n=6"] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
                                          (0, 3), (1, 4), (2, 5)])
    graphs["cube Q3 n=8"] = (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3)
                                 if i < i ^ (1 << b)])
    # Wagner / Mobius ladder M8 is cubic Hamiltonian planar? use prism over square = cube;
    # utility: hexagonal prism n=12
    n = 12
    edges = [(i, (i + 1) % 6) for i in range(6)] + [(6 + i, 6 + (i + 1) % 6) for i in range(6)] \
        + [(i, 6 + i) for i in range(6)]
    graphs["hexagonal prism n=12"] = (n, edges)
    for name, (n, edges) in graphs.items():
        vc = vertex_cover_exact(n, edges)
        big_n = 11 * n // 2 + 6
        j = 3 * n // 2 + 2 + vc
        print(f"{name}: VC={vc} -> N={big_n} J={j} J/N={j / big_n:.3f} "
              f"(VC share of J: {vc / j:.1%})")


def table16_bumps():
    print("\n== 16. Bumps: e-1 ceiling vs achieved (interval orders n=14) ==")
    rng = random.Random(1616)
    for width in (0.1, 0.5, 2.0):
        ceil_, bumps = [], []
        for _ in range(40):
            p = poset_from_intervals(random_intervals(14, width, rng))
            _, e = canonical_cells(p)
            j = exact_jump_number(p)[0]
            ceil_.append(e - 1)
            bumps.append(13 - j)
        print(f"width={width}: mean e-1={mean(ceil_):.2f} mean max bumps="
              f"{mean(bumps):.2f} shortfall={mean(ceil_) - mean(bumps):.2f}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1_corr_sweep, table2_guillotine_gap, table3_adversarial,
               table4_three_copy, table5_identities, table6_width_vs_rho,
               table7_intervals, table8_unused_rows, table9_structured,
               table10_height2, table11_2d_interval, table12_scaling,
               table13_optimal_share, table14_ablation, table15_reduction,
               table16_bumps):
        fn()
    print(f"\ntotal {time.time() - t0:.1f}s")
