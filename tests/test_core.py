import random
import unittest

from jump_lab.core import (
    canonical_cells, chains_to_extension, convex_chain_family_weight,
    count_linear_extensions, crown_poset, exact_jump_number,
    brute_jump_number, greedy_bump, grid_points, guillotine_extension,
    guillotine_partition, has_induced_2plus2, heuristic_best,
    is_linear_extension, jumps_of, local_search, min_chain_partition,
    poset_from_cells, poset_from_intervals, poset_from_points,
    poset_from_relations, random_extension, random_intervals,
    random_points, rho_exact, tableau_components, three_copy_approx,
    two_chains_poset, unused_rows, vertex_cover_exact,
)


class TestOracles(unittest.TestCase):
    def test_chain_and_antichain(self):
        chain = poset_from_points([(float(i), float(i)) for i in range(6)])
        self.assertEqual(exact_jump_number(chain)[0], 0)
        anti = poset_from_points([(float(i), float(5 - i)) for i in range(6)])
        self.assertEqual(exact_jump_number(anti)[0], 5)

    def test_dp_matches_brute(self):
        rng = random.Random(7)
        for _ in range(30):
            pts = random_points(7, rng.choice([0, 0.3, 1.0]), rng)
            p = poset_from_points(pts)
            self.assertEqual(exact_jump_number(p)[0], brute_jump_number(p))

    def test_optimal_order_is_extension(self):
        rng = random.Random(3)
        for _ in range(20):
            p = poset_from_points(random_points(10, 0.3, rng))
            j, order, _ = exact_jump_number(p)
            self.assertTrue(is_linear_extension(p, order))
            self.assertEqual(jumps_of(p, order), j)

    def test_grid_jump_number(self):
        for a, b in ((3, 3), (3, 4), (4, 4), (2, 6)):
            p = poset_from_points(grid_points(a, b))
            self.assertEqual(exact_jump_number(p)[0], min(a, b) - 1)

    def test_crown_jump_number(self):
        for k in (3, 4, 5):
            self.assertEqual(exact_jump_number(crown_poset(k))[0], 2 * k - 3)

    def test_two_chains(self):
        self.assertEqual(exact_jump_number(two_chains_poset(6, 6))[0], 1)
        self.assertEqual(exact_jump_number(two_chains_poset(6, 6, "stair"))[0], 0)

    def test_count_extensions(self):
        anti = poset_from_points([(float(i), float(3 - i)) for i in range(4)])
        self.assertEqual(count_linear_extensions(anti), 24)
        chain = poset_from_points([(float(i), float(i)) for i in range(4)])
        self.assertEqual(count_linear_extensions(chain), 1)


class TestRhoAndGuillotine(unittest.TestCase):
    def test_rho_equals_j_plus_1(self):
        rng = random.Random(11)
        for _ in range(40):
            pts = random_points(10, rng.choice([0, 0.2, 0.6]), rng)
            j = exact_jump_number(poset_from_points(pts))[0]
            self.assertEqual(rho_exact(pts), j + 1)

    def test_ceroi_weight(self):
        rng = random.Random(13)
        for _ in range(25):
            pts = random_points(9, 0.2, rng)
            j = exact_jump_number(poset_from_points(pts))[0]
            self.assertEqual(convex_chain_family_weight(pts), 9 - 1 - j)

    def test_guillotine_bounds(self):
        rng = random.Random(17)
        for _ in range(40):
            pts = random_points(11, rng.choice([0, 0.3]), rng)
            rho = rho_exact(pts)
            cost, leaves, _ = guillotine_partition(pts)
            self.assertGreaterEqual(cost, rho)
            self.assertLessEqual(cost, 3 * rho)
            self.assertEqual(sorted(i for leaf in leaves for i in leaf),
                             list(range(11)))

    def test_guillotine_extension_valid(self):
        rng = random.Random(19)
        for _ in range(25):
            pts = random_points(12, 0.3, rng)
            cost, leaves, _ = guillotine_partition(pts)
            ext = chains_to_extension(pts, leaves)
            p = poset_from_points(pts)
            self.assertTrue(is_linear_extension(p, ext))
            self.assertLessEqual(jumps_of(p, ext), cost - 1)

    def test_three_copy_factor_3(self):
        rng = random.Random(23)
        for _ in range(15):
            pts = random_points(8, rng.choice([0, 0.3, 1.0]), rng)
            j = exact_jump_number(poset_from_points(pts))[0]
            approx, _, _ = three_copy_approx(pts)
            self.assertGreaterEqual(approx, j)
            self.assertLessEqual(approx, 3 * j if j else 0)

    def test_width_le_rho(self):
        rng = random.Random(29)
        for _ in range(25):
            pts = random_points(11, 0.2, rng)
            width = len(min_chain_partition(poset_from_points(pts)))
            self.assertLessEqual(width, rho_exact(pts))


class TestTableau(unittest.TestCase):
    def test_lemma1_identity(self):
        rng = random.Random(31)
        for _ in range(30):
            iv = random_intervals(11, rng.choice([0.2, 0.5, 1.0]), rng)
            p = poset_from_intervals(iv)
            cells, e = canonical_cells(p)
            self.assertEqual(poset_from_cells(cells).pred, p.pred)
            for _ in range(5):
                order = random_extension(p, rng)
                u = unused_rows(cells, e, order)
                self.assertEqual(jumps_of(p, order), 11 - e + len(u))

    def test_interval_orders_are_2plus2_free(self):
        rng = random.Random(37)
        for _ in range(20):
            p = poset_from_intervals(random_intervals(10, 0.4, rng))
            self.assertFalse(has_induced_2plus2(p))

    def test_components_sane(self):
        rng = random.Random(41)
        for _ in range(20):
            p = poset_from_intervals(random_intervals(12, 0.5, rng))
            cells, e = canonical_cells(p)
            comps, unsat = tableau_components(cells, e)
            self.assertGreaterEqual(comps, unsat)
            self.assertGreaterEqual(unsat, 0)


class TestHeuristics(unittest.TestCase):
    def test_greedy_and_local_search_valid(self):
        rng = random.Random(43)
        for _ in range(20):
            p = poset_from_points(random_points(12, 0.3, rng))
            j = exact_jump_number(p)[0]
            for tie in ("min_succ", "max_succ", "min_pred", "max_pred", "random"):
                order = greedy_bump(p, tie, rng)
                self.assertTrue(is_linear_extension(p, order))
                self.assertGreaterEqual(jumps_of(p, order), j)
            order, lj = local_search(p, random_extension(p, rng))
            self.assertTrue(is_linear_extension(p, order))
            self.assertGreaterEqual(lj, j)

    def test_heuristic_near_optimal(self):
        rng = random.Random(47)
        gaps = []
        for _ in range(15):
            p = poset_from_points(random_points(12, 0.2, rng))
            gaps.append(heuristic_best(p, rng, restarts=30)
                        - exact_jump_number(p)[0])
        self.assertLessEqual(max(gaps), 1)

    def test_sort_by_x_is_extension(self):
        rng = random.Random(53)
        pts = random_points(12, 0.0, rng)
        p = poset_from_points(pts)
        self.assertTrue(is_linear_extension(
            p, sorted(range(12), key=lambda i: pts[i][0])))
        self.assertTrue(is_linear_extension(
            p, sorted(range(12), key=lambda i: pts[i][1])))


class TestReductionArithmetic(unittest.TestCase):
    def test_vertex_cover_cube(self):
        edges = [(i, i ^ (1 << b)) for i in range(8) for b in range(3)
                 if i < i ^ (1 << b)]
        self.assertEqual(vertex_cover_exact(8, edges), 4)

    def test_relations_closure(self):
        p = poset_from_relations(4, [(0, 1), (1, 2), (0, 3)])
        self.assertTrue(p.comparable(0, 2))
        self.assertFalse(p.comparable(2, 3))


if __name__ == "__main__":
    unittest.main()
