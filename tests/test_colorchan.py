import unittest
from fractions import Fraction
from itertools import combinations

from colorchan_lab.core import (
    book,
    brute_output_count,
    brute_trace_classes,
    census,
    compare_growth,
    count_roots,
    cycle_family,
    fano_family,
    family_coeffs,
    growth_bracket,
    growth_float,
    independence_coeffs,
    isolate_first_root,
    local_search,
    matching_family,
    pairs_adjacency,
    pairs_edges,
    path_family,
    sunflower,
    sunflower_coeffs,
    top_orbits,
    trace_coeffs,
    trace_counts,
)


class TestPolynomials(unittest.TestCase):
    def test_sturm_counts_with_endpoint_roots(self):
        # (z - 1/3)(z - 1/2)
        p = (Fraction(1, 6), Fraction(-5, 6), Fraction(1))
        self.assertEqual(count_roots(p, 0, Fraction(1, 3)), 1)
        self.assertEqual(count_roots(p, 0, Fraction(1, 2)), 2)
        self.assertEqual(count_roots(p, Fraction(1, 3), Fraction(1, 2)), 1)
        self.assertEqual(count_roots(p, 0, 1), 2)

    def test_isolate_first_root(self):
        p = (Fraction(1, 6), Fraction(-5, 6), Fraction(1))
        lo, hi = isolate_first_root(p, Fraction(1, 1000))
        self.assertLess(lo, Fraction(1, 3))
        self.assertLessEqual(Fraction(1, 3), hi)
        self.assertLessEqual(hi - lo, Fraction(1, 1000))

    def test_compare_growth_equal_distinct_coeffs(self):
        # K3 and K3 + isolated letter: I = 1+3x vs (1+3x)(1+x)
        self.assertEqual(compare_growth((1, 3), (1, 4, 3)), 0)

    def test_compare_growth_exact_tie_from_census(self):
        # distinct coefficient groups in the q=7,t=3,k=3 census share
        # the exact growth rate (common root of 2z^2-5z+1)
        self.assertEqual(
            compare_growth((1, 7, 13, 9, 2), (1, 7, 12, 4)), 0
        )

    def test_compare_growth_order(self):
        star = family_coeffs(*sunflower(3, 2))
        self.assertEqual(compare_growth(star, (1, 3)), 1)  # beats triangle
        self.assertEqual(compare_growth((1, 3), star), -1)


class TestCoefficients(unittest.TestCase):
    def test_sunflower_closed_form(self):
        for t in range(2, 9):
            for k in range(2, 7):
                self.assertEqual(
                    family_coeffs(*sunflower(t, k)), sunflower_coeffs(t, k)
                )

    def test_fano_pairs_graph_complete(self):
        q, ch = fano_family()
        self.assertEqual(len(pairs_edges(q, ch)), 21)
        self.assertEqual(family_coeffs(q, ch), (1, 7))
        lo, hi = growth_bracket((1, 7))
        self.assertLessEqual(lo, 7)
        self.assertLess(7, hi + Fraction(1, 10**9))

    def test_isolated_letter_irrelevant(self):
        q, ch = sunflower(3, 3)
        base = family_coeffs(q, ch)
        with_iso = family_coeffs(q + 1, ch)
        self.assertEqual(compare_growth(base, with_iso), 0)
        self.assertEqual(trace_coeffs(q + 1, ch), trace_coeffs(q, ch))

    def test_redundant_channel_irrelevant(self):
        # a channel whose pairs are already covered changes nothing
        q, ch = sunflower(3, 3)
        base = family_coeffs(q, ch)
        extended = family_coeffs(q, ch + [ch[0]])
        self.assertEqual(base, extended)

    def test_same_pairs_graph_same_growth(self):
        # capacity depends only on the covered pairs, not on how the
        # channels realise them
        fam_a = [(0, 1, 2), (0, 3, 4), (0, 5, 6)]
        fam_b = [(0, 1, 2), (0, 1, 3), (0, 4, 5), (0, 6, 1)]
        # not the same pairs graph in general; use a covered-pair split:
        fam_c = [(0, 1), (0, 2), (1, 2), (0, 3)]
        fam_d = [(0, 1, 2), (0, 3)]
        self.assertEqual(family_coeffs(4, fam_c), family_coeffs(4, fam_d))
        self.assertNotEqual(family_coeffs(7, fam_a), family_coeffs(7, fam_b))


class TestTraceCounts(unittest.TestCase):
    def check_family(self, q, ch, n_max=7):
        coeffs = trace_coeffs(q, ch)
        counts = trace_counts(coeffs, n_max)
        for n in range(n_max + 1):
            self.assertEqual(counts[n], brute_output_count(q, ch, n))

    def test_sunflower_outputs(self):
        self.check_family(*sunflower(3, 3))

    def test_cycle_outputs(self):
        self.check_family(*cycle_family(5))

    def test_book_outputs(self):
        self.check_family(*book(3, 3, 2))

    def test_matching_outputs(self):
        self.check_family(*matching_family(3))

    def test_trace_classes_equal_outputs(self):
        q, ch = cycle_family(5)
        coeffs = trace_coeffs(q, ch)
        for n in range(7):
            self.assertEqual(
                brute_trace_classes(q, ch, n), trace_counts(coeffs, n)[n]
            )

    def test_unused_letter_deleted(self):
        q, ch = sunflower(2, 3)
        # Alphabet with one extra letter that no channel passes: the
        # full independence coefficients (isolated vertex included)
        # count outputs over the whole alphabet -- the extra letter
        # only ever produces shorter projections -- while the
        # restricted coefficients count sequences over used letters.
        full = trace_counts(family_coeffs(q + 1, ch), 6)
        restricted = trace_counts(trace_coeffs(q + 1, ch), 6)
        for n in range(7):
            self.assertEqual(full[n], brute_output_count(q + 1, ch, n))
            self.assertEqual(full[n], sum(restricted[: n + 1]))


class TestCensus(unittest.TestCase):
    def test_t3_k2_star_unique_optimal(self):
        ranked, orbits = top_orbits(4, 3, 2)
        self.assertEqual(ranked[0][1], 4)
        self.assertEqual(len(orbits), 1)
        self.assertEqual(list(orbits.values()), [4])

    def test_t3_k3_sunflower_unique_optimal(self):
        ranked, orbits = top_orbits(7, 3, 3)
        self.assertEqual(ranked[0][1], 105)
        self.assertEqual(len(orbits), 1)
        self.assertEqual(list(orbits.values()), [105])
        self.assertEqual(ranked[0][0], sunflower_coeffs(3, 3))

    def test_t3_k3_small_alphabet(self):
        # q=6: triangle-core family wins; q=5: (012)(013)(234) type
        ranked6 = census(6, 3, 3)
        self.assertEqual(ranked6[0][1], 120)
        self.assertAlmostEqual(growth_float(ranked6[0][0]), 4.791288, places=5)
        ranked5 = census(5, 3, 3)
        self.assertEqual(ranked5[0][1], 30)
        self.assertAlmostEqual(growth_float(ranked5[0][0]), 4.561553, places=5)

    def test_t4_k3_q6_pairwise_intersecting(self):
        ranked, orbits = top_orbits(6, 4, 3)
        self.assertEqual(ranked[0][1], 30)
        self.assertEqual(len(orbits), 1)
        # lambda = 3 + sqrt(6)
        self.assertAlmostEqual(growth_float(ranked[0][0]), 3 + 6**0.5, places=9)

    def test_t3_k4_q6_complete_pairs(self):
        ranked = census(6, 3, 4)
        self.assertEqual(ranked[0][0], (1, 6))  # pairs graph K6, lambda=6
        self.assertEqual(ranked[0][1], 15)

    def test_k2_star_optimal_t4_t5(self):
        for t in (4, 5):
            ranked = census(t + 1, t, 2)
            self.assertEqual(ranked[0][1], t + 1)  # choice of centre only
            self.assertEqual(ranked[0][0], sunflower_coeffs(t, 2))


class TestStructured(unittest.TestCase):
    def test_sunflower_exact_values(self):
        # lambda(sunflower t=2,k=3) = 4 and (t=3,k=5) = 8 exactly:
        # I(-z) = -z + (1-(k-1)z)^t vanishes at z = 1/4 resp. 1/8
        from colorchan_lab.core import alternating_poly, poly_eval

        self.assertEqual(
            poly_eval(alternating_poly(sunflower_coeffs(2, 3)), Fraction(1, 4)),
            0,
        )
        self.assertEqual(
            poly_eval(alternating_poly(sunflower_coeffs(3, 5)), Fraction(1, 8)),
            0,
        )

    def test_sunflower_beats_book_and_cycle(self):
        for t, k in [(4, 3), (6, 3), (4, 4)]:
            sun = family_coeffs(*sunflower(t, k))
            bk = family_coeffs(*book(t, k, 2))
            self.assertEqual(compare_growth(sun, bk), 1)

    def test_cycle_growth_increasing_to_four(self):
        vals = [
            growth_float(family_coeffs(*cycle_family(q)))
            for q in (3, 4, 5, 6, 8, 10, 15, 20)
        ]
        self.assertTrue(all(a < b for a, b in zip(vals, vals[1:])))
        self.assertLess(vals[-1], 4.0)
        self.assertGreater(vals[-1], 3.97)

    def test_cycle_coeffs_formula(self):
        from colorchan_lab.core import cycle_coeffs, path_coeffs

        for q in range(3, 13):
            self.assertEqual(cycle_coeffs(q), family_coeffs(*cycle_family(q)))
            self.assertEqual(path_coeffs(q), family_coeffs(*path_family(q)))

    def test_path_and_matching(self):
        # matching of t edges: I = (1+2x)^t, lambda = 2 exactly
        self.assertEqual(
            compare_growth(family_coeffs(*matching_family(4)), (1, 2)), 0
        )
        self.assertGreater(
            growth_float(family_coeffs(*path_family(8))),
            growth_float(family_coeffs(*matching_family(4))),
        )

    def test_sunflower_local_optimum_single_moves(self):
        # every single-letter move away from the sunflower is strictly
        # worse (exact comparison), t=3..5, k=3
        for t, k in [(3, 3), (4, 3), (5, 3)]:
            q, ch = sunflower(t, k)
            base = family_coeffs(q, ch)
            for i in range(t):
                for j in range(k):
                    for new in range(q):
                        if new in ch[i]:
                            continue
                        cand = list(ch)
                        chan = list(ch[i])
                        chan[j] = new
                        cand[i] = tuple(sorted(chan))
                        self.assertEqual(
                            compare_growth(family_coeffs(q, cand), base), -1
                        )

    def test_local_search_never_beats_sunflower(self):
        for t, k in [(4, 3), (6, 3), (4, 4)]:
            q, _ = sunflower(t, k)
            best_val, best_ch = local_search(t, k, q, iters=800, seed=3)
            sun = sunflower_coeffs(t, k)
            self.assertLessEqual(
                compare_growth(family_coeffs(q, best_ch), sun), 0
            )


class TestIndependenceDP(unittest.TestCase):
    def test_subset_dp_matches_recursion(self):
        # q <= 10 uses subset DP; compare against brute-force subsets
        q, ch = book(4, 4, 2)
        adj = pairs_adjacency(q, ch)
        coeffs = independence_coeffs(q, adj)
        brute = [0] * (q + 1)
        for mask in range(1 << q):
            verts = [v for v in range(q) if mask >> v & 1]
            if all(not (adj[a] >> b & 1) for a, b in combinations(verts, 2)):
                brute[len(verts)] += 1
        while len(brute) > 1 and brute[-1] == 0:
            brute.pop()
        self.assertEqual(coeffs, tuple(brute))


if __name__ == "__main__":
    unittest.main()
