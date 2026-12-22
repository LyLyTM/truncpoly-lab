import unittest

from truncpoly.core import (
    dfs_exact,
    evaluate,
    flattening_ranks,
    form_vec,
    forms_to_mults,
    forms_work,
    karatsuba,
    naive_count,
    pair_baseline_forms,
    pair_baseline_joint,
    residual,
    sa_search,
    target_vecs_joint,
    target_vecs_trunc,
    trunc_product_naive,
    verify_noncommutative,
    verify_tensor,
    xor_count,
)


class TestConstructions(unittest.TestCase):
    def test_karatsuba_counts_small(self):
        self.assertEqual([len(karatsuba(n, n)) for n in range(1, 10)],
                         [1, 3, 5, 8, 11, 15, 19, 24, 28])

    def test_karatsuba_tensor_identity(self):
        for n in range(1, 13):
            self.assertTrue(verify_tensor(n, n, karatsuba(n, n)), n)

    def test_karatsuba_symmetric(self):
        for n in range(1, 11):
            for (u, v, w) in karatsuba(n, n):
                self.assertEqual(u, v)

    def test_evaluate_all_inputs(self):
        for n in range(1, 7):
            mults = karatsuba(n, n)
            for a in range(1 << n):
                for b in range(1 << n):
                    self.assertEqual(evaluate(mults, a, b, n),
                                     trunc_product_naive(a, b, n))

    def test_pair_baseline_works(self):
        for n in range(1, 11):
            forms = pair_baseline_forms(n)
            self.assertTrue(forms_work(forms, n, target_vecs_trunc(n)), n)
            mults = forms_to_mults(forms, n, target_vecs_trunc(n))
            self.assertTrue(verify_tensor(n, n, mults), n)

    def test_pair_baseline_count(self):
        # n dạng đơn vị + cặp i<j, i+j<n; bằng Karatsuba tới n=8,
        # thua từ n=9 (29 so 28)
        self.assertEqual([len(pair_baseline_forms(n)) for n in range(1, 10)],
                         [1, 3, 5, 8, 11, 15, 19, 24, 29])

    def test_naive_count(self):
        self.assertEqual(naive_count(12), 78)


class TestExactSearch(unittest.TestCase):
    def test_exact_n4(self):
        sol, nodes, exhausted = dfs_exact(4, target_vecs_trunc(4), 7)
        self.assertIsNone(sol)
        self.assertTrue(exhausted)
        sol, nodes, exhausted = dfs_exact(4, target_vecs_trunc(4), 8)
        self.assertIsNotNone(sol)
        self.assertTrue(forms_work(sol, 4, target_vecs_trunc(4)))

    def test_exact_n5_eleven(self):
        sol, nodes, exhausted = dfs_exact(5, target_vecs_trunc(5), 10,
                                          node_cap=3000000)
        self.assertIsNone(sol)
        self.assertTrue(exhausted)
        sol, _, _ = dfs_exact(5, target_vecs_trunc(5), 11)
        self.assertIsNotNone(sol)

    def test_n6_fourteen_forms_exist(self):
        # một dạng trọng số 4 thay hai dạng cặp: 14 < 15 baseline
        sol, nodes, _ = dfs_exact(6, target_vecs_trunc(6), 14,
                                  node_cap=3000000)
        self.assertIsNotNone(sol)
        self.assertTrue(forms_work(sol, 6, target_vecs_trunc(6)))
        mults = forms_to_mults(sol, 6, target_vecs_trunc(6))
        self.assertTrue(verify_tensor(6, 6, mults))

    def test_joint_exact_m2(self):
        targets = target_vecs_joint(2)
        sol, _, exhausted = dfs_exact(4, targets, 7)
        self.assertIsNone(sol)
        self.assertTrue(exhausted)
        sol, _, _ = dfs_exact(4, targets, 8)
        self.assertIsNotNone(sol)
        self.assertTrue(forms_work(sol, 4, targets))

    def test_joint_pair_baseline(self):
        for m in range(1, 5):
            forms = pair_baseline_joint(m)
            self.assertTrue(forms_work(forms, 2 * m,
                                       target_vecs_joint(m)), m)
        self.assertEqual(len(pair_baseline_joint(3)), 14)

    def test_joint_m3_lower_bound(self):
        sol, nodes, exhausted = dfs_exact(6, target_vecs_joint(3), 9,
                                          node_cap=3000000)
        self.assertIsNone(sol)
        self.assertTrue(exhausted)


class TestCertificates(unittest.TestCase):
    def test_noncommutative_substitution(self):
        for n in (3, 4, 5):
            self.assertTrue(
                verify_noncommutative(karatsuba(n, n), n, trials=8,
                                      seed=n, dim=4), n)

    def test_mutation_detected(self):
        n = 5
        mults = [list(m) for m in karatsuba(n, n)]
        mults[0][2] ^= 1  # lật một bit hệ số đầu ra
        self.assertFalse(verify_tensor(n, n, [tuple(m) for m in mults]))
        mults = [list(m) for m in karatsuba(n, n)]
        mults[1][0] ^= 1  # lật một bit dạng đầu vào
        self.assertFalse(verify_tensor(n, n, [tuple(m) for m in mults]))

    def test_residual_of_known_set(self):
        forms = pair_baseline_forms(6)
        vecs = [form_vec(u, 6) for u in forms]
        self.assertEqual(residual(vecs, target_vecs_trunc(6)), 0)
        self.assertGreater(
            residual(vecs[:-3], target_vecs_trunc(6)), 0)


class TestBoundsAndCosts(unittest.TestCase):
    def test_flattening_ranks(self):
        for n in range(1, 9):
            self.assertEqual(flattening_ranks(n), (n, n, n))

    def test_xor_count_positive_and_growing(self):
        counts = [xor_count(karatsuba(n, n), n) for n in range(2, 10)]
        self.assertTrue(all(c > 0 for c in counts))
        self.assertEqual(counts, sorted(counts))

    def test_sa_seeded_finds_n6(self):
        base = sorted({u for (u, v, w) in karatsuba(6, 6)})
        best, forms = sa_search(6, target_vecs_trunc(6), 14,
                                base_forms=base, iters=20000,
                                restarts=10, seed=614)
        self.assertEqual(best, 0)
        self.assertTrue(forms_work(forms, 6, target_vecs_trunc(6)))


if __name__ == "__main__":
    unittest.main()
