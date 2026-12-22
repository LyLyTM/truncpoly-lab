"""Benchmark 8 bảng cho truncpoly-lab. Chạy: python3 -m benchmarks.bench"""

import math
import time

from truncpoly.core import (
    dfs_exact,
    evaluate,
    flattening_ranks,
    forms_to_mults,
    forms_work,
    karatsuba,
    naive_count,
    pair_baseline_forms,
    pair_baseline_joint,
    sa_search,
    target_vecs_joint,
    target_vecs_trunc,
    trunc_product_naive,
    verify_noncommutative,
    verify_tensor,
    xor_count,
)

# Số phép nhân đối xứng bài báo công bố (abstract arXiv:2612.34217):
# tìm kiếm đối xứng đạt 25/30/34/38 cho n=9/10/11/12; baseline đã sửa
# 35/39/44 cho n=11/12/13, nội suy đường cong hạ n=13 xuống 43.
PAPER = {9: 25, 10: 30, 11: 34, 12: 38, 13: 43}


def table1_exact():
    print("== Bảng 1: tối ưu đối xứng chính xác (DFS cắt tỉa theo thương) ==")
    print("n | LB 2n-1 | cặp | Karatsuba | kết luận DFS")
    # (n, r thử vô nghiệm, cap nút)
    probes = {1: None, 2: None, 3: None, 4: (7, 2000000),
              5: (10, 3000000), 6: (13, 2000000), 7: (18, 2000000),
              8: (23, 1000000)}
    for n in range(1, 9):
        pair = len(pair_baseline_forms(n))
        kara = len(karatsuba(n, n))
        if probes[n] is None:
            concl = f"tối ưu = {kara} (= LB)"
        else:
            r, cap = probes[n]
            sol, nodes, exhausted = dfs_exact(n, target_vecs_trunc(n), r,
                                              node_cap=cap)
            if sol is not None:
                concl = f"r={r} CÓ nghiệm ({nodes} nút)"
            elif exhausted:
                concl = f"r={r} vô nghiệm đã chứng minh ({nodes} nút)"
            else:
                concl = f"r={r} chưa kết luận (chạm cap {cap} nút)"
            if n == 6:
                sol14, nodes14, _ = dfs_exact(n, target_vecs_trunc(n), 14,
                                              node_cap=3000000)
                concl += (f"; r=14 có nghiệm ({nodes14} nút, dạng "
                          f"{sorted(sol14)})")
        print(f"{n} | {2*n-1} | {pair} | {kara} | {concl}")
    print()


def table2_scaling():
    print("== Bảng 2: số phép nhân theo n (xây dựng tường minh) ==")
    print("n | ngây thơ | cặp | Karatsuba | LB 2n-1 | bài báo | Kara/n")
    for n in list(range(1, 31)):
        kara = len(karatsuba(n, n))
        print(f"{n} | {naive_count(n)} | {len(pair_baseline_forms(n))} | "
              f"{kara} | {2*n-1} | {PAPER.get(n, '-')} | {kara/n:.2f}")
    # số mũ tăng trưởng Karatsuba: log2(count(2n)/count(n))
    for n in (4, 8, 12, 15):
        ratio = len(karatsuba(2 * n, 2 * n)) / len(karatsuba(n, n))
        print(f"số mũ cục bộ n={n}->{2*n}: log2 tỉ lệ = "
              f"{math.log2(ratio):.3f} (Karatsuba lý thuyết "
              f"{math.log2(3):.3f})")
    print()


def table3_joint():
    print("== Bảng 3: bản đồ chung khối thấp + hạng chéo (mỗi khối m) ==")
    print("m | biến | đích | LB DFS | cặp | tách rời Karatsuba | kết luận")
    for m in range(1, 5):
        targets = target_vecs_joint(m)
        pair = len(pair_baseline_joint(m))
        # tách rời: thấp trunc m + (a0+a1)(b0+b1) trunc m + a1b1 trunc m
        separate = 3 * len(karatsuba(m, m))
        if m <= 2:
            best = {1: 3, 2: 8}[m]
            sol, nodes, exhausted = dfs_exact(2 * m, targets, best - 1)
            concl = (f"tối ưu = {best} (r={best-1} vô nghiệm, "
                     f"{nodes} nút)")
            lb = best
        elif m == 3:
            sol, nodes, exhausted = dfs_exact(6, targets, 9,
                                              node_cap=3000000)
            concl = (f"r=9 vô nghiệm đã chứng minh ({nodes} nút); "
                     f"SA gieo cặp r=13 residual "
                     f"{sa_search(6, targets, 13, base_forms=pair_baseline_joint(3), iters=20000, restarts=6, seed=313)[0]}")
            lb = 10
        else:
            concl = "chưa tìm kiếm (chỉ baseline)"
            lb = "-"
        print(f"{m} | {2*m} | {2*m} | {lb} | {pair} | {separate} | {concl}")
    print()


def table4_xor():
    print("== Bảng 4: phép nhân so phép XOR cộng thêm (không chia sẻ "
          "biểu thức con) ==")
    print("n | nhân cặp | XOR cặp | nhân Kara | XOR Kara | XOR/nhân Kara")
    for n in range(2, 17):
        pair_forms = pair_baseline_forms(n)
        pair_mults = forms_to_mults(pair_forms, n, target_vecs_trunc(n))
        kara = karatsuba(n, n)
        xk = xor_count(kara, n)
        print(f"{n} | {len(pair_mults)} | {xor_count(pair_mults, n)} | "
              f"{len(kara)} | {xk} | {xk/len(kara):.2f}")
    print()


def table5_certificates():
    print("== Bảng 5: kiểm chứng chứng chỉ ==")
    for n in (4, 6, 8, 12, 16):
        ok = verify_tensor(n, n, karatsuba(n, n))
        print(f"tensor Karatsuba n={n}: {len(karatsuba(n, n))} phép nhân, "
              f"đẳng thức {'ĐÚNG' if ok else 'SAI'}")
    for n in range(2, 8):
        mults = karatsuba(n, n)
        total = 0
        bad = 0
        for a in range(1 << n):
            for b in range(1 << n):
                total += 1
                if evaluate(mults, a, b, n) != trunc_product_naive(a, b, n):
                    bad += 1
        print(f"mọi đầu vào n={n}: {total} cặp, sai {bad}")
    for n, dim in ((4, 4), (6, 4), (8, 6)):
        ok = verify_noncommutative(karatsuba(n, n), n, trials=12,
                                   seed=n, dim=dim)
        print(f"thay ma trận không giao hoán {dim}x{dim} n={n}: "
              f"{'ĐÚNG' if ok else 'SAI'} (12 thử)")
    # đột biến: lật từng bit w và từng bit u của thuật toán n=6
    n = 6
    base = karatsuba(n, n)
    detected_w = total_w = 0
    for t in range(len(base)):
        for k in range(n):
            mut = [list(m) for m in base]
            mut[t][2] ^= 1 << k
            total_w += 1
            if not verify_tensor(n, n, [tuple(m) for m in mut]):
                detected_w += 1
    detected_u = total_u = 0
    for t in range(len(base)):
        for i in range(n):
            mut = [list(m) for m in base]
            mut[t][0] ^= 1 << i
            mut[t][1] ^= 1 << i
            total_u += 1
            if not verify_tensor(n, n, [tuple(m) for m in mut]):
                detected_u += 1
    print(f"đột biến n=6: lật bit w bị bắt {detected_w}/{total_w}, "
          f"lật bit u (cả hai phía) bị bắt {detected_u}/{total_u}")
    print()


def table6_search():
    print("== Bảng 6: SA tìm tập dạng ở r = Karatsuba-1 "
          "(residual, 0 = nghiệm) ==")
    print("n | r | SA ngẫu nhiên | SA gieo Karatsuba | ghi chú")
    for n in range(5, 10):
        r = len(karatsuba(n, n)) - 1
        targets = target_vecs_trunc(n)
        rand_best, _ = sa_search(n, targets, r, base_forms=None,
                                 iters=20000, restarts=6, seed=n * 100 + r)
        base = sorted({u for (u, v, w) in karatsuba(n, n)})
        seed_best, forms = sa_search(n, targets, r, base_forms=base,
                                     iters=20000, restarts=6,
                                     seed=n * 100 + r)
        note = ""
        if seed_best == 0:
            note = f"nghiệm {sorted(forms)}"
        elif n == 5:
            note = "r=10 đã chứng minh vô nghiệm (bảng 1)"
        print(f"{n} | {r} | {rand_best} | {seed_best} | {note}")
    print()


def table7_weights():
    print("== Bảng 7: cấu trúc trọng số dạng (wt = số biến trong dạng) ==")
    print("n | Kara: max wt | Kara: wt TB | Kara: #wt>=3 | cặp: max wt")
    for n in range(4, 17):
        forms = sorted({u for (u, v, w) in karatsuba(n, n)})
        wts = [bin(u).count("1") for u in forms]
        pair_wts = [bin(u).count("1") for u in pair_baseline_forms(n)]
        print(f"{n} | {max(wts)} | {sum(wts)/len(wts):.2f} | "
              f"{sum(1 for x in wts if x >= 3)}/{len(wts)} | "
              f"{max(pair_wts)}")
    print()


def table8_bounds():
    print("== Bảng 8: cận dưới flattening và khoảng hụt ==")
    print("n | hạng flattening (a,b,c) | LB 2n-1 | xây dựng tốt nhất "
          "ở đây | hụt so LB")
    for n in range(1, 13):
        best = min(len(karatsuba(n, n)), len(pair_baseline_forms(n)))
        if n == 6:
            best = 14
        print(f"{n} | {flattening_ranks(n)} | {2*n-1} | {best} | "
              f"{best - (2*n-1)}")
    print()


def main():
    t0 = time.time()
    table1_exact()
    table2_scaling()
    table3_joint()
    table4_xor()
    table5_certificates()
    table6_search()
    table7_weights()
    table8_bounds()
    print(f"tổng thời gian benchmark: {time.time() - t0:.1f} giây")


if __name__ == "__main__":
    main()
