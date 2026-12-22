"""Tích đa thức nhị phân cắt cụt: độ phức tạp song tuyến đối xứng trên F2.

Bài toán: c = a*b mod x^n, a và b có bậc < n trên F2. Một thuật toán
song tuyến đối xứng dùng r phép nhân dạng m_t = (u_t.a)(u_t.b) với
u_t là dạng tuyến tính trên F2^n, rồi c_k = sum_t w_{t,k} m_t.

Điểm mấu chốt dùng khắp lab: đặt M_k là ma trận đối xứng có
(M_k)_{ij} = 1 khi i+j=k (i<=j). Thuật toán đối xứng với các dạng
{u_t} tồn tại khi và chỉ khi mọi M_k nằm trong span của các ma trận
hạng-một u_t u_t^T. Vậy bài toán tối thiểu hoá số phép nhân đối xứng
là: chọn ít dạng u nhất sao cho span{u u^T} chứa không gian đích
S = span{M_0..M_{n-1}} (chiều n). Mọi kiểm chứng đều chính xác bằng
bitmask trên F2, không số thực.
"""

import math
import random
import sys
from functools import lru_cache

sys.setrecursionlimit(100000)


# ----------------------------------------------------------------------
# Biểu diễn ma trận đối xứng bằng bitmask trên các cặp i<=j
# ----------------------------------------------------------------------

@lru_cache(maxsize=None)
def pair_index(n):
    """Ánh xạ (i,j), i<=j, tới vị trí bit; chiều không gian n(n+1)/2."""
    idx = {}
    for i in range(n):
        for j in range(i, n):
            idx[(i, j)] = len(idx)
    return idx


def form_vec(u, n):
    """Bitmask của ma trận hạng-một u u^T (u là mask trên n biến)."""
    idx = pair_index(n)
    v = 0
    for i in range(n):
        if (u >> i) & 1:
            for j in range(i, n):
                if (u >> j) & 1:
                    v |= 1 << idx[(i, j)]
    return v


def target_vecs_trunc(n):
    """Các ma trận đích M_k của tích cắt cụt bậc n."""
    idx = pair_index(n)
    out = []
    for k in range(n):
        v = 0
        for i in range(n):
            j = k - i
            if i <= j < n:
                v |= 1 << idx[(i, j)]
        out.append(v)
    return out


def target_vecs_joint(m):
    """Bản đồ chung của tích tách khối: khối thấp a0b0 cắt cụt m hệ số
    thấp nhất, cộng hạng chéo a0b1 + a1b0 cắt cụt m hệ số. Biến là
    2m (khối 0: 0..m-1, khối 1: m..2m-1), đầu ra 2m ma trận đích.
    Đây là bản đồ nhỏ mà abstract arXiv:2612.34217 chèn vào nội suy
    để cải thiện cận trên ở n lớn."""
    n = 2 * m
    idx = pair_index(n)
    targets = []
    for t in range(m):  # hệ số thấp
        v = 0
        for i in range(m):
            j = t - i
            if i <= j < m:
                v |= 1 << idx[(i, j)]
        targets.append(v)
    for t in range(m):  # hạng chéo
        v = 0
        for i in range(m):
            j = t - i
            if 0 <= j < m:
                a, b = sorted((i, m + j))
                v |= 1 << idx[(a, b)]
                a, b = sorted((j, m + i))
                v |= 1 << idx[(a, b)]
        targets.append(v)
    return targets


# ----------------------------------------------------------------------
# Đại số tuyến tính trên F2 bằng bitmask
# ----------------------------------------------------------------------

def rank_of(vecs):
    basis = {}
    r = 0
    for v in vecs:
        x = v
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                r += 1
                break
    return r


def residual(vecs, targets):
    """dim(S) - dim(span(vecs) giao S) = rank(vecs+targets)-rank(vecs).
    Bằng 0 khi và chỉ khi span(vecs) chứa S."""
    basis = {}
    for v in vecs:
        x = v
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                break
    res = 0
    for v in targets:
        x = v
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                res += 1
                break
    return res


def forms_work(forms, nvars, targets):
    return residual([form_vec(u, nvars) for u in forms], targets) == 0


def forms_to_mults(forms, nvars, targets):
    """Từ tập dạng u (span chứa đích) khôi phục hệ số đầu ra w:
    trả về danh sách phép nhân (u, u, w) với w là mask trên đầu ra.
    Giải hệ tuyến tính trên F2 bằng khử Gauss có truy vết tổ hợp."""
    vecs = [form_vec(u, nvars) for u in forms]
    basis = {}  # pivot -> (vec, combo mask trên forms)
    for t, v in enumerate(vecs):
        x, combo = v, 1 << t
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b][0]
                combo ^= basis[b][1]
            else:
                basis[b] = (x, combo)
                break
    mults = [[u, u, 0] for u in forms]
    for k, target in enumerate(targets):
        x, combo = target, 0
        while x:
            b = x.bit_length() - 1
            if b not in basis:
                raise ValueError("span của forms không chứa đích")
            x ^= basis[b][0]
            combo ^= basis[b][1]
        for t in range(len(forms)):
            if (combo >> t) & 1:
                mults[t][2] |= 1 << k
    return [tuple(m) for m in mults]


# ----------------------------------------------------------------------
# Các xây dựng tường minh
# ----------------------------------------------------------------------

def pair_baseline_forms(n):
    """Dạng đơn vị e_i và dạng cặp e_i+e_j với i<j, i+j<n.
    Đây là thuật toán đối xứng ngây thơ: mỗi cặp ngoài đường chéo
    a_i b_j + a_j b_i = (a_i+a_j)(b_i+b_j) + a_i b_i + a_j b_j."""
    forms = [1 << i for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if i + j < n:
                forms.append((1 << i) | (1 << j))
    return forms


def pair_baseline_joint(m):
    """Baseline cặp cho bản đồ chung: e_i mọi biến, cộng e_p+e_q cho
    mọi cặp ngoài đường chéo xuất hiện trong đích."""
    n = 2 * m
    idx = pair_index(n)
    inv = {v: k for k, v in idx.items()}
    forms = {1 << i for i in range(n)}
    for t in target_vecs_joint(m):
        x = t
        while x:
            b = x.bit_length() - 1
            x ^= 1 << b
            i, j = inv[b]
            if i < j:
                forms.add((1 << i) | (1 << j))
    return sorted(forms)


_karatsuba_cache = {}


def karatsuba(s, r):
    """Thuật toán đối xứng đệ quy kiểu Karatsuba cho đầu vào cỡ s,
    đầu ra r hệ số cắt cụt. Tách tại m: P=a0b0, Q=a1b1,
    R=(a0+a1)(b0+b1); c = P + x^m(R-P-Q) + x^{2m}Q (cắt cụt r).
    Chọn m tối thiểu hoá tổng số phép nhân, so cả baseline cặp.
    Trả về danh sách (u, v, w) với u=v (đối xứng)."""
    if r <= 0 or s <= 0:
        return []
    s = min(s, r)
    r = min(r, 2 * s - 1)
    if (s, r) in _karatsuba_cache:
        return _karatsuba_cache[(s, r)]
    # baseline cặp tổng quát hoá cho (s, r)
    mults = []
    diag = {}
    need = set()
    for i in range(s):
        if 2 * i < r:
            need.add(i)
        for j in range(i + 1, s):
            if i + j < r:
                need.add(i)
                need.add(j)
    for i in sorted(need):
        diag[i] = len(mults)
        mults.append([1 << i, 1 << i, (1 << (2 * i)) if 2 * i < r else 0])
    for i in range(s):
        for j in range(i + 1, s):
            if i + j < r:
                w = 1 << (i + j)
                mults[diag[i]][2] ^= w
                mults[diag[j]][2] ^= w
                mults.append([(1 << i) | (1 << j), (1 << i) | (1 << j), w])
    best = [tuple(x) for x in mults]
    for m in range(1, s):
        if r - m <= 0:
            continue
        s1 = s - m
        P = karatsuba(m, r)
        Q = karatsuba(s1, r - m)
        R = karatsuba(max(m, s1), r - m)
        cand = []
        mask_rm = (1 << (r - m)) - 1
        for (u, v, w) in P:
            cand.append((u, v, w ^ ((w & mask_rm) << m)))
        for (u, v, w) in Q:
            wf = ((w & ((1 << (r - 2 * m)) - 1)) << (2 * m)) if r > 2 * m else 0
            cand.append((u << m, v << m, wf ^ ((w & mask_rm) << m)))

        def embed(u, m=m, s1=s1):
            out = 0
            for i in range(max(m, s1)):
                if (u >> i) & 1:
                    if i < m:
                        out |= 1 << i
                    if i < s1:
                        out |= 1 << (m + i)
            return out

        for (u, v, w) in R:
            cand.append((embed(u), embed(v), w << m))
        if len(cand) < len(best):
            best = cand
    _karatsuba_cache[(s, r)] = best
    return best


def naive_count(n):
    """Số phép nhân không đối xứng ngây thơ: cặp (i,j), i+j<n."""
    return n * (n + 1) // 2


def xor_count(mults, r):
    """Số phép XOR cộng thêm (không chia sẻ biểu thức con): dạng đầu
    vào hai phía tốn wt(u)-1 + wt(v)-1, đầu ra k tốn (số phép nhân
    đóng góp vào k) - 1."""
    total = 0
    for (u, v, w) in mults:
        total += max(bin(u).count("1") - 1, 0)
        total += max(bin(v).count("1") - 1, 0)
    for k in range(r):
        cnt = sum(1 for (_, _, w) in mults if (w >> k) & 1)
        total += max(cnt - 1, 0)
    return total


# ----------------------------------------------------------------------
# Kiểm chứng chứng chỉ
# ----------------------------------------------------------------------

def verify_tensor(s, r, mults):
    """Kiểm đẳng thức tensor: hệ số của a_i b_j trong đầu ra k phải
    là 1 khi i+j=k, 0 còn lại. Đây là chứng chỉ đầy đủ của thuật
    toán song tuyến trên mọi vành đặc số 2."""
    acc = {}
    for (u, v, w) in mults:
        us = [i for i in range(s) if (u >> i) & 1]
        vs = [j for j in range(s) if (v >> j) & 1]
        ks = [k for k in range(r) if (w >> k) & 1]
        for k in ks:
            for i in us:
                for j in vs:
                    key = (k, i, j)
                    acc[key] = acc.get(key, 0) ^ 1
    for k in range(r):
        for i in range(s):
            for j in range(s):
                if acc.get((k, i, j), 0) != (1 if i + j == k else 0):
                    return False
    return True


def evaluate(mults, a, b, r):
    """Chạy thuật toán trên đầu vào cụ thể a, b (mask hệ số)."""
    c = 0
    for (u, v, w) in mults:
        pa = bin(u & a).count("1") & 1
        pb = bin(v & b).count("1") & 1
        if pa & pb:
            c ^= w
    return c & ((1 << r) - 1)


def trunc_product_naive(a, b, n):
    c = 0
    for i in range(n):
        if (a >> i) & 1:
            c ^= b << i
    return c & ((1 << n) - 1)


def _mat_add(A, B):
    return tuple(x ^ y for x, y in zip(A, B))


def _mat_mul(A, B):
    d = len(A)
    out = []
    for i in range(d):
        row = 0
        ai = A[i]
        for t in range(d):
            if (ai >> t) & 1:
                row ^= B[t]
        out.append(row)
    return tuple(out)


def _mat_zero(d):
    return tuple([0] * d)


def verify_noncommutative(mults, n, trials, seed=0, dim=4):
    """Thay mỗi biến a_i, b_j bằng ma trận ngẫu nhiên trên F2 (không
    giao hoán) và kiểm đẳng thức đầu ra. Thuật toán đối xứng đúng
    trên F2 phải đúng cả ở đây, đúng như chứng chỉ Lean của bài báo
    khẳng định cho mọi vành đặc số 2."""
    rng = random.Random(seed)
    for _ in range(trials):
        A = [tuple(rng.getrandbits(dim) for _ in range(dim)) for _ in range(n)]
        B = [tuple(rng.getrandbits(dim) for _ in range(dim)) for _ in range(n)]
        # đầu ra kỳ vọng
        expected = []
        for k in range(n):
            acc = _mat_zero(dim)
            for i in range(n):
                j = k - i
                if 0 <= j < n:
                    acc = _mat_add(acc, _mat_mul(A[i], B[j]))
            expected.append(acc)
        got = [_mat_zero(dim) for _ in range(n)]
        for (u, v, w) in mults:
            la = _mat_zero(dim)
            lb = _mat_zero(dim)
            for i in range(n):
                if (u >> i) & 1:
                    la = _mat_add(la, A[i])
                if (v >> i) & 1:
                    lb = _mat_add(lb, B[i])
            prod = _mat_mul(la, lb)
            for k in range(n):
                if (w >> k) & 1:
                    got[k] = _mat_add(got[k], prod)
        if got != expected:
            return False
    return True


# ----------------------------------------------------------------------
# Tìm kiếm chính xác (DFS có cắt tỉa theo thương) và heuristic SA
# ----------------------------------------------------------------------

def dfs_exact(nvars, targets, r, node_cap=2000000):
    """Quyết định có tồn tại r dạng đối xứng span chứa đích không.

    Cắt tỉa chính: chiếu pi: Sym -> Sym/S. Nếu S nằm trong span(U)
    thì dim pi(span U) = rank(U) - dim(S) <= r - dim(S); mọi tập
    chọn một phần có hạng chiếu vượt r-dim(S) đều bị cắt. Thêm cận
    giao: dim giao cuối <= rank(U) + số còn chọn - rank(pi(U)).

    Trả về (sol hoặc None, số nút, exhausted): exhausted=True nghĩa
    đã duyệt hết cây (kết luận vô nghiệm là chứng minh), False nghĩa
    chạm node_cap (chưa kết luận)."""
    idx = pair_index(nvars)
    basis_s = {}
    for v in targets:
        x = v
        while x:
            b = x.bit_length() - 1
            if b in basis_s:
                x ^= basis_s[b]
            else:
                basis_s[b] = x
                break

    def proj(v):
        x = v
        for b in range(v.bit_length() - 1, -1, -1):
            if (x >> b) & 1 and b in basis_s:
                x ^= basis_s[b]
        return x

    forms = sorted(range(1, 1 << nvars),
                   key=lambda u: (bin(u).count("1"), u))
    vecs = [form_vec(u, nvars) for u in forms]
    projs = [proj(v) for v in vecs]
    C = len(forms)
    d = len(targets)
    nodes = [0]
    sol = [None]
    exhausted = [True]

    def add(basis, v):
        x = v
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                nb = dict(basis)
                nb[b] = x
                return nb, 1
        return basis, 0

    def dfs(i, chosen, b_u, rank_u, b_p, rank_p):
        if sol[0] is not None:
            return True
        nodes[0] += 1
        if nodes[0] > node_cap:
            exhausted[0] = False
            return False
        c = len(chosen)
        if c == r:
            if rank_u - rank_p == d:
                sol[0] = list(chosen)
                return True
            return False
        if i >= C or c + (C - i) < r:
            return False
        if rank_u + (r - c) - rank_p < d:
            return False
        nb_p, a_p = add(b_p, projs[i])
        if rank_p + a_p <= r - d:
            nb_u, a_u = add(b_u, vecs[i])
            chosen.append(forms[i])
            if dfs(i + 1, chosen, nb_u, rank_u + a_u, nb_p, rank_p + a_p):
                return True
            chosen.pop()
            if not exhausted[0]:
                return False
        return dfs(i + 1, chosen, b_u, rank_u, b_p, rank_p)

    dfs(0, [], {}, 0, {}, 0)
    return sol[0], nodes[0], exhausted[0]


def sa_search(nvars, targets, r, base_forms=None, iters=20000,
              restarts=6, seed=0):
    """Simulated annealing trên tập r dạng, mục tiêu residual.
    base_forms=None: khởi tạo ngẫu nhiên. Có base: gieo từ tập cấu
    trúc (bỏ ngẫu nhiên cho đủ r) rồi sửa cục bộ bằng hoán đổi.
    Trả về (residual tốt nhất, tập dạng)."""
    forms_vec = {u: form_vec(u, nvars) for u in range(1, 1 << nvars)}
    rng = random.Random(seed)
    best = None
    best_set = None
    for _ in range(restarts):
        if base_forms is not None:
            U = list(base_forms)
            rng.shuffle(U)
            U = U[:r]
            while len(U) < r:
                c = rng.randrange(1, 1 << nvars)
                if c not in U:
                    U.append(c)
        else:
            U = rng.sample(range(1, 1 << nvars), r)
        in_u = set(U)
        cur = residual([forms_vec[u] for u in U], targets)
        for it in range(iters):
            if cur == 0:
                break
            temp = 0.5 * (1 - it / iters) + 0.02
            pos = rng.randrange(r)
            c = rng.randrange(1, 1 << nvars)
            if c in in_u:
                continue
            old = U[pos]
            U[pos] = c
            res = residual([forms_vec[u] for u in U], targets)
            if res <= cur or rng.random() < math.exp(-(res - cur) / temp):
                in_u.discard(old)
                in_u.add(c)
                cur = res
            else:
                U[pos] = old
        if best is None or cur < best:
            best = cur
            best_set = list(U)
        if best == 0:
            break
    return best, best_set


# ----------------------------------------------------------------------
# Cận dưới flattening
# ----------------------------------------------------------------------

def flattening_ranks(n):
    """Hạng của ba flattening của tensor tích cắt cụt. Hạng flattening
    là cận dưới cho hạng tensor (số phép nhân song tuyến tổng quát)."""
    # mode a: hàng i, cột (j,k), phần tử 1 khi i+j=k
    def rank_rows(rows):
        return rank_of(rows)

    rows_a = []
    for i in range(n):
        row = 0
        for j in range(n):
            k = i + j
            if k < n:
                row |= 1 << (j * n + k)
        rows_a.append(row)
    rows_c = []
    for k in range(n):
        row = 0
        for i in range(n):
            j = k - i
            if 0 <= j < n:
                row |= 1 << (i * n + j)
        rows_c.append(row)
    return rank_rows(rows_a), rank_rows(rows_a), rank_rows(rows_c)
