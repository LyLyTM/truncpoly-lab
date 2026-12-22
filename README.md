# truncpoly-lab — tích đa thức nhị phân cắt cụt: độ phức tạp song tuyến đối xứng trên F2, chính xác quy mô nhỏ

Mô phỏng chính xác quy mô nhỏ bài toán của **Fewer Multiplications
for Truncated Binary Polynomial Products: New Bilinear Upper Bounds
with Lean Certificates** ([arXiv:2612.34217](https://arxiv.org/abs/2612.34217),
nộp 21/12/2026). Chỉ đọc abstract nên đây là **tái dựng tường minh**,
không phải tái lập bài báo. Abstract công bố: độ phức tạp song tuyến
của `c = ab mod x^n` trên F2 chỉ biết chính xác ở n nhỏ; baseline đã
sửa cho 35/39/44 phép nhân ở n=11/12/13, nội suy đường cong đại số
hạ n=13 xuống 43; tìm kiếm giới hạn thuật toán **đối xứng** cho 38 ở
n=12 và 25/30/34 ở n=9/10/11; chèn một bản đồ song tuyến nhỏ tính
cùng lúc hệ số thấp và hạng chéo của tích tách khối (16/20/28 phép
nhân thay quy tắc cũ 17/22/31) cải thiện n=14, 15, 18 và mọi
n=21–30; 22 thuật toán được kiểm bằng hai chương trình độc lập và
chứng chỉ Lean 4 đúng trong mọi vành đặc số 2 (khẳng định tác giả
công bố, chưa tái lập).

## Mô hình tái dựng

- Thuật toán song tuyến đối xứng: `r` phép nhân
  `m_t = (u_t·a)(u_t·b)`, `u_t` là dạng tuyến tính trên F2^n, đầu ra
  `c_k = sum_t w_{t,k} m_t`.
- **Rút gọn then chốt**: đặt `M_k` là ma trận đối xứng có
  `(M_k)_{ij} = 1` khi `i+j=k`. Tập dạng `{u_t}` dùng được khi và chỉ
  khi mọi `M_k` nằm trong span của các ma trận hạng-một `u_t u_t^T`.
  Tối thiểu hoá số phép nhân đối xứng = chọn ít dạng nhất mà span
  của chúng chứa không gian đích `S = span{M_k}` (chiều n). Mọi thứ
  là bitmask trên F2, không số thực.
- Xây dựng tường minh: **baseline cặp** (`e_i` và `e_i+e_j`,
  `i+j<n`), **Karatsuba đệ quy** cắt cụt chọn điểm tách tối ưu theo
  số phép nhân (so cả baseline), và **bản đồ chung** khối thấp +
  hạng chéo của tích tách khối (cơ chế abstract mô tả).
- Tìm kiếm: DFS chính xác có cắt tỉa theo thương `Sym/S`
  (hạng chiếu của tập chọn một phần không vượt `r − n`), và
  simulated annealing trên residual `rank(U+S) − rank(U)`, khởi tạo
  ngẫu nhiên hoặc gieo từ tập Karatsuba.
- Chứng chỉ: đẳng thức tensor, liệt kê mọi đầu vào, thay biến bằng
  ma trận không giao hoán trên F2, và đột biến từng bit.

## Phát hiện chính (benchmark 8 bảng, ~21 giây)

- **Tối ưu đối xứng chính xác tới n=5: 1, 3, 5, 8, 11.** Cận dưới
  `2n−1` (Alder–Strassen cho đại số địa phương, trích dẫn) chặt tới
  n=3 rồi hụt dần: n=4 tối ưu 8 > 7 (DFS chứng minh r=7 vô nghiệm,
  2.452 nút), n=5 tối ưu 11 > 9 (r=10 vô nghiệm, 1.233.815 nút).
  Hạng flattening của tensor chỉ bằng n ở mọi mode — cận dưới rẻ
  nhất này vô dụng, cách xa cả `2n−1`.
- **n=6 có thuật toán đối xứng 14 phép nhân, thắng Karatsuba và
  baseline cặp (đều 15)** — một dạng trọng số 4 thay hai dạng cặp
  (DFS tìm thấy sau 116.052 nút; SA cũng tìm thấy, kể cả khởi tạo
  ngẫu nhiên). r=13 chưa kết luận được (DFS chạm cap 2 triệu nút;
  bản C thăm dò 400 triệu nút cũng chưa xong — ghi rõ là chưa biết,
  không khẳng định tối ưu).
- **Karatsuba và baseline cặp trùng nhau tới n=8** (1, 3, 5, 8, 11,
  15, 19, 24): mọi dạng Karatsuba chọn ở n≤8 đều có trọng số ≤2.
  Đúng tại n=9 dạng trọng số ≥3 xuất hiện (5/28 dạng) và Karatsuba
  thắng cặp lần đầu (28 so 29). Tiết kiệm phép nhân bắt đầu đúng
  lúc dạng "đặc" xuất hiện.
- **Nhưng đếm phép nhân không phải đếm chi phí.** Ở n=9 Karatsuba
  tiết kiệm 1 phép nhân mà XOR cộng thêm nhảy 96 → 129 (+34%); n=16
  tiết kiệm 10 phép nhân (70 so 80) mà XOR 497 so 312 (+59%, không
  chia sẻ biểu thức con). Baseline cặp thua về phép nhân, thắng đậm
  về cộng. Thuật toán tối ưu theo một thước đo có thể tệ theo
  thước đo kia.
- **Karatsuba thua tuyến tính của bài báo ở xa**: số mũ cục bộ đúng
  `log2(3) = 1,585` tại các gấp đôi n=4→8, 12→24, 15→30, tỉ lệ
  phép nhân/n phình 3,58 (n=12) → 6,40 (n=30). Bài báo ở n=12 là 38
  (3,17n) so Karatsuba ở đây 43, baseline cặp 48, ngây thơ 78. Nội
  suy đường cong cho tăng trưởng gần tuyến tính ~3,2n; đệ quy
  Karatsuba không bao giờ đuổi kịp, khoảng cách chỉ rộng thêm.
- **Bản đồ chung thắng tính tách rời ngay ở khối nhỏ nhất không
  tầm thường**: m=2 tối ưu chính xác 8 (r=7 vô nghiệm đã chứng
  minh) so 9 nếu tính thấp/chéo tách rời kiểu Karatsuba; m=3
  baseline cặp 14 so tách rời 15, cận dưới DFS là 10 (r=9 vô nghiệm
  đã chứng minh, 1.162.088 nút), SA gieo cặp kẹt residual 1 ở
  r=13. Cơ chế "tính chung rẻ hơn tính riêng" của abstract đã thấy
  ở m=2, dù độ lớn tiết kiệm ở đây nhỏ hơn hẳn con số bài báo.
- **SA kẹt residual 1 một cách hệ thống**: ở r = Karatsuba−1, SA
  (ngẫu nhiên lẫn gieo Karatsuba, 20.000 vòng × 6 khởi tạo) chỉ
  thắng ở n=6; n=7 (r=18) và n=8 (r=23) kẹt residual đúng 1, n=9
  residual 2. Landscape residual có cao nguyên mà hoán đổi đơn lẻ
  không thoát được — tìm kiếm đối xứng cần cấu trúc (DFS cắt tỉa,
  gieo hạt, hoặc SAT/ILP như hướng bài báo), không phải leo đồi mù.
- **Chứng chỉ bắt mọi đột biến**: đẳng thức tensor đúng cho
  Karatsuba n=4/6/8/12/16, liệt kê mọi đầu vào n≤7 sai 0, thay biến
  bằng ma trận không giao hoán 4×4/6×6 trên F2 vẫn đúng (đúng tính
  chất chứng chỉ Lean của abstract khẳng định), và lật bất kỳ bit
  hệ số đầu ra hay bit dạng đầu vào nào của thuật toán n=6 đều bị
  kiểm tensor bắt: 90/90 và 90/90.

## Chạy

```bash
python3 -m unittest discover -s tests   # 19 test, ~3 giây
python3 -m benchmarks.bench             # 8 bảng, ~21 giây
```

Thư viện chuẩn thuần. Seed cố định trong benchmark và test.

## Giới hạn

Chỉ đọc abstract: không tái lập được 38 phép nhân ở n=12, nội suy
đường cong đại số, hay bản đồ 16/20/28 của bài báo; số của bài báo
trích để đối chiếu, chưa tự kiểm chứng. Tối ưu đối xứng mới chứng
minh tới n=5 (n=6 có xây dựng 14, r=13 chưa kết luận; n=7, 8 chưa
kết luận ở r = Karatsuba−1). Cận `2n−1` là kết quả trích dẫn
(Alder–Strassen), lab chỉ tự tính hạng flattening. Đếm XOR không
chia sẻ biểu thức con nên là cận trên của chi phí cộng thật. Hướng
tiếp: đọc toàn văn đối chiếu thuật toán đối xứng 38 phép nhân và
bản đồ chung thật, tìm kiếm SAT/ILP tự cài cho n=6 r=13 và n=7
r=18, nội suy trên GF(4)/GF(8) đếm phép nhân F2 tường minh, tối ưu
đồng thời phép nhân + XOR.

## English summary

Exact small-scale reconstruction of symmetric bilinear complexity
for the truncated binary polynomial product `ab mod x^n` over F2
(arXiv:2612.34217, abstract only). A symmetric algorithm with forms
`{u_t}` works iff the target Hankel matrices `M_k` lie in the span
of the rank-one matrices `u_t u_t^T`, turning the problem into exact
F2 linear algebra. Symmetric optima are proven for n≤5
(1, 3, 5, 8, 11; the `2n−1` bound stops being tight at n=4), a
14-multiplication symmetric algorithm at n=6 beats Karatsuba and
the pair baseline (15), and the joint low-plus-cross split map is
exactly 8 at block size 2 versus 9 computed separately. Karatsuba
matches the pair baseline up to n=8 and only wins once weight-≥3
forms appear at n=9, at a steep XOR premium (n=16: 70 vs 80
multiplications but 497 vs 312 XORs); its `n^log2(3)` growth loses
to the paper's near-linear ~3.2n (38 at n=12 vs 43 here). Simulated
annealing stalls at residual 1 for n=7, 8, and tensor certificates
catch all 180 single-bit mutations at n=6, including under
noncommutative matrix substitution over F2.
