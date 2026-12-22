# colorchan-lab — dung lượng kênh tô màu, đồ thị cặp và sunflower

Phòng thí nghiệm chính xác (thư viện chuẩn Python, số nguyên/`Fraction`,
dãy Sturm cho việc cô lập và so sánh nghiệm; số thực chỉ để hiển thị và
dẫn đường tìm kiếm) cho bài **“On the Maximum Capacity of Coloring
Channel Sequences”** (arXiv:2612.29650, nộp 17/12/2026).

> Lưu ý nguồn: khi dựng lab này, link toàn văn trên trang abstract không
> mở được, nên lab **chỉ dựa trên abstract**. Mọi định nghĩa dưới đây là
> tái dựng tường minh của lab, kiểm chứng bằng chính các tuyên bố trong
> abstract (liên hệ đa thức độc lập của đồ thị cặp, dung lượng chính xác
> của chu trình và sunflower, sunflower lõi một phần tử tối ưu duy nhất
> khi đủ nhiều kênh, ba kênh cùng cỡ, thiết kế cặp cân bằng không đầy đủ
> đạt chặn đồ thị cặp phủ). Lab không tuyên bố tái lập chứng minh.

## Định nghĩa dùng trong lab

Bảng chữ có `q` chữ cái. Một họ `t` kênh tô màu là các tập con `S_i`,
mỗi tập cỡ `k`; kênh `i` cho qua các chữ cái trong `S_i` theo thứ tự và
xóa các chữ cái còn lại. Người nhận thấy `t` dãy con (phép chiếu) của
dãy đã gửi.

*Đồ thị cặp* có đỉnh là các chữ cái; `{a,b}` là cạnh khi có kênh chứa cả
hai. Hai chữ cái kề nhau trong dãy gửi hoán đổi được mà không đổi phép
chiếu nào ⟺ chúng không kề nhau trong đồ thị cặp, nên các đầu ra phân
biệt được là các vết (trace) của monoid vết có đồ thị phụ thuộc là đồ
thị cặp. Nếu `I_G(x) = Σ i_j x^j` là đa thức độc lập của đồ thị cặp
(`i_j` = số tập độc lập cỡ `j`) thì số đầu ra phân biệt được `a_n` của
dãy độ dài `n` (trên các chữ cái xuất hiện trong ít nhất một kênh) thỏa

```
a_n = Σ_{j≥1} (-1)^(j+1) i_j a_{n-j},   hàm sinh = 1 / I_G(-z).
```

Tốc độ tăng `λ` (dung lượng `log2 λ` bit/chữ cái) là `1/r`, với `r` là
nghiệm dương nhỏ nhất của `I_G(-z)`. So sánh `λ` giữa hai họ được làm
chính xác bằng dãy Sturm + `gcd` (xử lý cả trường hợp hai đa thức khác
nhau nhưng cùng nghiệm đầu tiên).

Hệ quả cấu trúc dùng khắp lab: **dung lượng chỉ phụ thuộc đồ thị cặp đã
phủ** — kênh thừa mà mọi cặp đã được phủ không đổi gì, chữ cái không
nằm trong kênh nào chỉ nhân đa thức với `(1+x)` và không đổi `λ`.

## Kết quả chính (kiểm chứng chính xác)

- **Công thức vết khớp vét cạn.** Với sunflower `t=3,k=3`, kênh chu
  trình `C5`, book lõi 2 và matching, hệ thức truy hồi từ `1/I(-z)`
  khớp tuyệt đối cả số đầu ra phân biệt được lẫn số lớp tương đương
  hoán đổi chữ cái không kề, `n ≤ 7` (ví dụ sunflower: hệ số
  `(1,7,12,8)`, `a_n = 1,7,37,183,893,4351,21205,103367`).
- **Sunflower có dạng đóng.** Lõi một phần tử, `t` cánh rời nhau cỡ
  `k-1`: `I(x) = x + (1+(k-1)x)^t`, nên `λ` là nghiệm của
  `(1-(k-1)/λ)^t = 1/λ`. Giá trị đẹp: `λ(2,3)=4`, `λ(3,5)=8` chính xác;
  `λ(3,3)≈4,875130` (2,285 bit), `λ(6,3)≈7,153397`, `λ(32,3)≈21,7865`.
  Tiệm cận `λ·ln λ/((k-1)t) → 1` (tỉ số 1,140 tại `t=8` xuống 1,009 tại
  `t=256`, `k=3`).
- **Sunflower đã tối ưu duy nhất ở quy mô census được**, sớm hơn rất
  nhiều so với ngưỡng `t ≥ max{2^14, 2^(K-1)}` trong abstract:
  - `k=2`, `q=t+1`: sao (sunflower) tối ưu duy nhất sai khác hoán vị
    với mọi `t=3,4,5,6` trong census toàn bộ (số họ tối ưu có nhãn đúng
    `q`, tức chỉ chọn tâm; á quân `t=6` là 4,240743 so 4,506323).
  - `t=3,k=3,q=7`: sunflower tối ưu duy nhất, đúng 105 họ có nhãn
    (= 7 cách chọn lõi × 15 cách ghép cặp cánh), `λ≈4,875130`; á quân
    họ lõi tam giác `λ≈4,791288` (840 họ).
  - Mọi nước đi đổi một chữ cái khỏi sunflower (`t≤6,k=3`; `t≤5,k=4`)
    đều thua strictly theo so sánh chính xác, và toàn bộ các nước đi
    chỉ cho **2 nhóm hệ số phân biệt** — sunflower là cực trị cục bộ
    chặt, rất đối xứng. Tìm kiếm cục bộ từ họ ngẫu nhiên
    (`k=3,4`, `t` tới 12) không bao giờ vượt sunflower, khoảng cách
    còn nới rộng theo `t`.
- **Bảng chữ chật thì họ giao nhau đều thắng.** Khi `q < 1+t(k-1)`
  sunflower không dựng được và họ tối ưu là các thiết kế giao nhau đều:
  `t=3,k=3,q=6` họ lõi tam giác `(012)(034)(135)` thắng
  (`λ≈4,791288`, 120 họ, một quỹ đạo); `q=5` họ `(012)(013)(234)`
  (`λ≈4,561553`, 30 họ). `t=4,k=3,q=6` họ bốn bộ ba giao nhau từng cặp
  đúng một chữ cái (đối ngẫu của `K4`) thắng với `λ = 3+√6 ≈ 5,449490`
  (30 họ, một quỹ đạo); `q=7` họ gần-sunflower ba cánh cộng một bộ ba
  cắt ngang thắng (`λ≈5,494493`, 840 họ) nhưng vẫn dưới sunflower
  `q=9` (`5,678574`). `t=3,k=4`: `q=6` họ phủ hết mọi cặp đạt
  `λ=6=q` (15 họ); `q=7,8` họ thắng lần lượt `6,192582`/`6,305898`,
  vẫn dưới sunflower `q=10` (`6,473402`) — lab chưa census `q=9,10`
  cho `k=4`.
- **Đồ thị cặp đầy đủ ⟹ `λ=q`, và ràng buộc bảng chữ là thiết yếu.**
  Fano (`t=7,k=3,q=7`, phủ 21/21 cặp) và mặt phẳng affine cấp 3
  (`t=12,k=3,q=9`, phủ 36/36 cặp) đạt `λ=q`, tối ưu tuyệt đối tại bảng
  chữ đó; sunflower cùng `t` cho `λ` lớn hơn (7,845 tại `t=7,k=3`)
  nhưng cần bảng chữ lớn hơn nhiều (`q=15`).
- **Kênh chu trình:** `λ(C_q)` tăng theo `q` và tiến về 4 từ dưới
  (`C3: 3`, `C5: 3,618034`, `C10: 3,902113`, `C100: 3,999013`), tức
  dung lượng tiến về 2 bit/chữ cái dù số kênh `t=q` tăng — tương phản
  hẳn sao cùng `t` kênh (`λ≈t/ln t`).
- **Chặn theo số cặp phủ (q=6, mọi đồ thị).** `λ` tối đa theo số cạnh
  `e` của đồ thị cặp: `e=3: 3,147899` (sao `K1,3`, thắng tam giác
  `λ=3`), `e=5: 4,079596` (sao `K1,5`), `e=9: 4,941276`,
  `e=12: 5,486417`, `e=15: 6`. Họ kênh chỉ dùng được tối đa
  `t·C(k,2)` cặp phủ, nên bảng này cho chặn trên kiểu đồ thị cặp phủ
  mà abstract nhắc tới.
- **Hoà chính xác giữa các đa thức khác nhau.** Trong census
  `t=3,k=3,q=7`, hai nhóm hệ số `(1,7,13,9,2)` (1890 họ) và
  `(1,7,12,4)` (630 họ) có cùng `λ` chính xác (nghiệm chung của
  `2z²-5z+1`), nên việc xếp hạng bằng số thực làm tròn là không đủ —
  lab so sánh bằng Sturm/`gcd`.

## Chạy

```bash
python3 -m unittest discover -s tests     # 30 test
python3 benchmarks/bench_colorchan.py     # 15 bảng bằng chứng
```

## English summary

Exact laboratory (Python standard library, integer/`Fraction`
arithmetic, Sturm sequences) for the capacity of coloring channels
(arXiv:2612.29650), reconstructed from the abstract only. A family of
`t` channels (subsets of size `k` of a `q`-letter alphabet) is seen
through its projections; distinguishable outputs are traces of the
trace monoid whose dependence graph is the pairs graph, so with
independence polynomial `I_G` the output count has generating function
`1/I_G(-z)` and growth rate `λ = 1/r`, `r` the smallest positive root
of `I_G(-z)` (capacity `log2 λ` bits/letter). Findings: the trace
recurrence matches brute-force outputs and swap-equivalence classes;
the core-one sunflower has `I(x) = x + (1+(k-1)x)^t` (exact values
`λ(2,3)=4`, `λ(3,5)=8`; `λ·ln λ/((k-1)t) → 1`); sunflowers/stars are
already uniquely optimal in every census reached (`k=2`, `t≤6`;
`t=3,k=3,q=7`, 105 labelled families, one orbit), far below the
abstract's `t ≥ 2^14` threshold, are strict local optima under all
single-letter moves (only two distinct move polynomials), and are
never beaten by local search up to `t=12`; with a tight alphabet,
evenly-intersecting designs win instead (triangle-core family at
`t=3,k=3,q=6`; pairwise-intersecting triples with `λ=3+√6` at
`t=4,k=3,q=6`; complete pairs graphs `λ=q` for Fano and the affine
plane of order 3); cycle channels satisfy `λ(C_q) ↑ 4`; a covered-pairs
edge-count bound is tabulated for `q=6`; distinct coefficient groups
can share the exact growth rate, so ranking is done by exact
Sturm/gcd comparison.
