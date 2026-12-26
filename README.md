# photonbound-lab

Cận photon-sphere cho số mũ Lyapunov của quỹ đạo tròn trong không-thời gian
Reissner–Nordström, kiểm chứng bằng số học exact (Fraction/Decimal 50 chữ số)
và quét số cho hạt mang điện. Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

Nguồn cảm hứng: Gao & Chen, *A photon-sphere bound on the Lyapunov exponents
of circular orbits in Reissner–Nordström spacetime*, arXiv:2612.40594
(nộp 24/12/2026). Lab này chỉ đọc abstract của bài báo; mọi công thức dưới đây
tự suy ra từ thế hiệu dụng và được kiểm chứng độc lập trong code, không tái lập
chứng minh gốc.

## Hình thức hoá

Đơn vị M = 1, q = Q/M ∈ [0, 1], f(r) = 1 − 2/r + q²/r². Với hạt trung hoà trên
quỹ đạo tròn trắc địa, λ² = −W″(r)/(2ṫ²), W = f(1 + L²/r²), thay L², E² của
quỹ đạo tròn cho dạng đóng hữu tỉ:

    λ²(r) = (6r² − r³ − 9q²r + 4q⁴) / r⁶

nên tại r, q hữu tỉ giá trị là Fraction exact. Photon sphere ngoài
r_ph = (3 + √(9 − 8q²))/2 với λ_ph² = (r_ph − 1)(2r_ph − 3)/(2r_ph⁴);
chân trời r₊ = 1 + √(1 − q²); κ = √(1 − q²)/r₊²; cận entropy
4π/(27S) = 4/(27r₊²). Nhánh không ổn định là r_ph < r < r_ISCO, trong đó
r_ISCO là nghiệm lớn nhất của r³ − 6r² + 9q²r − 4q⁴. Hạt mang điện (điện tích
riêng ε) giải số điều kiện quỹ đạo tròn W′(r) = 2εq√W(r)/r² theo L² bằng chia
đôi trên lưới log, λ² = U″/(2ṫ²), U = (E − εq/r)² − W.

## Phát hiện chính (benchmark 10 bảng, ~2 giây)

- **Cận đứng vững exact trên census**: 588 điểm (q ∈ {0, 1/10, …, 1}, r bước
  1/20 trên nhánh không ổn định) đều thỏa 0 < λ² < λ_ph² và λ² < 4/(27r₊²),
  0 vi phạm; tỉ lệ λ²/λ_ph² lớn nhất trên lưới 0,9889.
- **Đơn điệu mạnh hơn abstract**: abstract chỉ khẳng định λ giảm theo r ở giới
  hạn Schwarzschild; đạo hàm exact dλ²/dr = 3(r³ − 8r² + 15q²r − 8q⁴)/r⁷ âm tại
  mọi điểm census của mọi q, kể cả cực trị q = 1.
- **Sắc ở giới hạn siêu tương đối tính**: λ²/λ_ph² → 1 khi r → r_ph⁺ mọi q
  (0,99983 tại r − r_ph = 10⁻⁴); Schwarzschild hụt tương đối ~ (5/3)(r − 3).
- **κ không phải cận phổ quát, ngưỡng chính xác**: λ_ph = κ tại
  q\* ≈ 0,9408255103. q = 0,95 quỹ đạo λ > κ chỉ trong dải rộng 0,0410 sát
  photon sphere; q = 0,99 dải rộng 0,6015; q = 1 (κ = 0) toàn bộ nhánh
  (2, 4) vi phạm.
- **Cận entropy chỉ sắc tại Schwarzschild**: λ_ph²/(4/(27r₊²)) giảm đơn điệu
  1,0000 (q = 0) → 0,8926 (q = 0,5) → 0,5163 (q = 0,9) → 0,2109 (q = 1,
  đúng 27/128): ở cực trị cận entropy lỏng gần 5 lần.
- **λ_ph² không đơn điệu theo q**: cực đại nội tại q ≈ 0,726360,
  λ_ph² ≈ 0,03851464, cao hơn Schwarzschild 1/27 đúng ~3,99%; cực trị tụt về
  1/32.
- **Trường hợp exact**: q = 0: λ² = (6 − r)/r⁴ (1/27 tại r = 3, 0 tại ISCO
  r = 6). q = 1: λ² = −(r − 1)²(r − 4)/r⁶ (1/32 tại r = 2, 4/729 tại r = 3).
- **Hồ sơ nhánh**: λ² sụp nhanh khỏi photon sphere — tại điểm giữa nhánh chỉ
  còn 0,0988 (q = 0) tới 0,1756 (q = 1) của λ_ph²; nhánh cực trị "phẳng" hơn.
- **Hạt mang điện — dấu điện tích quyết định tính sắc**: trái dấu (εq < 0)
  λ² vẫn tiến về λ_ph² khi r → r_ph⁺ (tỉ lệ 0,99995 tại d = 10⁻⁴, q = 0,9,
  ε = −0,5); cùng dấu bão hoà nghiêm ngặt dưới cận (giới hạn tỉ lệ ≈ 0,8407
  tại q = 0,9, ε = 0,5; ≈ 0,6562 tại q = 1, ε = 0,5) vì lực đẩy điện cung cấp
  một phần nâng đỡ nên L hữu hạn tại photon sphere. Không lần quét nào vượt cận.
- **Biến mất quỹ đạo không ổn định cùng dấu mạnh**: q = 1, ε ≥ 1 không còn quỹ
  đạo tròn không ổn định nào ngoài photon sphere trên lưới quét (ε = 1 là cân
  bằng Majumdar–Papapetrou); q = 0,9, ε = 2 cũng trống, trong khi ε = 1 còn
  quỹ đạo nhưng tỉ lệ tối đa chỉ 0,4403 tại mép quét.

Giới hạn: census hữu tỉ không phải chứng minh; quét hạt mang điện là số float
trên lưới r bước 0,01 (và các điểm d = 10⁻¹…10⁻⁴ cho giới hạn); định nghĩa λ
theo thời gian toạ độ, quy ước dấu ε như trong `photonbound/core.py`.

## Chạy

    python3 -m unittest discover -s tests   # 19 test
    python3 -m benchmarks.bench             # 10 bảng

## English summary

Exact-arithmetic lab for the photon-sphere bound
0 < λ² < λ_ph² on unstable circular orbits in Reissner–Nordström spacetime
(inspired by arXiv:2612.40594, abstract only). The neutral λ²(r) has the
rational closed form (6r² − r³ − 9q²r + 4q⁴)/r⁶, evaluated exactly with
`Fraction`; irrational landmarks use 50-digit `Decimal`. A 588-point census
finds no bound or entropy-bound violation and strict decrease of λ² along the
whole unstable branch for every q (stronger than the Schwarzschild-only
monotonicity in the abstract). λ_ph = κ at q\* ≈ 0.9408255103; the entropy
bound is sharp only at q = 0 (ratio 27/128 at extremality); λ_ph² peaks at
q ≈ 0.726360, ~3.99% above Schwarzschild. Charged-particle scans show
opposite-sign charge still saturates the bound as r → r_ph⁺ while same-sign
charge saturates strictly below it, and extremal same-sign unit charge has no
unstable circular orbit outside the photon sphere.

MIT License.
