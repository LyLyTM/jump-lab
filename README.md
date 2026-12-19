# jump-lab

Mô phỏng đồ chơi của **jump number của thứ tự hai chiều (và interval
order hai chiều)**, từ bài báo *The Jump Number of Two-Dimensional
Interval Orders is NP-Complete* (Soto & Telha, arXiv:2612.29080,
nộp 17/12/2026).

> **English summary.** A pure-Python toy simulation of the jump number
> J of 2D orders (dominance order of points in general position) and
> interval orders (arXiv:2612.29080), which proves J NP-complete even
> for 2D interval orders — resolving opposite conjectures of
> Bouchitté–Habib (1989) and Ceroi (2003) — via a reduction from vertex
> cover on Hamiltonian planar cubic graphs with J = 3n/2+2+VC(G) on
> N = 11n/2+6 elements, and gives the first constant-factor
> approximation for general 2D orders: factor 3, via optimal
> guillotine partitions and Ceroi's identity rho = J+1. Everything
> except the reduction gadget is re-implemented faithfully: exact
> subset-DP oracle DP[mask][last], exact rho by chain-partition
> recursion, Ceroi's convex-chain weight oracle, the guillotine DP
> (Lemma 8) with Lemma 11 chain ordering and the three-copy trick
> (Corollary 1), and Mitas tableaux with Lemma 1's identity
> jumps = N-e+|U_row|. Main findings: the guillotine restriction is
> almost never binding at toy scale — rho_g = rho on 599/600 random
> permutations (n=8..12), and adversarial hill-climbing only ever
> finds gap 1 (best ratio 5/4), so the factor 3 is extremely loose
> here; the real price is box-disjointness itself, rho exceeding
> Dilworth width by 0.85 (random permutation) to 1.88 (correlated)
> chains at n=12. Greedy tie-breaking is decisive and counterintuitive:
> extending by the available bump successor with the *most* successors
> has mean gap 0.23 (exact 31/40) while *fewest* successors has gap
> 1.32 (exact 4/40, worse than sorting by x); local search from greedy
> (gap 0.85) is worse than from one random extension (0.50), and 20
> random restarts are exact on all 40 instances. On interval orders
> J sits barely above the tableau floor N-e (excess ≤0.42, tracked by
> unsaturated components), greedy/J peaks at 1.257 under the known
> 16/11 bound, and optimal extensions waste almost no rows
> (|U_row| ≈ 0.05–0.25 vs 1.4–2.0 random). Structured families:
> grid a×b has J = min(a,b)-1 but greedy pays 5 vs J=2..3 with only
> 1–2 optimal extensions; crown k has J = 2k-3 against width k;
> height-2 posets break greedy completely (exact 0–3/40) and even
> restart heuristics miss on up to 11/40. Guillotine DP states grow
> like ~3n², far under the O(N⁶) bound. Identities rho=J+1, Ceroi
> weight, and Lemma 1 verified on 120/120, 120/120 and 600/600 cases.

## Bài báo nói gì

- **Jump number** J của một poset: số cặp kề không so sánh được
  (jump) tối thiểu trong một linear extension; cặp kề so sánh được là
  bump. J = N−1−(số bump tối đa). Bài toán gốc từ lập lịch một máy có
  ràng buộc tiền lệ: jump là lần setup giữa hai job không liên quan.
- **Thứ tự 2D**: thứ tự trội (dominance) của tập điểm ở vị trí tổng
  quát, p<q khi p_x<q_x và p_y<q_y. **Interval order**: x<y khi khoảng
  x kết thúc trước khi y bắt đầu (tương đương không chứa 2+2 cảm sinh).
- Mitas (1991): J NP-complete cho interval orders. Cho thứ tự 2D,
  Bouchitté–Habib (1989) phỏng đoán đa thức, Ceroi (2003) phỏng đoán
  NP-complete. Bài báo chốt: **NP-complete ngay cả cho 2D interval
  orders** (Theorem 1).
- Quy giản từ Vertex Cover trên đồ thị cubic phẳng Hamiltonian:
  dựng thứ tự 2D interval có N=11n/2+6 phần tử và
  **J = 3n/2+2+VC(G)** (Theorem 2), qua tableau của Mitas: mỗi cạnh
  một thành phần unsaturated, mỗi đỉnh một "cửa" bump tiềm năng;
  bỏ cửa của một vertex cover là đủ và cần. Gấp tableau thành mặt
  phẳng nhờ tính phẳng (cạnh trong/ngoài chu trình Hamilton).
- Mặt tích cực: **xấp xỉ hệ số 3** cho mọi thứ tự 2D — hằng số đầu
  tiên (trước đó tốt nhất N/log log N). Dựa vào đặc trưng Ceroi
  ρ(S)=J(S)+1, trong đó ρ là số chain tối thiểu trong phân hoạch mà
  các hộp bao rời nhau từng đôi; thuật toán DP tìm phân hoạch
  **guillotine** tối ưu (cắt ngang/dọc đệ quy), chứng minh
  ρ ≤ ρ_g ≤ 3ρ bằng định lý BSP của Berman–DasGupta–Muthukrishnan,
  rồi mẹo ba bản sao dịch chuyển khử số hạng cộng thêm +2.

## Mô phỏng này làm gì

Cài đặt trung thành mọi thứ trừ gadget quy giản (chỉ kiểm tra số học
của công thức Theorem 2):

- **Oracle chính xác**: DP tập con `DP[mask][last]` cho J (n≤16),
  đếm số linear extension tối ưu và tổng số extension; brute-force
  hoán vị đối chiếu n≤8.
- **ρ chính xác** bằng đệ quy trên chain chứa điểm chưa phủ thấp nhất,
  kiểm hộp bao rời nhau; **oracle trọng số Ceroi** (họ chain lồi hộp
  rời, trọng số |C|−1) đối chiếu N−1−J.
- **Thuật toán bài báo**: DP guillotine tối ưu (Lemma 8), sắp chain
  theo quan hệ "precedes" trên hộp (Lemma 11), bản một bản sao
  (≤3J+2) và ba bản sao (≤3J, Corollary 1).
- **Tableau Mitas**: ô chuẩn [l(p),r(p)] từ tập tiền nhiệm/hậu nhiệm
  lồng nhau, hàng chưa dùng U_row, thành phần tableau graph và tính
  unsaturated; kiểm đẳng thức Lemma 1 jumps = N−e+|U_row|.
- **Heuristic**: greedy bump với 5 cách phá hoà, sắp theo x/y,
  local search (hoán đổi kề không so sánh được + chèn trong cửa sổ
  khả thi), restart ngẫu nhiên; Dilworth width qua matching.
- Họ cấu trúc: chain, antichain, lưới a×b, crown, hai chain (thẳng/
  bậc thang), poset chiều cao 2, interval order theo độ rộng khoảng,
  điểm 2D theo tương quan; hill-climbing đối kháng tìm gap guillotine.

Chạy: `python3 -m unittest discover -s tests` (21 test) và
`python3 benchmarks/bench_jump.py` (16 bảng, ~2 phút).

## Phát hiện chính (benchmark 16 bảng)

1. **Ràng buộc guillotine gần như không bao giờ cắn ở quy mô đồ
   chơi.** ρ_g = ρ trên 599/600 hoán vị ngẫu nhiên n=8..12; instance
   duy nhất gap 1 (tỉ số 7/6). Hill-climbing đối kháng (swap hoán vị,
   tối đa hoá ρ_g−ρ) chỉ tìm được gap 1: n=10 cho ρ=4, ρ_g=5 (tỉ số
   1,25), n=12 cho 6→7. Hệ số 3 của Theorem 5 cực kỳ lỏng ở đây —
   cấu trúc pinwheel làm BSP tốn 3m hộp không xuất hiện trong các
   chain hộp rời tối ưu của điểm ngẫu nhiên/đối kháng nhỏ.
2. **Cái giá thật nằm ở tính rời của hộp, không ở guillotine.** ρ vượt
   Dilworth width trung bình 0,85 chain (hoán vị ngẫu nhiên n=12),
   1,52 ở tương quan 0,2 và 1,88 ở 0,5 (gap>0 ở 40/40); tương quan
   càng cao chain càng dài, hộp càng to và càng khó rời nhau.
3. **Phá hoà greedy quyết định và ngược trực giác.** Greedy bump chọn
   hậu nhiệm khả dụng có *nhiều* hậu nhiệm nhất: gap trung bình 0,23,
   tối ưu 31/40. Chọn *ít* hậu nhiệm nhất: gap 1,32, tối ưu 4/40 —
   thua cả sắp xếp đơn giản theo x (bảng 1: greedy min_succ 6,20 vs
   sortx 5,70 vs J 4,90 ở tương quan 0). Giữ các lựa chọn "mở" sống
   lâu hơn quan trọng hơn việc tiêu thụ phần tử ít ràng buộc trước.
4. **Local search từ greedy tệ hơn từ ngẫu nhiên.** Greedy+LS gap
   0,85 (tối ưu 15/40), một extension ngẫu nhiên+LS gap 0,50 (21/40),
   20 restart ngẫu nhiên+LS tối ưu 40/40. Điểm greedy nằm trong lưu vực
   xấu mà hoán đổi kề/chèn không thoát được.
5. **Interval order: J bám sát sàn tableau N−e.** Phần vượt
   J−(N−e) tối đa 0,42 theo độ rộng khoảng (n=14), và số thành phần
   unsaturated bám theo gần như từng li (0,53/0,38/0,05) — đúng cơ chế
   Lemma 3. Greedy/J đỉnh 1,257 ở độ rộng 0,5, dưới mốc 16/11≈1,455
   đã biết cho interval orders; heuristic restart gần như tối ưu.
6. **Extension tối ưu hầu như không lãng phí hàng.** |U_row| tối ưu
   0,05–0,25 so với 1,44–2,04 của extension ngẫu nhiên; toàn bộ bài
   toán interval order gói trong việc tránh lãng phí vài hàng.
7. **Họ cấu trúc phơi bày heuristic.** Lưới a×b có J=min(a,b)−1 nhưng
   greedy trả 5 so với J=2..3, và chỉ có 1–2 extension tối ưu — tối
   ưu là đường chéo hẹp duy nhất. Crown k: J=2k−3 trong khi width=k,
   khoảng cách J+1−width=k−2 tăng tuyến tính. Poset chiều cao 2 (lớp
   đa thức trong 2D theo Steiner): greedy tối ưu 0–3/40, heuristic
   restart vẫn trượt tới 11/40 ở mật độ 0,7.
8. **Thứ tự 2D ngẫu nhiên hiếm khi là interval order** khi n lớn:
   2+2-free giảm 69% (n=6) → 7% (n=12) ở tương quan 0, nhưng tương
   quan 0,5 giữ ở 79–95% — lớp NP-complete của bài báo là lát mỏng
   nhưng không rỗng của thứ tự 2D điển hình.
9. **Quy mô thực tế nhỏ hơn cận lý thuyết nhiều.** DP guillotine dùng
   ~3n² trạng thái (n=64: 12.760 trạng thái, 2,5 giây) so với O(N⁶)
   của Lemma 8; DP chính xác n=16 chỉ 0,19 giây. Tỉ lệ extension tối
   ưu: 2% ở hoán vị ngẫu nhiên n=10, 84% khi tương quan 1.
10. **Số học quy giản**: VC chỉ chiếm 22–27% của J trong các đồ thị
    cubic phẳng Hamiltonian nhỏ (lăng trụ tam giác/cube/lăng trụ lục
    giác), phần còn lại là hằng số 3n/2+2 — quy giản "pha loãng" tín
    hiệu vertex cover, nên xấp xỉ J tốt không kéo theo xấp xỉ VC tốt.

Đẳng thức kiểm chứng: ρ=J+1 đúng 120/120, trọng số Ceroi =N−1−J đúng
120/120, Lemma 1 đúng 600/600 extension.

## Giới hạn

- Gadget quy giản (tableau theo cạnh/đỉnh, gấp mặt phẳng) chưa được
  cài lại; chỉ kiểm tra công thức J=3n/2+2+VC(G) trên đồ thị nhỏ.
- Oracle chính xác giới hạn n≤16 (DP tập con) và ρ n≤14; kết luận
  "guillotine gần tối ưu" là quan sát quy mô đồ chơi, không phải
  khẳng định tiệm cận — họ pinwheel cực trị của BSP cần cấu trúc hộp
  mà tìm kiếm đối kháng n≤12 chưa chạm tới.
- Điểm ngẫu nhiên theo mô hình tương quan Gaussian-copula đơn giản;
  interval order theo khoảng đều độc lập.

## Nguồn

- Soto & Telha, arXiv:2612.29080 (abstract + full text HTML đã đọc).
- Ceroi (2003) đặc trưng ρ=J+1; Mitas (1991) tableau; Berman,
  DasGupta & Muthukrishnan (2002) BSP — qua trích dẫn trong bài báo.
