# Hướng dẫn đọc chứng minh chính (Theorem 5.1, W[1]-hardness)

Tài liệu này giúp đọc Mục 5 của bản sửa (`revision_tocs/manuscript_revised.pdf`, trang 12–23). Số định lý và trang dưới đây theo bản đó.

## 0. Bài toán và câu hỏi

**Cluster Editing:** cho đồ thị G, thêm hoặc xóa ít cạnh nhất để G thành hợp rời các clique (các "cụm").

**Phía trên một packing (CEaMP):** cho thêm một tập H các P3 cảm sinh (đường a–b–c, có cạnh ab, bc, không có cạnh ac). Các "thành viên" của H không dùng chung cặp đỉnh nào. Mỗi thành viên cần ít nhất một sửa đổi (xóa ab, xóa bc, hoặc thêm ac), nên OPT ≥ |H|. Câu hỏi: OPT ≤ |H| + ℓ không? ℓ là **phần dư**.

**Từ vựng hay dùng:**
- **Cặp mềm:** cặp đỉnh thuộc một thành viên nào đó của H. **Cặp cứng:** mọi cặp còn lại.
- Sửa một cặp cứng luôn tốn thêm 1 vào phần dư (Lemma 2.2), vì nó không "trả nợ" cho thành viên nào.
- **Nghiệm ZE (zero-excess):** nghiệm có đúng |H| sửa đổi, tức là mỗi thành viên đúng một sửa đổi và không cặp cứng nào bị sửa.
- **Trạng thái** của thành viên (a, b, c), tâm b: **L** nếu xóa ab, **R** nếu xóa bc, **M** nếu thêm ac.
- **I(H):** đồ thị giao, hai thành viên kề nhau nếu chung một đỉnh. w = tw(I(H)), và c = số thành viên tối đa qua một đỉnh.

**Định lý 5.1** nói rằng có phép rút gọn đa thức từ **Grid Tiling với ≤** (W[1]-khó theo k) sang CEaMP với ℓ = k², c ≤ 4p + 2 và pw(I(H)) ≤ 24kp², trong đó p là số chẵn nhỏ nhất ≥ k² + 5. Mọi tham số chỉ phụ thuộc k, không phụ thuộc n, nên thuật toán f(ℓ, w)·n^{O(1)} sẽ giải được Grid Tiling trong FPT, tức FPT = W[1].

**Grid Tiling với ≤:** có lưới k × k ô, mỗi ô (i, j) có tập S_ij ⊆ [n] × [n]. Phải chọn mỗi ô một "viên gạch" s_ij = (a_ij, b_ij) ∈ S_ij sao cho trong mỗi hàng a không giảm từ trái sang phải, và trong mỗi cột b không giảm từ trên xuống. (Sách Cygan, Thm 14.30, trang 493, dùng cách gán tọa độ ngược lại; hai cách tương đương.)

## 1. Ý tưởng tổng thể trong một đoạn

Mỗi ô (i, j) có hai **chuỗi**: A_ij phục vụ ràng buộc hàng, B_ij phục vụ ràng buộc cột. Mỗi chuỗi là một đồ thị "chặt" có đúng một tham số tự do, là **vị trí** a của nó. Mỗi viên gạch (a, b) ∈ S_ij có một **tunnel**, một cạnh cứng nối A_ij với B_ij. Khi mọi tunnel còn nguyên, các chuỗi bị khóa và không chuỗi nào có vị trí hợp lệ, nên mỗi chuỗi phải trả thêm ít nhất 1. Cắt một tunnel tốn 1 và mở khóa cùng lúc cả A_ij lẫn B_ij tại viên gạch đó. Vậy với ngân sách k², cách duy nhất là cắt đúng một tunnel mỗi ô, tức là chọn đúng một viên gạch mỗi ô. **Bộ so sánh** giữa hai chuỗi kề nhau ép điều kiện "≤". Do đó có nghiệm phần dư k² khi và chỉ khi có lát gạch.

## 2. Viên gạch thứ nhất: chuỗi mỏng OH_m (Lemma 5.3, trang 15)

- Là một đồ thị cụ thể trên các đỉnh s_0, …, s_{2m} ("xương sống") và e_0, …, e_m.
- Các thành viên xương sống là P_j = (s_{2j}, s_{2j+1}, s_{2j+2}). Thêm các thành viên phụ G_j, F_j, hai "nắp" ở hai đầu, và bốn cạnh cứng.
- **Bổ đề chuỗi:** OH_m có đúng m nghiệm ZE, gọi là P_0, …, P_{m−1}. Trong P_a, các thành viên xương sống ở trạng thái R^a M L^{m−1−a}: a thành viên đầu ở R, một ở M, phần còn lại ở L. Vậy chuỗi giống một "con trỏ" chọn một trong m vị trí, không mất thêm chi phí nào.
- **Cách chứng minh** (đây là phần dùng máy tính, CA1 và CA2):
  - Mỗi ràng buộc chỉ chạm ba "ô" liên tiếp của chuỗi, nên đếm nghiệm ZE được bằng quy hoạch động theo ô với ma trận chuyển 6 × 6, giống nhau ở mọi ô giữa.
  - Đa thức đặc trưng là x⁴(x − 1)², nên số nghiệm N_m là hàm affine theo m khi m đủ lớn. Máy tính đếm ra N_m = m với 7 ≤ m ≤ 40, nên N_m = m với mọi m.
  - Máy cũng kiểm rằng mỗi P_a thật sự là nghiệm ZE (m ≤ 60), và lập luận tịnh tiến phủ mọi m.
  - Lean kiểm được m = 7, 8, 9 và phần đại số ma trận.
- **Kiểm tay nhanh:** lấy m = 7, vẽ P_0 và P_6 theo định nghĩa ở trang 15, và đếm sửa đổi mỗi thành viên.

## 3. Profile của host (Lemma 5.4, Hệ quả 5.5, trang 16)

- Chia các vị trí thành **nhóm** hai vị trí liên tiếp {2u, 2u+1}. **Host** của nhóm u là đỉnh h_u = s_{4u+2}.
- Lemma 5.4 liệt kê cụm chứa h_u trong P_a. Nó chỉ có bốn dạng, tùy a nằm trước nhóm, ở 2u, ở 2u+1, hay sau nhóm.
- Hệ quả 5.5: chọn một tập đỉnh W chứa h_u. Nếu ta buộc cụm của h_u phải nằm gọn trong W, thì W **cấm** một tập vị trí xác định:
  - W = Pad_u cấm đúng nhóm u;
  - W = X_u cấm mọi a ≥ 2u;
  - W = Y_u cấm mọi a ≤ 2u + 1;
  - W = All_u không cấm gì.

Đây là phần phải đọc kỹ nhất vì mọi "khóa" đều dựa vào nó, nhưng chỉ cần đọc định nghĩa P_a là kiểm được.

## 4. Làm dày: siêu đỉnh và thành viên Latin (Lemma 5.6, trang 17)

- Mỗi đỉnh mỏng v thành một **siêu đỉnh** K_v gồm p đỉnh (v, i), i ∈ Z_p, nối với nhau bằng cạnh cứng gọi là "keo".
- Mỗi thành viên mỏng (a, b, c) thành p² **thành viên Latin** ((a, i), (b, j), (c, i + j)). Chúng phủ mỗi cặp giữa các siêu đỉnh đúng một lần nên vẫn rời nhau theo cặp. Bộ ba (a, i), (b, j), (c, k) với k ≠ i + j là một **tam giác mềm**, đúng thứ mà Mục 6 nói là nguồn của tính khó.
- **Tác dụng:**
  - Trong nghiệm ZE, keo cứng giữ mỗi K_v nguyên trong một cụm. Chuỗi dày vì thế hành xử y như chuỗi mỏng.
  - Một đỉnh ngoài có thể "bám" vào K_v với chi phí không phụ thuộc vị trí.
- **Khách (guest):** một đỉnh y mềm với các siêu đỉnh trong tập W_y, nhờ các "thành viên đệm" (y, (v, i), (v, k)) theo một ghép cặp hoàn hảo của K_v, và cứng với mọi đỉnh còn lại. y chỉ ở chung cụm với host khi toàn bộ cụm của host nằm trong W_y. Theo mục 3, điều đó cấm một tập vị trí của chuỗi.

## 5. Lắp ráp (Mục 5.5 trang 17–18; Mệnh đề 5.7 trang 18)

- Mỗi chuỗi có U = 1 + n(n + 1) nhóm. Khối α ∈ [n] gồm n **nhóm khe**, theo sau là một **nhóm ngăn** u_α.
- **Viên gạch (a, b) ∈ S_ij:** có khe trong A_ij ở khối a, vị trí theo b, và khe trong B_ij ở khối b, vị trí theo a.
- **Khách thường trực** z ở mỗi nhóm, ngồi cùng host:
  - Nhóm không có gạch: W_z = Pad_u, nên cấm nhóm đó.
  - Nhóm có gạch: W_z = All_u, không cấm gì, kèm thêm một **khách khóa** y (W_y = Pad_u), một **neo** x, và thành viên (x, y, z).
- **Tunnel:** cạnh cứng nối neo của gạch e trong A_ij với neo của e trong B_ij.
  - Tunnel còn nguyên: neo x bị dính với neo bên kia nên x tách khỏi y. Thành viên (x, y, z) buộc y ở cùng z, tức nhóm bị cấm.
  - Cắt tunnel (một sửa đổi cứng): y được tự do, và nhóm được mở.
- **Bộ so sánh** giữa hai chuỗi kề nhau c_1, c_2 tại ngăn α: khách y với W_y = X_{u_α}(c_1) ∪ Y_{u_α}(c_2) và thành viên (z_1, y, z_2).
  - Trạng thái M không thể xảy ra, vì z_1 và z_2 thuộc hai chuỗi khác nhau.
  - Vậy y ngồi với z_1, nghĩa là khối của c_1 ≤ α, hoặc ngồi với z_2, nghĩa là khối của c_2 > α.
  - Lấy mọi α = 1, …, n−1 thì được đúng điều kiện khối(c_1) ≤ khối(c_2). Theo hàng, khối là a; theo cột, khối là b. Đó chính là các ràng buộc "≤" của Grid Tiling.
- **Mệnh đề 5.7 (tunnel-release):** nếu cắt đúng một tunnel mỗi ô, thì nghiệm ZE của phần còn lại tồn tại khi và chỉ khi các viên gạch được chọn thỏa Grid Tiling. Chiều (⇐) dựng nghiệm tường minh, chiều (⇒) dùng mục 3 và 4.

## 6. Tính đúng đắn: nghiệm tùy ý cũng phải tốn ≥ k² (Lemma 5.9, 5.10, Định lý 5.11, trang 20–21)

Đây là phần quan trọng nhất. Nó không giả định nghiệm có dạng đẹp.

1. **Lemma 5.9 (không tách siêu đỉnh):** nếu phần dư ≤ k² thì không K_v nào bị tách. Tách K_v cần xóa ít nhất x(p − x − 3) cạnh keo cứng, với x là phần nhỏ hơn, và con số đó > k² vì p ≥ k² + 5. Mà mỗi sửa đổi cứng tốn 1 phần dư, nên không đủ ngân sách. (Đây là lý do c phải lớn theo k: p > ℓ.)
2. **Lemma 5.10 (mỗi vùng tốn ≥ 1):** chia các cặp thành 2k² **vùng** Π_c, mỗi chuỗi một vùng. Nếu một vùng không có sửa đổi thừa, thì chuỗi đó có nghiệm ZE trong khi mọi tunnel còn nguyên. Điều đó không thể xảy ra theo mục 5, nên mỗi vùng tốn thêm ít nhất 1.
3. **Đếm (Định lý 5.11):** hai vùng chỉ chung nhau các **cặp neo chéo**, là cặp giữa neo của A_ij và neo của B_ij trong cùng một ô, và những cặp này đều cứng. Gọi q là số cặp neo chéo bị sửa. Một sửa đổi như vậy trả nợ cho hai vùng cùng lúc, nên phần dư ≥ 2k² − q. Mặt khác mỗi sửa đổi đó là cứng, nên phần dư ≥ q. Do đó phần dư ≥ max(q, 2k² − q) ≥ k².
4. **Dấu bằng:** phần dư = k² buộc q = k², không có sửa đổi thừa nào khác, và mỗi ô đúng một cặp neo chéo bị sửa, mà cặp đó phải là một tunnel bị cắt. Theo Mệnh đề 5.7, các viên gạch tương ứng tạo thành một lát gạch.
5. **Định lý 5.12 (đầy đủ):** có lát gạch thì cắt k² tunnel tương ứng và dùng nghiệm ZE ở mục 5, được OPT = |H| + k².

Bất đẳng thức này đã được kiểm trong Lean (lõi đếm). Lean tìm ra một lỗi đếm trùng ở bản cũ, và lỗi đó đã được sửa.

## 7. Tham số (Lemma 5.8, 5.13, 5.14, trang 19–22)

- c ≤ 4p + 2. Mỗi siêu đỉnh dùng tối đa 3 ghép cặp; giá trị 3 chỉ xuất hiện khi k ≥ 3 (CA4).
- I(H) có tối đa 2k thành phần (một hàng hoặc một cột chuỗi), và pathwidth < 24kp², không phụ thuộc n, nhờ quét theo "mức" dọc chuỗi.
- H là pair-maximal: mọi cặp không kề trong cùng một thành phần cứng đều là cặp mềm.

## 8. Đâu là chỗ yếu và phản biện có thể hỏi

- **Bổ đề chuỗi với m ≥ 10** dựa vào máy tính (ma trận chuyển). Chứng minh không có dạng đóng.
- **Profile (CA3)** và **đếm u_max (CA4)** cũng do máy kiểm, nhưng có thể tự kiểm tay theo định nghĩa.
- **Chỉ kiểm chính xác end-to-end trên instance nhỏ:** k = 1, 2, 3 với n nhỏ, bằng CP-SAT sau khi gộp mỗi K_v thành một đỉnh (Lemma 5.9 cho phép gộp). Kết quả luôn khớp: YES có phần dư k², NO có phần dư k² + 1.
- **c tăng theo k.** Nếu c bị chặn bởi hằng số (đặc biệt c = 2) thì câu hỏi vẫn mở. Đây là câu hỏi gốc của Li–Pilipczuk–Sorge.
- **Cận N^{o(√ℓ)}** dựa vào giả thuyết Clique, không dựa vào ETH (xem Mục 1.2).

## 9. Thứ tự đọc đề nghị (khoảng 2–3 giờ)

1. Định nghĩa CEaMP và Lemma 2.2 (trang 5–6).
2. Định lý 5.1 và Mục 5.2 "Overview" (trang 12–14).
3. Định nghĩa OH_m và P_a: vẽ tay m = 7 (trang 15).
4. Lemma 5.4 và Hệ quả 5.5 (trang 16).
5. Mệnh đề 5.7 (trang 18): đây là trái tim của phép rút gọn.
6. Lemma 5.9, 5.10 và Định lý 5.11 (trang 20–21): đây là phần phản biện sẽ đọc kỹ nhất.
