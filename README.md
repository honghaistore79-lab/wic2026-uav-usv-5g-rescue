# Hệ thống UAV – Phao tự hành hỗ trợ tiếp cận người trôi trên sông qua mạng 5G công cộng (REV WIC 2026)

**Đội thi:** **T2TC** – Đại học Giao thông Vận tải TP. Hồ Chí Minh (UTH)  
**Cuộc thi:** Thách thức Đổi mới Sáng tạo Ứng dụng Công nghệ Vô tuyến (**REV WIC-2026**) – *Chủ đề: Đổi mới sáng tạo trong ứng dụng công nghệ 5G*  
**Kho mã nguồn công khai:** https://github.com/honghaistore79-lab/wic2026-uav-usv-5g-rescue

> **Khai báo dữ liệu (Data Disclosure):** Toàn bộ kết quả trong kho này là **dữ liệu mô phỏng tổng hợp** Monte Carlo 2D (`SEED = 2026`, `N = 2.000` lượt/cấu hình, bước thời gian `dt = 0,1 s`, `t_max = 400 s`, quy tắc làm tròn chuẩn `0,5` lên), **chưa phải số đo thực địa**. Các hạng mục đo kiểm A/B 4G–5G–WebRTC ven sông, thử nghiệm lực đẩy/lực nổi trong hồ và phỏng vấn nhân sự cứu hộ thuộc kế hoạch kiểm chứng `30–90 ngày` tiếp theo.

---

## 1. Cấu trúc kho mã nguồn

- `uav_usv_simulation_v5.py`: Mã nguồn mô phỏng Monte Carlo 2D hoàn toàn không biết trước vị trí thật và không gọi hàm phân bố dòng chảy thật ở bộ điều khiển (*zero-oracle*).
- `simulation_v5.csv` *(tự sinh sau khi chạy mã)*: Bảng tổng hợp kết quả `75` kịch bản tách biến (`search`, `ablation`, `rope`, `vis_bias`).

---

## 2. Hướng dẫn chạy tái lập kết quả

### Yêu cầu môi trường
- Python `>= 3.9`
- Thư viện: `numpy` (`pip install numpy`)

### Chạy đầy đủ 75 kịch bản của hồ sơ (~4–5 phút)
```bash
python uav_usv_simulation_v5.py
```
*Ghi chú:* Quá trình chạy đủ `75` cấu hình (`2.000` lượt × `400 s`, `dt = 0,1 s`) mất khoảng **4–5 phút** trên CPU phổ thông và xuất trực tiếp file `simulation_v5.csv` cùng thư mục.

### Chạy nhanh kiểm tra 1 cấu hình mẫu (~4 giây)
```bash
python -c "import uav_usv_simulation_v5 as s; print(s.simulate(1.5, 'C_vis_200ms', rope='drag', t_search=60.0, t_max=400.0))"
```

*(Tùy chọn) Kiểm tra trực tiếp cột `Giữ 5 s trong ≤ 180 s` (`t_max = 180.0`) hoặc kịch bản đối chứng mất sóng dài (`t_search = 0.0`, `rope = 'v4'`, `t_max = 220.0`):*
```bash
python -c "import uav_usv_simulation_v5 as s; print(s.simulate(1.5, 'C_vis_200ms', rope='drag', t_search=60.0, t_max=180.0)['rope_08m_5s'])"
python -c "import uav_usv_simulation_v5 as s; print(s.simulate(0.5, 'C_outage', rope='v4', t_search=0.0, t_max=220.0)['rope_08m_2s'])"
```

---

## 3. Thiết lập và Bảng tóm tắt kết quả chính (khớp Bảng 7 & Mục 8 hồ sơ)

- **Thiết lập chung:** Sông rộng `200 m`; tốc độ phao so với nước `2,1–2,7 m/s` (ở vùng gần `≤ 3 m` giới hạn tốc độ phao so với nước `≤ 0,85 m/s`); dẫn thị giác biên kích hoạt ở `12 m` cuối; dây phao nổi kéo sau dài `3 m`; nạn nhân chìm ngắt quãng `4–8 s`; trước thời điểm phát hiện `t_search`, bộ điều khiển hoàn toàn không có số đo vị trí nạn nhân.
- **Chỉ tiêu chính:** Đưa thân phao hoặc dây nổi `3 m` đến cách nạn nhân `≤ 0,8 m` liên tục `≥ 2 s` trong `≤ 180 s` kể từ khi báo động (nếu UAV phát hiện trong `60 s`, trung vị thời điểm bắt đầu giữ đủ `2 s` là `98–161 s` trên các lượt đạt cho dải dòng chảy `0,5–2,5 m/s`).

| Dòng chảy | Trung vị t − 2 s (s), phát hiện 0 / 60 / 120 s `(*)` | Đạt 2 s trong ≤ 180 s (60 s): bám thẳng / +Kalman / +thị giác | Giữ 5 s trong ≤ 180 s (60 s): không dây / dây thẳng / dây kéo `(**)` |
| :---: | :---: | :---: | :---: |
| **0,5 m/s** | 82 / 98 / 165 | 51,8% / 47,6% / 100,0% | 79,5% / 83,4% / 99,7% |
| **1,5 m/s** | 99 / 122 / 217 | 50,8% / 50,0% / 99,7% | 30,6% / 34,2% / 72,1% |
| **2,5 m/s** | 129 / 161 / 290 | 35,3% / 37,4% / 76,8% | 4,6% / 5,8% / 24,0% |

**Chú thích Bảng 7:**
- `(*)` Trung vị tính từ lúc báo động đến thời điểm *bắt đầu* giữ đủ `2 s` (`t − 2,0 s`), chỉ tính trên các lượt đạt trong `t_max = 400 s` (tỷ lệ đạt `2 s` trong `400 s` là `99,0–100,0%`).
- `(**)` Cột 3 (`rope2_180s`) và Cột 4 (`simulate(..., t_max=180)["rope_08m_5s"]`) cùng quy chuẩn về mốc `≤ 180 s`; nếu chạy hết cửa sổ `t_max = 400 s` (như file `simulation_v5.csv`), tỷ lệ giữ `5 s` của `không dây / dây thẳng / dây kéo` lần lượt đạt `93,5% / 95,3% / 100,0%` (`0,5 m/s`), `49,5% / 52,8% / 94,1%` (`1,5 m/s`) và `20,6% / 23,1% / 70,1%` (`2,5 m/s`).

---

## 4. Bốn kết luận tách biến và phân tích an toàn

1. **Thời gian tìm kiếm (`t_search`) là nút thắt lớn nhất:** Khi UAV phát hiện muộn ở `120 s`, tỷ lệ đạt mốc `≤ 180 s` giảm còn `91,6%` (`0,5 m/s`), `3,6%` (`1,5 m/s`) và `0,0%` (`2,5 m/s`).
2. **Vai trò Kalman so với bám thẳng và dẫn thị giác biên:** Khi GNSS cập nhật đều `5 Hz`, bộ lọc Kalman không vượt bám thẳng; dẫn thị giác biên ở `12 m` cuối mới tạo bứt phá. Kalman chỉ phát huy rõ khi mất sóng dài: chạy đối chứng riêng bằng `simulate(..., mode="C_outage"/"B_outage", t_search=0, rope="v4", t_max=220)` (`20 s/tin`, `25%` rớt gói, không dẫn thị giác), tỷ lệ đạt `≤ 0,8 m (2 s)` tăng từ `0,0–21,1%` (bám thẳng) lên `51,0–71,6%` (Kalman) trên dải `0,5–2,5 m/s`.
3. **Ảnh hưởng thực tế của độ trễ thị giác (`200 / 800 / 2.000 ms`):** Theo chỉ tiêu chính có dây nổi `3 m` (`≤ 0,8 m, 2 s trong ≤ 180 s`), độ trễ `2.000 ms` (mô phỏng RTMP) vẫn đạt `99,8%` ở `0,5 m/s` và `95,3%` ở `1,5 m/s` (còn `61,7%` ở `2,5 m/s`). Lợi thế của độ trễ thấp chủ yếu lộ rõ khi yêu cầu giữ sát thân phao `R ≤ 1,0 m` liên tục `5 s` (`t_max = 400 s`, tại `1,5 m/s`: giảm từ `73,3%` ở `200 ms` xuống `34,9%` ở `800 ms` và `2,4%` ở `2.000 ms`, kèm tốc độ phao so với nước lúc chạm `v_contact` `p50/p95` tăng từ `0,85/0,85` lên `2,10/2,63 m/s`).
4. **Phân biệt tốc độ so với nước và vận tốc tương đối thật với nạn nhân:** Bộ điều khiển hiện chỉ chặn tốc độ phao **so với nước** `≤ 0,85 m/s` ở vùng gần `≤ 3 m` (`v_contact` `p50 = p95 = 0,85 m/s` khi `vis_bias = 0`; tăng lên `p95 = 1,90 m/s` tại `1,5 m/s` nếu có sai số hệ thống `vis_bias = 1,0 m`). Khi tính đúng **vận tốc tương đối thật giữa phao và nạn nhân** tại lần đầu chạm `R ≤ 1,0 m` ngay ở kịch bản `vis_bias = 0` (`t_search = 60 s`, `rope = "drag"`), sóng ngang lệch pha và nhiễu dòng làm `p50/p95` đạt `1,05/1,66 m/s` (`55,9%` lượt `> 1 m/s`) ở `0,5 m/s`; `1,07/1,72 m/s` (`58,3% > 1 m/s`) ở `1,5 m/s`; và `1,17/1,92 m/s` (`68,4% > 1 m/s`) ở `2,5 m/s`. Vì vậy, ở Vòng 2–3 bắt buộc bọc mũi mềm giảm chấn, dùng lưới chắn chân vịt kín và bổ sung thuật toán hãm theo vận tốc tương đối ước lượng.

---

## 5. Bốn giả định ẩn và giới hạn của mô phỏng v5

- **(a) Miền xuất phát của nạn nhân:** Khởi tạo tại `px ∈ [−30, 30] m`, `py ∈ [25, 100] m` (tức nửa sông gần bờ đặt trạm trên sông rộng `200 m`).
- **(b) Giả định thời điểm xuất phát của phao:** `t_deploy = max(45 + u, t_search + u)` với `u ~ U(3, 8) s` (giả định khâu chuẩn bị/hạ phao diễn ra song song trong lúc UAV bay tìm kiếm).
- **(c) Các yếu tố vật lý & truyền thông chưa mô hình hóa:** Dùng `bias` GNSS (`1,5 m` cho mục tiêu, `2,0 m` cho phao) làm sai số định vị gộp; chưa mô phỏng độ trễ đường lệnh 5G (`cmd_delay = 0`), quán tính thủy động lực học của phao, gió mặt nước, chướng ngại vật (trụ cầu, tàu thuyền, rác nổi), lực bám/kéo của nạn nhân, khả năng UAV bỏ sót mục tiêu và thời gian báo động ban đầu.
- **(d) Đặc tính mô hình dây kéo theo (`rope = "drag"`):** Đầu dây trôi tự do theo dòng nước và chỉ bị kéo khi căng nên có xu hướng làm tăng tỷ lệ giữ `5 s` khi dây chùng — bắt buộc kiểm chứng thực nghiệm trong hồ ở Vòng 2.
