# Hệ thống UAV – Phao tự hành hỗ trợ tiếp cận người trôi trên sông qua mạng 5G công cộng (REV WIC 2026)

Kho mã nguồn minh chứng PoC mô phỏng Monte Carlo 2D (`uav_usv_simulation_v5.py`) đi kèm hồ sơ Đề xuất ý tưởng Vòng 1 cuộc thi **Thách thức Đổi mới Sáng tạo Ứng dụng Công nghệ Vô tuyến (REV WIC-2026)**.

> **Khai báo dữ liệu:** Toàn bộ kết quả trong kho này là **dữ liệu mô phỏng tổng hợp** (`SEED = 2026`, `N = 2.000` lượt/cấu hình), chưa phải số đo thực địa. Các hạng mục đo A/B 4G/5G ven sông, thử hồ và phỏng vấn nhân sự cứu hộ thuộc kế hoạch kiểm chứng 30–90 ngày tiếp theo.

## 1. Cấu trúc kho mã nguồn

- `uav_usv_simulation_v5.py`: Mã nguồn mô phỏng Monte Carlo 2D hoàn toàn không biết trước vị trí thật và không biết hàm phân bố dòng chảy thật (*zero-oracle*).
- `simulation_v5.csv` *(tự sinh sau khi chạy mã)*: Bảng tổng hợp kết quả 75 kịch bản tách biến (`search`, `ablation`, `rope`, `vis_bias`).

## 2. Hướng dẫn chạy tái lập kết quả

### Yêu cầu môi trường
- Python `>= 3.9`
- Thư viện: `numpy` (`pip install numpy`)

### Chạy toàn bộ 75 kịch bản của hồ sơ
```bash
python uav_usv_simulation_v5.py
```

*Lưu ý:* Quá trình chạy đầy đủ 75 cấu hình (`2.000` lượt × `400 s`, bước thời gian `dt = 0,1 s`) mất khoảng **4–5 phút** trên CPU phổ thông và tự động xuất file `simulation_v5.csv` cùng thư mục.

### Chạy nhanh kiểm tra 1 cấu hình mẫu (~4 giây)
```bash
python -c "import uav_usv_simulation_v5 as s; print(s.simulate(1.5, 'C_vis_200ms', rope='drag', t_search=60.0, t_max=400.0))"
```

## 3. Tóm tắt kết quả chính (khớp Bảng Mục 8 trong hồ sơ)

Các thiết lập chung: sông rộng `200 m`, triển khai phao `45 s` + trực ban xác nhận `3–8 s`, tốc độ phao `2,1–2,7 m/s`, nạn nhân chìm ngắt quãng `4–8 s`, dây phao nổi dài `3 m`. Tiêu chí chính: đưa thân phao hoặc dây phao nổi cách nạn nhân `≤ 0,8 m` liên tục `≥ 2 s` (tính trong `180 s` kể từ lúc báo động).

| Tốc độ dòng chảy | Trung vị thời gian đạt `≤ 0,8 m` (2 s) khi phát hiện sau `0 / 60 / 120 s` | Tỷ lệ đạt `≤ 180 s` (phát hiện 60 s): Bám thẳng / `+Kalman` / `+Thị giác 200 ms` | Tỷ lệ giữ `≤ 0,8 m` liên tục 5 s (phát hiện 60 s): Không dây / Dây thẳng / Dây kéo theo |
| :--- | :---: | :---: | :---: |
| **0,5 m/s** | 82 / 98 / 165 s | 51,7% / 47,5% / **100,0%** | 93,5% / 95,3% / 100,0% |
| **1,5 m/s** | 99 / 122 / 217 s | 50,7% / 50,0% / **99,7%** | 49,5% / 52,8% / 94,0% |
| **2,5 m/s** | 128 / 161 / 290 s | 35,3% / 37,4% / **76,8%** | 20,5% / 23,1% / 70,1% |

### Các phát hiện tách biến quan trọng
1. **Ảnh hưởng thời gian tìm kiếm (`t_search`)**: Nếu UAV phát hiện sau `120 s`, ở dòng `≥ 1,5 m/s` hệ thống hầu như không kịp đạt mốc `180 s`.
2. **Vai trò Kalman vs. Dẫn thị giác**: Khi GNSS cập nhật liên tục (`5 Hz`), bộ lọc Kalman không cải thiện đáng kể so với bám thẳng; dẫn thị giác pha cuối mới là thành phần quyết định. Kalman phát huy tác dụng khi mất liên lạc dài (`20 s/tin`).
3. **Tách biến độ trễ công bằng (giữ cố định 5 Hz, 2% rớt gói GNSS, 8% rớt ảnh)**: Tại dòng `1,5 m/s`, tỷ lệ chạm thân phao `R ≤ 1,0 m (5 s)` giảm từ **73,3%** (`200 ms`) xuống **34,9%** (`800 ms`) và chỉ còn **2,4%** (`2.000 ms`, mô phỏng trễ RTMP).
4. **Cảnh báo rủi ro sai số hệ thống thị giác (`vis_bias = 1,0 m`)**: Tại dòng `1,5 m/s`, tốc độ phao so với nước ở thời điểm chạm `≤ 1 m` tại phân vị 95% (`v_contact_p95`) tăng lên **1,90 m/s**, vượt ngưỡng an toàn `< 1 m/s` — cho thấy cần hiệu chỉnh góc nhìn/camera kỹ ở giai đoạn thử nghiệm hồ.

## 4. Giới hạn đã ghi nhận của mô phỏng

Mô phỏng 2D hiện **chưa** tính đến: quán tính thủy động lực học của phao, lực kéo/bám của nạn nhân, gió mặt nước, chướng ngại vật (trụ cầu, tàu thuyền, rác nổi), khả năng nạn nhân chìm hẳn dưới nước, và xác suất UAV bỏ sót mục tiêu. Các yếu tố này sẽ được kiểm chứng trong giai đoạn chế tạo phao MVP và thử nghiệm thực địa Vòng 2–3.
