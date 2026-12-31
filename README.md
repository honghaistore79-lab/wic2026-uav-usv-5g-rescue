# Hệ thống UAV – Phao tự hành hỗ trợ tiếp cận người trôi trên sông qua mạng 5G công cộng

**Đội thi:** T2TC — Đại học Giao thông Vận tải TP. Hồ Chí Minh (UTH)

**Cuộc thi:** REV WIC 2026 (*Thách thức Đổi mới Sáng tạo Ứng dụng Công nghệ Vô tuyến — Chủ đề: Đổi mới sáng tạo trong ứng dụng công nghệ 5G*)

**Kho mã nguồn:** https://github.com/honghaistore79-lab/wic2026-uav-usv-5g-rescue

## Khai báo dữ liệu & phạm vi trung thực

* **Dữ liệu mô phỏng tổng hợp (`v6.1`):** Monte Carlo 2D (`SEED = 2026`, `N = 2.000` lượt/cấu hình, `dt = 0,1 s`, `t_max = 400 s`, 4 luồng ngẫu nhiên ghép cặp độc lập, khoảng tin cậy 95% Wilson, làm tròn chuẩn `0,5` lên). Bản `v6.1` giữ nguyên 100% phương trình vật lý/điều khiển của `v6` và bổ sung đồng hồ thời gian kể từ lúc USV bắt đầu chuyển động (`t_rope2 − t_deploy`).
* **Phạm vi kết quả:** Các mức trễ `0,2 / 0,8 / 2,0 s` là độ trễ quan sát giả định trong vòng điều khiển (không phải bằng chứng độ trễ 5G), và tỷ lệ đạt là tỷ lệ hình học 2D (không phải xác suất cứu sống thực tế). Các số liệu 4G/5G Việt Nam năm 2026 trích từ nguồn công khai trên đất liền (Opensignal 08/2026, i-Speed Bộ KH&CN/VNNIC 01/2026, nPerf 2026, Thông tư 51/2026/TT-BKHCN), chưa thay thế phép đo A/B sát mặt sông ở Vòng 2.

## Hướng dẫn tái lập kết quả (`v6.1`)

Yêu cầu Python 3.10+ với `numpy` và `matplotlib`:

```bash
pip install numpy matplotlib
python uav_usv_simulation_v6_1.py          # chạy đủ 220 cấu hình (~vài phút) -> simulation_v6.csv
python uav_usv_simulation_v6_1.py --quick  # chạy nhanh kiểm tra cấu trúc
python ve_hinh2.py                         # tái lập Hình 2 từ simulation_v6.csv -> hinh2_ket_qua_v6_1.png
```

> Lưu ý: Không tải thư mục `__pycache__/` hoặc file `.pyc` lên kho GitHub.

## Bảng tóm tắt kết quả chính (khớp Bảng 7 trong `wic-02-de-xuat-y-tuong-vong-1-T2TC.docx`)

Thiết lập chuẩn: `t_search = 60 s`, trễ quan sát `0,2 s` (`C_vis_200ms`), lệch pha sóng `135,8°`, dây nổi kéo sau `3 m` (`rope = "drag"`), `N = 2.000` lượt/cấu hình.

| Dòng chảy | Giữ ≤ 1 m (5 s) `[hit1]`: Cơ sở / Đề xuất | Dây 3 m ≤ 0,8 m (5 s) `[rope5]`: Cơ sở / Đề xuất (không dây) | Đạt 2 s ≤ 180 s (từ `t=0`) & `v_rel p95`: Cơ sở / Đề xuất |
| :--- | :---: | :---: | :---: |
| **0,5 m/s** | `99,9%` / `100,0%` | `100,0%` / `100,0%` (`97,4%`) | `100,0%` / `100,0%` (`1,50 → 1,35 m/s`) |
| **1,5 m/s** | `74,7%` / `91,6%` | `94,5%` / `100,0%` (`74,3%`) | `99,6%` / `100,0%` (`1,59 → 1,39 m/s`) |
| **2,5 m/s** | `39,4%` / `69,2%` | `70,3%` / `98,2%` (`45,6%`) | `73,3%` / `84,5%` (`1,81 → 1,56 m/s`) |

### Đồng hồ thời gian từ lúc USV bắt đầu chạy (`v6.1`, `proposed`, trung vị `t_deploy = 65,65 s`)

| Dòng chảy | Trung vị `t_rope2` từ `t = 0` (s) | Trung vị `t_rope2 − t_deploy` (s) | Đạt `≤ 120 s` từ lúc USV chạy | KTC Wilson 95% |
| :--- | :---: | :---: | :---: | :---: |
| **0,5 m/s** | `99,4` | `33,83` | `100,00%` | `99,81–100,00%` |
| **1,5 m/s** | `122,1` | `56,39` | `100,00%` | `99,81–100,00%` |
| **2,0 m/s** | `137,95` | `72,35` | `99,55%` | `99,15–99,76%` |
| **2,5 m/s** | `156,3` | `90,87` | `89,50%` | `88,08–90,77%` |

## Kết luận tách biến & giới hạn trung thực

1. **Nút thắt tìm kiếm (`t_search`):** Trung vị thời gian đạt dây `2 s` (từ `t = 0`) của bộ đề xuất ở `t_search = 0 / 60 / 120 s` là `83 / 99 / 166 s` (`0,5 m/s`), `99 / 122 / 217 s` (`1,5 m/s`) và `125 / 156 / 285 s` (`2,5 m/s`). Khi phát hiện muộn `120 s`, tỷ lệ đạt `≤ 180 s` từ báo động giảm còn `88,9%` (`0,5 m/s`), `3,9%` (`1,5 m/s`) và `0,0%` (`2,5 m/s`); quãng trôi trung vị tại `2,5 m/s` là `~350 m` (`60 s`) và `~631 m` (`120 s`).

2. **Vai trò của Kalman:** Khi GNSS đều `5 Hz`, Kalman (`C_gnss_only`: `47,8%` đến `32,9%`) tương đương bám thẳng (`B_5hz`: `48,7%` đến `31,2%`; ở `2,0–2,5 m/s` nhỉnh nhẹ `44,0% vs 43,2%` và `32,9% vs 31,2%`). Khi mất sóng dài (`20 s/tin`, `25%` rớt gói), Kalman nâng `rope2_180s` từ `11,6% / 0,1% / 0,0%` (`B_outage`) lên `51,7% / 44,4% / 25,9%` (`C_outage`).

3. **Độ trễ quan sát (`0,2 / 0,8 / 2,0 s` tại `1,5 m/s`):** Bộ `proposed` giữ `hit1` đạt `91,6%` (`0,2 s`), giảm xuống `48,8%` (`0,8 s`) và `7,3%` (`2,0 s`, so với `2,5%` của `base`); ở `2,0 s` hạ `v_rel p95` từ `2,99` xuống `1,69 m/s`, nhưng ở `0,8 s` tỷ lệ chạm `> 1 m/s` cao hơn cơ sở (`58,9%` vs `45,2%`).

4. **Giới hạn `0,85 m/s`, an toàn va chạm & độ nhạy pha:**
   * Trong `uav_usv_simulation_v6_1.py` (dòng `404–411`), giới hạn `≤ 0,85 m/s` ở vùng gần (`≤ 3 m`) mới áp cho thành phần tiến lại gần trước khi cộng vận tốc bám `f_w` (nên tổng vận tốc lệnh của `proposed` vẫn cắt ở trần `v_usv_max = 2,1–2,7 m/s`, còn `base` luôn giữ `≤ 0,85 m/s`). Khi kiểm chứng ép cứng tổng vận tốc lệnh của `proposed` `≤ 0,85 m/s` ở vùng gần, ưu thế bám thân `hit1` tại `2,5 m/s` vẫn còn (`59,4%` vs `39,4%`), nhưng tỷ lệ đạt `≤ 120 s` từ lúc phao chạy tại `2,0 m/s` giảm từ `99,55%` xuống `96,15%` và `rope2 ≤ 180 s` tại `2,5 m/s` giảm từ `84,5%` xuống `71,5%` (so với `73,3%` của cơ sở).
   * Ở `0,2 s` vẫn còn `42,0–48,4%` lượt chạm đầu `> 1 m/s` (tính đủ 5 mức dòng `0,5–2,5 m/s`); trong `30 s` sau chạm, tỷ lệ thời gian giữ `≤ 1 m` mới đạt `45,2–61,1%` (`≤ 3 m` đạt `88,7–95,4%`). Quét lệch pha sóng `0°–180°` ở `2,5 m/s`: `proposed` vượt trội ở pha lớn (`180°`: `60,5%` vs `31,1%`), còn ở pha `0°` cơ sở đạt `100,0%` với tỷ lệ chạm `> 1 m/s` thấp hơn (`13,0%` vs `23,1%`).

5. **Bốn giả định ẩn cần kiểm chứng thực nghiệm ở Vòng 2–3:** (a) nạn nhân xuất phát ở nửa sông gần trạm (`px ∈ [−30, 30] m, py ∈ [25, 100] m`); (b) chuẩn bị phao song song lúc tìm kiếm; (c) chưa mô phỏng trễ đường lệnh 5G, quán tính, gió, vật cản/lục bình, lực bám kéo hay thời gian báo động; (d) mô hình `rope = "drag"` có thể lạc quan khi dây chùng.

## Tài liệu tham khảo & nguồn công khai chính

* **Tiêu chuẩn & hạ tầng 5G:** 3GPP/ETSI TS 22.125 V18.1.0 (2024); Opensignal Vietnam (08/2026); Bộ KH&CN/VNNIC *i-Speed* (01/2026); nPerf Vietnam (2026); Thông tư `51/2026/TT-BKHCN`.
* **Pháp lý:** Nghị định `288/2025/NĐ-CP`; Thông tư `08/2021/TT-BTTTT` & `01/2025/TT-BKHCN`; Luật `91/2025/QH15` & Nghị định `356/2025/NĐ-CP`.
* **Nghiên cứu đối chiếu (DOI đã xác minh):**
  * Wang et al. (2023), *ISA Transactions* 137, 222–235 — `https://doi.org/10.1016/j.isatra.2023.01.007`
  * Zhang et al. (2024), *J. Mar. Sci. Eng.* 12(10), 1818 — `https://doi.org/10.3390/jmse12101818`
  * Srijiranon et al. (2026, Robobuoy), *Applied System Innovation* 9(1), 12 — `https://doi.org/10.3390/asi9010012`
  * Dong et al. (2025), *Sensors* 25(13), 4025 — `https://doi.org/10.3390/s25134025`
  * Wu et al. (2023), *J. Phys.: Conf. Ser.* 2618, 012003 — `https://doi.org/10.1088/1742-6596/2618/1/012003`
  * Bokern, Piotrowski & Steidel (2025), *J. Phys.: Conf. Ser.* 3123, 012034 — `https://doi.org/10.1088/1742-6596/3123/1/012034`
