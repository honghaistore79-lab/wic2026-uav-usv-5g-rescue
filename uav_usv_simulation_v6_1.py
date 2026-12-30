"""
Mô phỏng Monte Carlo 2D phao USV tiếp cận người trôi sông (v6.1 - bổ sung mốc thời gian từ lúc USV bắt đầu chuyển động).
Dữ liệu TỔNG HỢP, chưa kiểm chứng thực địa. v6.1 chỉ bổ sung KPI thời gian từ lúc USV bắt đầu chuyển động; không thay đổi mô hình vật lý hay phương trình điều khiển.

Cách chạy (cần numpy):
    python uav_usv_simulation_v6.py            # đầy đủ: 2000 lượt / cấu hình
    python uav_usv_simulation_v6.py --quick    # 400 lượt, xem nhanh (ghi ra file CSV khác)

Khác v5 (các chỗ sửa trong code có đánh dấu [v6]):
  Sửa lỗi
    * Kalman: P11 dùng P01 TRƯỚC cập nhật (v5 dùng P01 đã cập nhật).
    * Tiêu chí "liên tục >= N giây" đếm bằng số bước nguyên (v5 cộng dồn 0.1 nên đòi 5.1 s).
    * Tham số sai (mode, rope, ...) thì báo lỗi, không âm thầm chạy chế độ khác.
    * Độ trễ khai báo theo giây, đổi DT không làm đổi độ trễ.
    * Nhiễu môi trường, cảm biến, thị giác, phao có luồng ngẫu nhiên riêng, bước nào cũng rút:
      đổi bộ điều khiển hay t_search không làm đổi quỹ đạo nạn nhân (so sánh theo cặp).
  Đo đạc
    * v_rel: tốc độ phao SO VỚI NẠN NHÂN khi lần đầu cách <= 1 m (chưa gồm nhiễu trắng).
      v_cmd: tốc độ lệnh so với nước, chính là "v_contact" của v5.
    * Tiêu chí bám / dây chỉ tính khi nạn nhân đang nổi.
    * Khoảng tin cậy Wilson 95%; thời gian trung vị tính trên TẤT CẢ lượt (trống nếu < 50% đạt).
    * after30_1m / after30_3m: trong 30 s sau lần đầu đạt "<= 1 m suốt 5 s", % thời gian còn ở <= 1 m / 3 m.
    * Chế độ B dùng cùng quy luật tốc độ với C để so sánh công bằng.
  Bộ điều khiển pha cuối (tham số guidance)
    * "base"     : như v5.
    * "comp"     : bù trễ thị giác bằng quãng phao đã đi từ lúc chụp khung hình.
    * "ff"       : bộ lọc alpha-beta trên véc-tơ tương đối (đã gồm bù trễ) + bám theo vận tốc.
    * "proposed" : "ff" khi trễ <= 1 s, "comp" khi trễ lớn hơn (vận tốc ước lượng đã cũ).

Ba giả định CHƯA CÓ SỐ ĐO, ảnh hưởng mạnh tới kết quả (mặc định giữ như v5, có quét độ nhạy):
    * phase_offset: lệch pha dao động sóng phao - nạn nhân (v5: cos(θ+0.8) so với sin(θ) = 136°);
    * tip_motion  : đầu dây dao động ngang theo thân phao ("buoy");
    * wave_amp_v  : biên độ sóng tăng theo tốc độ dòng.
Giới hạn: chưa mô hình hoá quán tính phao, lực kéo/bám của người, gió, trụ cầu, tàu thuyền,
xác suất UAV bỏ sót, tầm liên lạc và pin.
"""

import argparse
import csv
import os
import sys
from multiprocessing import Pool

import numpy as np

SEED = 2026
N_TRIALS = 2000
RIVER_WIDTH = 200.0
T_MAX = 400.0
DT = 0.1
SPEEDS = (0.5, 1.0, 1.5, 2.0, 2.5)
ROPE_LEN = 3.0
V5_PHASE = 0.8 + np.pi / 2.0          # cos(θ + 0.8) = sin(θ + 0.8 + π/2)
PHASES_DEG = (0.0, float(np.degrees(0.8)), 90.0, float(np.degrees(V5_PHASE)), 180.0)

# [v6] bảng chế độ: chu kỳ tin (s), tỉ lệ rớt gói, có thị giác, trễ thị giác (s), có Kalman
MODES = {
    "B_5hz":        dict(period=0.2,  drop=0.02, vision=False, delay=0.2, kalman=False),
    "B_outage":     dict(period=20.0, drop=0.25, vision=False, delay=0.2, kalman=False),
    "C_outage":     dict(period=20.0, drop=0.25, vision=False, delay=0.2, kalman=True),
    "C_gnss_only":  dict(period=0.2,  drop=0.02, vision=False, delay=0.2, kalman=True),
    "C_vis_200ms":  dict(period=0.2,  drop=0.02, vision=True,  delay=0.2, kalman=True),
    "C_vis_800ms":  dict(period=0.2,  drop=0.02, vision=True,  delay=0.8, kalman=True),
    "C_vis_2000ms": dict(period=0.2,  drop=0.02, vision=True,  delay=2.0, kalman=True),
}
VIS_DROP = 0.08
GUIDANCE = ("base", "comp", "ff", "proposed")
ROPES = ("none", "v4", "drag")
TIP_MOTIONS = ("buoy", "still", "water")
ALPHA, BETA = 0.2, 0.02               # bộ lọc alpha-beta của guidance "ff"


def river_flow_true(y, v_mid):
    """Phân bố dòng chảy thực của môi trường (bộ điều khiển KHÔNG được gọi hàm này)."""
    y_c = np.clip(y, 0.0, RIVER_WIDTH)
    norm = (y_c - RIVER_WIDTH / 2.0) / (RIVER_WIDTH / 2.0)
    return v_mid * (0.3 + 0.7 * (1.0 - norm ** 2))


def solve_intercept_time(dx, dy, vpx, vpy, v_usv, v_flow_est):
    """Thời gian đón đầu nhỏ nhất (0 nếu không đón được), giới hạn 65 s."""
    rvx = vpx - v_flow_est
    rvy = vpy
    a = rvx**2 + rvy**2 - v_usv**2
    b = 2.0 * (dx * rvx + dy * rvy)
    c = dx**2 + dy**2

    linear = np.abs(a) < 1e-6
    t_lin = np.where(b < -1e-6, -c / np.where(linear & (b < -1e-6), b, -1.0), 0.0)

    disc = b**2 - 4.0 * a * c
    valid = (~linear) & (disc >= 0.0)
    sqrt_d = np.sqrt(np.maximum(disc, 0.0))
    denom = np.where(valid, 2.0 * a, 1.0)
    t1 = (-b - sqrt_d) / denom
    t2 = (-b + sqrt_d) / denom

    inf = 1e9
    t_quad = np.minimum(np.where(t1 > 0, t1, inf), np.where(t2 > 0, t2, inf))
    t_quad = np.where(t_quad < inf, t_quad, 0.0)

    t_out = np.where(linear, np.maximum(t_lin, 0.0), np.where(valid, t_quad, 0.0))
    return np.clip(t_out, 0.0, 65.0)


def wrap_angle(a):
    return (a + np.pi) % (2.0 * np.pi) - np.pi


def point_to_segment_dist(px, py, ax, ay, bx, by):
    """Khoảng cách ngắn nhất từ điểm (px, py) tới đoạn thẳng A->B."""
    abx, aby = bx - ax, by - ay
    apx, apy = px - ax, py - ay
    ab2 = abx * abx + aby * aby + 1e-12
    t = np.clip((apx * abx + apy * aby) / ab2, 0.0, 1.0)
    return np.hypot(px - (ax + t * abx), py - (ay + t * aby))


def kf_update(pos, vel, p00, p01, p11, z, got, r_meas):
    """[v6] Cập nhật Kalman một trục, trạng thái [vị trí, vận tốc]; dùng chung cho x và y."""
    s = p00 + r_meas
    k0, k1 = p00 / s, p01 / s
    innov = z - pos
    new_p11 = np.maximum(0.01, p11 - k1 * p01)     # p01 ở đây là giá trị TRƯỚC cập nhật
    return (np.where(got, pos + k0 * innov, pos),
            np.where(got, vel + k1 * innov, vel),
            np.where(got, p00 * (1.0 - k0), p00),
            np.where(got, p01 * (1.0 - k0), p01),
            np.where(got, new_p11, p11))


def speed_limit(dist, v_max, term_cap):
    """Trần tốc độ pha cuối theo khoảng cách ước lượng."""
    return np.where(dist <= 3.0, term_cap, np.minimum(v_max, 0.45 * dist))


def wilson_ci(p, n, z=1.96):
    """Khoảng tin cậy Wilson 95% cho tỉ lệ p (trả về %)."""
    den = 1.0 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1.0 - p) / n + z * z / (4 * n * n)) / den
    return 100.0 * max(0.0, mid - half), 100.0 * min(1.0, mid + half)


def resolve_guidance(mode, guidance):
    """'proposed' chọn thuật toán theo độ trễ; chế độ không có thị giác luôn là 'base'."""
    if mode not in MODES:
        raise ValueError(f"mode không hợp lệ: {mode!r}; chọn trong {list(MODES)}")
    if guidance not in GUIDANCE:
        raise ValueError(f"guidance không hợp lệ: {guidance!r}; chọn trong {GUIDANCE}")
    if not MODES[mode]["vision"]:
        return "base"
    if guidance == "proposed":
        return "ff" if MODES[mode]["delay"] <= 1.0 else "comp"
    return guidance


def simulate(v_mid, mode="C_vis_200ms", guidance="proposed", rope="drag", t_search=60.0,
             vis_bias=0.0, sigma_vis=0.30, n_trials=N_TRIALS, seed=SEED, t_max=T_MAX,
             term_cap=0.85, phase_offset=V5_PHASE, tip_motion="buoy", wave_amp_v=None,
             alpha=ALPHA, beta=BETA, keep_trials=False, trace=None):
    """
    Chạy n_trials lượt cho một cấu hình.

    Chế độ (mode):
      B_5hz / B_outage   : bám toạ độ mới nhất, 5 Hz (2% rớt) / 20 s một tin (25% rớt)
      C_outage           : Kalman đón đầu, 20 s một tin (25% rớt)
      C_gnss_only        : Kalman đón đầu, GNSS 5 Hz, không thị giác
      C_vis_200ms/800ms/2000ms : Kalman + dẫn thị giác pha cuối (khung hình 10 Hz, rớt 8%)
    keep_trials=True trả thêm mảng từng lượt; trace=i ghi quỹ đạo của lượt thứ i.
    """
    guidance = resolve_guidance(mode, guidance)
    if rope not in ROPES:
        raise ValueError(f"rope không hợp lệ: {rope!r}; chọn trong {ROPES}")
    if tip_motion not in TIP_MOTIONS:
        raise ValueError(f"tip_motion không hợp lệ: {tip_motion!r}; chọn trong {TIP_MOTIONS}")

    cfg = MODES[mode]
    use_visual, use_kalman, pkt_drop = cfg["vision"], cfg["kalman"], cfg["drop"]
    update_steps = int(round(cfg["period"] / DT))     # [v6] tính từ giây
    delay_steps = int(round(cfg["delay"] / DT))
    n2, n5 = int(round(2.0 / DT)), int(round(5.0 / DT))

    rng = np.random.default_rng(seed)        # điều kiện ban đầu: giống hệt v5
    rng2 = np.random.default_rng(seed + 1)   # sai số hệ thống thị giác + lần phát hiện đầu
    # [v6] luồng riêng cho từng nguồn nhiễu theo thời gian
    rng_env, rng_gnss, rng_vis, rng_boat = [np.random.default_rng([seed, k]) for k in (1, 2, 3, 4)]

    px = rng.uniform(-30.0, 30.0, size=n_trials)
    py = rng.uniform(25.0, 100.0, size=n_trials)
    bx = np.zeros(n_trials)
    by = np.zeros(n_trials)
    b_heading = np.full(n_trials, np.pi / 2.0)

    # 45 s cất cánh/thả phao (giả định chạy song song với tìm kiếm) + 3-8 s xác nhận
    t_deploy = 45.0 + rng.uniform(3.0, 8.0, size=n_trials)
    v_usv_max = rng.uniform(2.1, 2.7, size=n_trials)
    if t_search > 0:
        t_deploy = np.maximum(t_deploy, t_search + (t_deploy - 45.0))
    bias_vx = rng2.normal(0.0, vis_bias, size=n_trials)
    bias_vy = rng2.normal(0.0, vis_bias, size=n_trials)
    tipx, tipy = np.zeros(n_trials), np.full(n_trials, -ROPE_LEN)
    max_yaw_step = np.deg2rad(60.0) * DT

    flow_scale = rng.uniform(0.85, 1.15, size=n_trials)
    wave_phase = rng.uniform(0.0, 2.0 * np.pi, size=n_trials)
    wave_freq = rng.uniform(0.35, 0.75, size=n_trials)
    amp_v = v_mid if wave_amp_v is None else wave_amp_v
    wave_amp_y = rng.uniform(0.25, 0.65, size=n_trials) * (0.6 + 0.35 * amp_v)

    # Sai lệch GNSS tương quan dài + jitter
    s_p_bias, s_p_jit = 1.5 * np.sqrt(0.8), 1.5 * np.sqrt(0.2)
    s_b_bias, s_b_jit = 2.0 * np.sqrt(0.8), 2.0 * np.sqrt(0.2)
    p_bias_x = rng.normal(0.0, s_p_bias, size=n_trials)
    p_bias_y = rng.normal(0.0, s_p_bias, size=n_trials)
    b_bias_x = rng.normal(0.0, s_b_bias, size=n_trials)
    b_bias_y = rng.normal(0.0, s_b_bias, size=n_trials)

    submerge_timer = np.zeros(n_trials)
    p_submerge_start = (0.012 + 0.006 * v_mid) * DT

    last_mx = px + p_bias_x + rng.normal(0.0, s_p_jit, size=n_trials)
    last_my = py + p_bias_y + rng.normal(0.0, s_p_jit, size=n_trials)
    kf_x, kf_y = last_mx.copy(), last_my.copy()
    kf_vx, kf_vy = np.zeros(n_trials), np.zeros(n_trials)
    p00 = np.full(n_trials, 2.25)
    p01 = np.zeros(n_trials)
    p11 = np.full(n_trials, 4.0)
    p00_y = np.full(n_trials, 2.25)
    p01_y = np.zeros(n_trials)
    p11_y = np.full(n_trials, 4.0)
    q_pos, q_vel, r_meas = 0.03, 0.02, 0.45

    buf_len = max(25, delay_steps + 3)
    vis_dx_buf = np.zeros((buf_len, n_trials))
    vis_dy_buf = np.zeros((buf_len, n_trials))
    vis_valid_buf = np.zeros((buf_len, n_trials), dtype=bool)
    last_vis_dx = np.zeros(n_trials)
    last_vis_dy = np.zeros(n_trials)
    last_vis_age = np.full(n_trials, 99.0)

    # [v6] quãng phao tự đi theo lệnh (để bù trễ) và trạng thái bộ lọc alpha-beta
    cum_x, cum_y = np.zeros(n_trials), np.zeros(n_trials)
    cum_buf_x = np.zeros((buf_len, n_trials))
    cum_buf_y = np.zeros((buf_len, n_trials))
    cap_x, cap_y = np.zeros(n_trials), np.zeros(n_trials)
    f_rx, f_ry = np.zeros(n_trials), np.zeros(n_trials)       # véc-tơ tương đối đã lọc
    f_wx, f_wy = np.zeros(n_trials), np.zeros(n_trials)       # vận tốc nhiễu tương đối ước lượng
    f_step = np.full(n_trials, -1e9)                          # bước chụp của khung gần nhất
    f_cx, f_cy = np.zeros(n_trials), np.zeros(n_trials)

    reach5 = np.zeros(n_trials, dtype=bool)
    n_hold1 = np.zeros(n_trials, dtype=int)                   # [v6] bộ đếm số bước nguyên
    n_rope = np.zeros(n_trials, dtype=int)
    hit1 = np.zeros(n_trials, dtype=bool)      # R <= 1.0 m liên tục >= 5 s
    rope2 = np.zeros(n_trials, dtype=bool)     # dây hoặc thân phao <= 0.8 m liên tục >= 2 s
    rope5 = np.zeros(n_trials, dtype=bool)     # dây hoặc thân phao <= 0.8 m liên tục >= 5 s
    t_hit1 = np.full(n_trials, np.nan)
    t_rope2 = np.full(n_trials, np.nan)
    t_rope5 = np.full(n_trials, np.nan)
    x_rope2 = np.full(n_trials, np.nan)
    v_rel = np.full(n_trials, np.nan)
    v_cmd_contact = np.full(n_trials, np.nan)

    rope_sway_phase = rng.uniform(0.0, 2.0 * np.pi, size=n_trials)
    n_after = int(round(30.0 / DT))           # [v6] theo dõi 30 s sau lần đạt đầu tiên
    after_n, after_1, after_3 = [np.zeros(n_trials, dtype=int) for _ in range(3)]
    rx, ry = np.full(n_trials, np.nan), np.full(n_trials, np.nan)
    path = []

    n_steps = int(round(t_max / DT))
    first_step = int(round(t_search / DT))
    for step in range(1, n_steps + 1):
        t = step * DT

        # [v6] rút toàn bộ nhiễu của bước, mọi cấu hình rút như nhau
        sub_u = rng_env.random(n_trials)
        sub_len = rng_env.uniform(4.0, 8.0, size=n_trials)
        turb = rng_env.normal(0.0, 0.25, size=n_trials)
        pkt_u = rng_gnss.random(n_trials)
        gj_x = rng_gnss.normal(0.0, s_p_jit, size=n_trials)
        gj_y = rng_gnss.normal(0.0, s_p_jit, size=n_trials)
        vis_u = rng_vis.random(n_trials)
        vn_x = rng_vis.normal(0.0, sigma_vis, size=n_trials)
        vn_y = rng_vis.normal(0.0, sigma_vis, size=n_trials)
        bj_x = rng_boat.normal(0.0, s_b_jit, size=n_trials)
        bj_y = rng_boat.normal(0.0, s_b_jit, size=n_trials)
        wave_noise = rng_boat.normal(0.0, 0.18, size=n_trials)
        x_noise = rng_boat.normal(0.0, 0.15, size=n_trials)

        # --- Nạn nhân ---
        start_sub = (submerge_timer <= 0.0) & (sub_u < p_submerge_start)
        submerge_timer = np.where(start_sub, sub_len, np.maximum(0.0, submerge_timer - DT))
        visible = submerge_timer <= 0.0

        v_p_flow = river_flow_true(py, v_mid) * flow_scale
        vy_p_wave = wave_amp_y * np.sin(wave_freq * t + wave_phase)
        px = px + (v_p_flow + turb) * DT
        py = np.clip(py + vy_p_wave * DT, 2.0, RIVER_WIDTH - 2.0)

        # --- Ước lượng vị trí nạn nhân ---
        if first_step > 0 and step == first_step:       # phát hiện lần đầu
            last_mx = px + p_bias_x + rng2.normal(0.0, s_p_jit, size=n_trials)
            last_my = py + p_bias_y + rng2.normal(0.0, s_p_jit, size=n_trials)
            kf_x, kf_y = last_mx.copy(), last_my.copy()
        if use_kalman and step > first_step:
            kf_x = kf_x + kf_vx * DT
            kf_y = kf_y + kf_vy * DT
            p00, p01, p11 = p00 + 2 * DT * p01 + (DT**2) * p11 + q_pos * DT, p01 + DT * p11, p11 + q_vel * DT
            p00_y, p01_y, p11_y = (p00_y + 2 * DT * p01_y + (DT**2) * p11_y + q_pos * DT,
                                   p01_y + DT * p11_y, p11_y + q_vel * DT)

        if step > first_step and step % update_steps == 0:
            got = visible & (pkt_u >= pkt_drop)
            zx = px + p_bias_x + gj_x
            zy = py + p_bias_y + gj_y
            last_mx = np.where(got, zx, last_mx)
            last_my = np.where(got, zy, last_my)
            if use_kalman:
                kf_x, kf_vx, p00, p01, p11 = kf_update(kf_x, kf_vx, p00, p01, p11, zx, got, r_meas)
                kf_y, kf_vy, p00_y, p01_y, p11_y = kf_update(kf_y, kf_vy, p00_y, p01_y, p11_y, zy, got, r_meas)

        # --- Véc-tơ tương đối từ thị giác, có độ trễ ---
        w_idx = step % buf_len
        vis_dx_buf[w_idx] = (px - bx) + bias_vx + vn_x
        vis_dy_buf[w_idx] = (py - by) + bias_vy + vn_y
        vis_valid_buf[w_idx] = use_visual & (step > first_step) & visible & (vis_u >= VIS_DROP)
        cum_buf_x[w_idx] = cum_x
        cum_buf_y[w_idx] = cum_y

        r_idx = (step - delay_steps) % buf_len
        got_vis = (step > delay_steps) & vis_valid_buf[r_idx]
        last_vis_dx = np.where(got_vis, vis_dx_buf[r_idx], last_vis_dx)
        last_vis_dy = np.where(got_vis, vis_dy_buf[r_idx], last_vis_dy)
        last_vis_age = np.where(got_vis, delay_steps * DT, last_vis_age + DT)
        cap_x = np.where(got_vis, cum_buf_x[r_idx], cap_x)
        cap_y = np.where(got_vis, cum_buf_y[r_idx], cap_y)

        if guidance == "ff":   # [v6] alpha-beta, đã trừ chuyển động do lệnh của chính phao
            cap_step = step - delay_steps
            gap = (cap_step - f_step) * DT
            upd = got_vis & (gap <= 3.0)
            new = got_vis & (gap > 3.0)
            pred_x = f_rx + f_wx * gap - (cum_buf_x[r_idx] - f_cx)
            pred_y = f_ry + f_wy * gap - (cum_buf_y[r_idx] - f_cy)
            inn_x = vis_dx_buf[r_idx] - pred_x
            inn_y = vis_dy_buf[r_idx] - pred_y
            gain_v = beta / np.clip(gap, DT, 3.0)
            f_rx = np.where(upd, pred_x + alpha * inn_x, np.where(new, vis_dx_buf[r_idx], f_rx))
            f_ry = np.where(upd, pred_y + alpha * inn_y, np.where(new, vis_dy_buf[r_idx], f_ry))
            f_wx = np.where(upd, f_wx + gain_v * inn_x, np.where(new, 0.0, f_wx))
            f_wy = np.where(upd, f_wy + gain_v * inn_y, np.where(new, 0.0, f_wy))
            f_step = np.where(got_vis, cap_step, f_step)
            f_cx = np.where(got_vis, cum_buf_x[r_idx], f_cx)
            f_cy = np.where(got_vis, cum_buf_y[r_idx], f_cy)

        # --- Điều khiển và chuyển động phao ---
        deployed = t > t_deploy
        if np.any(deployed):
            bx_est = bx + b_bias_x + bj_x
            by_est = by + b_bias_y + bj_y

            if not use_kalman:
                dx_g = last_mx - bx_est
                dy_g = last_my - by_est
                est_dist = np.hypot(dx_g, dy_g) + 1e-9
                des_ux, des_uy = dx_g / est_dist, dy_g / est_dist
                # [v6] cùng quy luật tốc độ với chế độ C
                v_cmd = np.where(est_dist <= 5.0,
                                 np.minimum(0.90 * est_dist, speed_limit(est_dist, v_usv_max, term_cap)),
                                 v_usv_max)
            else:
                dx0 = kf_x - bx_est
                dy0 = kf_y - by_est
                gnss_dist = np.hypot(dx0, dy0) + 1e-9

                in_vis = use_visual & (gnss_dist <= 12.0) & (last_vis_age <= 3.0)
                if guidance == "comp":
                    rel_x = last_vis_dx - (cum_x - cap_x)
                    rel_y = last_vis_dy - (cum_y - cap_y)
                elif guidance == "ff":
                    age = (step - f_step) * DT
                    rel_x = f_rx + f_wx * age - (cum_x - f_cx)
                    rel_y = f_ry + f_wy * age - (cum_y - f_cy)
                else:
                    rel_x, rel_y = last_vis_dx, last_vis_dy
                dx_eff = np.where(in_vis, rel_x, dx0)
                dy_eff = np.where(in_vis, rel_y, dy0)
                est_dist = np.hypot(dx_eff, dy_eff) + 1e-9

                # Ước lượng dòng chảy từ kf_vx, KHÔNG gọi river_flow_true()
                v_b_flow_est = np.clip(kf_vx, 0.0, 3.5)
                t_int = solve_intercept_time(dx0, dy0, kf_vx, kf_vy, v_usv_max, v_b_flow_est)
                tx = kf_x + kf_vx * t_int
                ty = np.clip(kf_y + kf_vy * t_int, 0.0, RIVER_WIDTH)
                int_dx = (tx - bx_est) - v_b_flow_est * t_int
                int_dy = ty - by_est
                int_norm = np.hypot(int_dx, int_dy) + 1e-9

                # Pha cuối: bám tỉ lệ (kp = 0.9) có trần tốc độ
                term_vx = 0.90 * dx_eff
                term_vy = 0.90 * dy_eff
                term_spd = np.hypot(term_vx, term_vy) + 1e-9
                term_scale = np.minimum(1.0, speed_limit(est_dist, v_usv_max, term_cap) / term_spd)
                term_ux = term_vx * term_scale
                term_uy = term_vy * term_scale
                if guidance == "ff":   # [v6] cộng vận tốc cần để "đi cùng" nạn nhân
                    term_ux = term_ux + np.where(in_vis, f_wx, 0.0)
                    term_uy = term_uy + np.where(in_vis, f_wy, 0.0)
                    limit = np.minimum(1.0, v_usv_max / (np.hypot(term_ux, term_uy) + 1e-9))
                    term_ux, term_uy = term_ux * limit, term_uy * limit

                use_term = in_vis | (gnss_dist <= 5.0)
                ux_des = np.where(use_term, term_ux, v_usv_max * int_dx / int_norm)
                uy_des = np.where(use_term, term_uy, v_usv_max * int_dy / int_norm)
                v_cmd = np.hypot(ux_des, uy_des)
                des_ux = ux_des / (v_cmd + 1e-9)
                des_uy = uy_des / (v_cmd + 1e-9)

            des_heading = np.arctan2(des_uy, des_ux)
            d_ang = wrap_angle(des_heading - b_heading)
            b_heading = np.where(deployed, wrap_angle(b_heading + np.clip(d_ang, -max_yaw_step, max_yaw_step)),
                                 b_heading)
            ux = np.where(deployed, v_cmd * np.cos(b_heading), 0.0)
            uy = np.where(deployed, v_cmd * np.sin(b_heading), 0.0)

            v_b_real = river_flow_true(by, v_mid) * flow_scale
            usv_wave_det = 0.55 * wave_amp_y * np.sin(wave_freq * t + wave_phase + phase_offset)
            usv_wave_y = usv_wave_det + wave_noise
            bx = np.where(deployed, bx + (ux + v_b_real + x_noise) * DT, bx)
            by = np.where(deployed, np.clip(by + (uy + usv_wave_y) * DT, 0.0, RIVER_WIDTH), by)
            cum_x = cum_x + ux * DT
            cum_y = cum_y + uy * DT

            true_dist = np.hypot(px - bx, py - by)
            reach5 |= deployed & (true_dist <= 5.0)

            # --- Dây nổi 3 m ---
            if rope == "drag":
                tip_vy = {"buoy": usv_wave_y, "still": 0.0, "water": vy_p_wave}[tip_motion]
                tipx = np.where(deployed, tipx + river_flow_true(tipy, v_mid) * flow_scale * DT, bx)
                tipy = np.where(deployed, tipy + tip_vy * DT, by - ROPE_LEN)
                d = np.hypot(tipx - bx, tipy - by)
                k = np.minimum(1.0, ROPE_LEN / (d + 1e-12))
                tipx, tipy = bx + (tipx - bx) * k, by + (tipy - by) * k
                rx, ry = tipx, tipy
            elif rope == "v4":
                rel_water_ang = np.where(np.hypot(ux, uy) > 0.15, np.arctan2(-uy, -ux), 0.0)
                rope_ang = rel_water_ang + np.deg2rad(20.0) * np.sin(0.5 * t + rope_sway_phase)
                rx = bx + ROPE_LEN * np.cos(rope_ang)
                ry = by + ROPE_LEN * np.sin(rope_ang)
            else:
                rx, ry = bx, by
            rope_dist = point_to_segment_dist(px, py, bx, by, rx, ry)

            # --- [v6] tốc độ khi lần đầu cách <= 1 m ---
            first = deployed & np.isnan(v_rel) & (true_dist <= 1.0)
            v_cmd_contact = np.where(first, np.hypot(ux, uy), v_cmd_contact)
            v_rel = np.where(first, np.hypot(ux + v_b_real - v_p_flow, uy + usv_wave_det - vy_p_wave), v_rel)

            # --- Tiêu chí ([v6] đếm bước, chỉ tính khi nạn nhân đang nổi) ---
            n_hold1 = np.where(deployed & visible & (true_dist <= 1.0), n_hold1 + 1, 0)
            newly = (~hit1) & (n_hold1 >= n5)
            hit1 |= newly
            t_hit1 = np.where(newly, t - (n5 - 1) * DT, t_hit1)
            post = hit1 & ~newly & (after_n < n_after)
            after_n += post
            after_1 += post & (true_dist <= 1.0)
            after_3 += post & (true_dist <= 3.0)

            n_rope = np.where(deployed & visible & (rope_dist <= 0.8), n_rope + 1, 0)
            newly = (~rope2) & (n_rope >= n2)
            rope2 |= newly
            t_rope2 = np.where(newly, t - (n2 - 1) * DT, t_rope2)
            x_rope2 = np.where(newly, px, x_rope2)
            newly = (~rope5) & (n_rope >= n5)
            rope5 |= newly
            t_rope5 = np.where(newly, t - (n5 - 1) * DT, t_rope5)

        if trace is not None:
            on = bool(deployed[trace])
            path.append((t, px[trace], py[trace], bx[trace], by[trace],
                         rx[trace] if on else np.nan, ry[trace] if on else np.nan,
                         float(on), float(visible[trace])))

    out = {"reach5": 100.0 * np.mean(reach5)}
    for name, hit, t0 in (("hit1", hit1, t_hit1), ("rope2", rope2, t_rope2), ("rope5", rope5, t_rope5)):
        p = float(np.mean(hit))
        lo, hi = wilson_ci(p, n_trials)
        t50 = float(np.median(np.where(hit, t0, np.inf)))     # [v6] lượt trượt = vô hạn
        out.update({name: 100.0 * p, f"{name}_lo": lo, f"{name}_hi": hi,
                    f"t50_{name}": t50 if np.isfinite(t50) else float("nan")})
    # v6 giữ lại KPI cũ tính từ đầu toàn kịch bản; không được hiểu là thời gian từ lúc USV chạy.
    out["rope2_180s"] = 100.0 * np.mean(rope2 & (t_rope2 <= 180.0))

    # [v6.1] Bổ sung đồng hồ tính từ thời điểm USV bắt đầu chuyển động.
    # Lượt không đạt rope2 được tính là vô hạn, giống quy ước của t50_rope2.
    t_rope2_from_deploy = np.where(rope2, t_rope2 - t_deploy, np.inf)
    out["t_deploy_p50"] = float(np.median(t_deploy))
    t50_from_deploy = float(np.median(t_rope2_from_deploy))
    out["t50_rope2_from_deploy"] = t50_from_deploy if np.isfinite(t50_from_deploy) else float("nan")
    out["rope2_120s_from_deploy"] = 100.0 * float(np.mean(t_rope2_from_deploy <= 120.0))
    out["rope2_180s_from_deploy"] = 100.0 * float(np.mean(t_rope2_from_deploy <= 180.0))
    n120 = int(np.sum(t_rope2_from_deploy <= 120.0))
    lo120, hi120 = wilson_ci(n120 / n_trials, n_trials)
    out["rope2_120s_from_deploy_lo"] = lo120
    out["rope2_120s_from_deploy_hi"] = hi120

    touched = ~np.isnan(v_rel)
    some = bool(touched.any())
    out["contact"] = 100.0 * np.mean(touched)
    out["v_cmd_p50"] = float(np.median(v_cmd_contact[touched])) if some else float("nan")
    out["v_rel_p50"] = float(np.median(v_rel[touched])) if some else float("nan")
    out["v_rel_p95"] = float(np.percentile(v_rel[touched], 95)) if some else float("nan")
    out["v_rel_over1"] = 100.0 * float(np.mean(v_rel[touched] > 1.0)) if some else float("nan")
    out["x_rope2_p50"] = float(np.median(x_rope2[rope2])) if rope2.any() else float("nan")

    full = after_n == n_after                 # chỉ tính lượt còn đủ 30 s trước khi hết mô phỏng
    for name, count in (("after30_1m", after_1), ("after30_3m", after_3)):
        out[name] = 100.0 * float(np.mean(count[full])) / n_after if full.any() else float("nan")
    if keep_trials:
        out["trials"] = {"hit1": hit1, "t_hit1": t_hit1, "rope2": rope2, "rope5": rope5, "t_rope2": t_rope2.copy(), "t_deploy": t_deploy.copy()}
    if trace is not None:
        names = ("t", "px", "py", "bx", "by", "rx", "ry", "deployed", "visible")
        out["path"] = dict(zip(names, np.array(path).T))
    return out


# ---------------------------------------------------------------- thí nghiệm
def experiments():
    """Sinh (tên thí nghiệm, v_mid, tham số). Cấu hình gốc: thị giác 200 ms, dây 'drag', t_search 60 s."""
    base = dict(mode="C_vis_200ms", guidance="proposed", rope="drag", t_search=60.0, vis_bias=0.0,
                phase_offset=V5_PHASE, tip_motion="buoy", wave_amp_v=None)
    for v in SPEEDS:
        for ts in (0.0, 30.0, 60.0, 120.0):
            yield "search", v, dict(base, t_search=ts)
        for m in ("B_outage", "C_outage", "B_5hz", "C_gnss_only"):
            yield "ablation", v, dict(base, mode=m)
        for m in ("C_vis_200ms", "C_vis_800ms", "C_vis_2000ms"):
            for g in GUIDANCE:
                yield "guidance", v, dict(base, mode=m, guidance=g)
        for r in ROPES:
            yield "rope", v, dict(base, rope=r)
        for b in (0.0, 0.5, 1.0):
            yield "vis_bias", v, dict(base, vis_bias=b)
        for g in ("base", "proposed"):
            for deg in PHASES_DEG:
                yield "sens_phase", v, dict(base, guidance=g, phase_offset=float(np.radians(deg)))
            for tm in TIP_MOTIONS:
                yield "sens_tip", v, dict(base, guidance=g, tip_motion=tm)
            yield "sens_amp", v, dict(base, guidance=g, wave_amp_v=1.5)


def _key(v, kw, n_trials):
    k = dict(kw, guidance=resolve_guidance(kw["mode"], kw["guidance"]))
    k["phase_offset"] = round(k["phase_offset"], 9)
    return (v, n_trials) + tuple(sorted(k.items()))


def _work(job):
    key, v, kw, n_trials = job
    return key, simulate(v, n_trials=n_trials, **kw)


def main():
    ap = argparse.ArgumentParser(description="Chạy toàn bộ thí nghiệm v6 và ghi CSV.")
    ap.add_argument("--quick", action="store_true", help="400 lượt mỗi cấu hình")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="số tiến trình song song")
    ap.add_argument("--out", default=None, help="mặc định simulation_v6.csv (hoặc ..._quick.csv)")
    args = ap.parse_args()
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    args.out = args.out or ("simulation_v6_quick.csv" if args.quick else "simulation_v6.csv")
    n_trials = 400 if args.quick else N_TRIALS

    runs = list(experiments())
    jobs = {}
    for _, v, kw in runs:                       # [v6] cấu hình trùng chỉ chạy một lần
        jobs.setdefault(_key(v, kw, n_trials), (v, kw))
    todo = [(key, v, kw, n_trials) for key, (v, kw) in jobs.items()]
    print(f"{len(runs)} dòng kết quả, {len(todo)} cấu hình khác nhau, {args.jobs} tiến trình")
    results = {}
    with Pool(args.jobs) as pool:
        for i, (key, res) in enumerate(pool.imap_unordered(_work, todo), 1):
            results[key] = res
            if i % 25 == 0 or i == len(todo):
                print(f"  xong {i}/{len(todo)}", flush=True)

    rows = []
    for exp, v, kw in runs:
        res = results[_key(v, kw, n_trials)]
        row = {"exp": exp, "v_mid": v, "mode": kw["mode"], "guidance": kw["guidance"], "rope": kw["rope"],
               "t_search": kw["t_search"], "vis_bias": kw["vis_bias"],
               "phase_deg": round(float(np.degrees(kw["phase_offset"])), 1), "tip_motion": kw["tip_motion"],
               "wave_amp_v": "v_mid" if kw["wave_amp_v"] is None else kw["wave_amp_v"], "n_trials": n_trials}
        row.update({k: ("" if np.isnan(x) else round(float(x), 3)) for k, x in res.items()})
        rows.append(row)
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("đã ghi", args.out)


if __name__ == "__main__":
    main()
