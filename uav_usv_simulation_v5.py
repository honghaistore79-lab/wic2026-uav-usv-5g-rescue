"""
Mô phỏng Monte Carlo 2D phao USV tiếp cận người trôi sông (v5, SEED = 2026). Dữ liệu TỔNG HỢP, chưa kiểm chứng thực địa.

Khác v4:
  * t_search: chưa có số đo vị trí nạn nhân cho tới khi UAV phát hiện (v4 ngầm đặt = 0).
  * rope="drag": đầu dây trôi cùng nước, chỉ bị phao kéo khi dây căng (gần đúng chuẩn tĩnh);
    "v4": đoạn thẳng đổi hướng tức thời; "none": không dây.
  * vis_bias: sai số hệ thống của véc-tơ thị giác; mode "B_5hz": bám thẳng, không Kalman.
  * v_contact: tốc độ phao so với nước khi lần đầu cách tâm nạn nhân <= 1 m.
Với t_search=0, rope="v4", vis_bias=0, T_MAX=220 kết quả trùng v4.
Giới hạn: chưa mô hình hoá quán tính phao, lực kéo/bám của người, gió, trụ cầu, tàu thuyền, xác suất UAV bỏ sót.
"""

import csv
import numpy as np

SEED = 2026
N_TRIALS = 2000
RIVER_WIDTH = 200.0
T_MAX = 220.0
DT = 0.1
SPEEDS = np.array([0.5, 1.0, 1.5, 2.0, 2.5])
ROPE_LEN = 3.0


def river_flow_true(y, v_mid):
    """Hàm phân bố dòng chảy thực tế của môi trường (bộ điều khiển KHÔNG được gọi hàm này)."""
    y_c = np.clip(y, 0.0, RIVER_WIDTH)
    norm = (y_c - RIVER_WIDTH / 2.0) / (RIVER_WIDTH / 2.0)
    return v_mid * (0.3 + 0.7 * (1.0 - norm ** 2))


def solve_intercept_time(dx, dy, vpx, vpy, v_usv, v_flow_est):
    rvx = vpx - v_flow_est
    rvy = vpy
    a = rvx**2 + rvy**2 - v_usv**2
    b = 2.0 * (dx * rvx + dy * rvy)
    c = dx**2 + dy**2

    linear = np.abs(a) < 1e-6
    t_lin = np.where(b < -1e-6, -c / np.where(linear, b, -1.0), 0.0)

    disc = b**2 - 4.0 * a * c
    valid = (~linear) & (disc >= 0.0)
    sqrt_d = np.sqrt(np.maximum(disc, 0.0))
    denom = np.where(valid, 2.0 * a, 1.0)
    t1 = (-b - sqrt_d) / denom
    t2 = (-b + sqrt_d) / denom

    inf = 1e9
    t1_pos = np.where(t1 > 0, t1, inf)
    t2_pos = np.where(t2 > 0, t2, inf)
    t_quad = np.minimum(t1_pos, t2_pos)
    t_quad = np.where(t_quad < inf, t_quad, 0.0)

    t_out = np.where(linear, np.maximum(t_lin, 0.0), np.where(valid, t_quad, 0.0))
    return np.clip(t_out, 0.0, 65.0)


def wrap_angle(a):
    return (a + np.pi) % (2.0 * np.pi) - np.pi


def point_to_segment_dist(px, py, ax, ay, bx, by):
    """Khoảng cách ngắn nhất từ điểm (px, py) tới đoạn thẳng A->B."""
    abx = bx - ax
    aby = by - ay
    apx = px - ax
    apy = py - ay
    ab2 = abx * abx + aby * aby + 1e-12
    t = np.clip((apx * abx + apy * aby) / ab2, 0.0, 1.0)
    cx = ax + t * abx
    cy = ay + t * aby
    return np.hypot(px - cx, py - cy)


def simulate(v_mid, mode, sigma_vis=0.30, n_trials=N_TRIALS, seed=SEED,
                t_search=0.0, rope="v4", vis_bias=0.0, t_max=T_MAX):
    """
    Các chế độ (tách biến độ trễ công bằng):
      - "B_outage"   : Bám tọa độ mới nhất, 20 s/tin + 25% rớt gói (chỉ GNSS)
      - "C_outage"   : Kalman đón đầu, 20 s/tin + 25% rớt gói (chỉ GNSS)
      - "C_gnss_only": Kalman đón đầu, 5 Hz GNSS, 2% rớt gói (không dẫn thị giác)
      - "C_vis_200ms": Kalman + dẫn thị giác pha cuối trễ 200 ms (5 Hz, 2% GNSS drop, 8% vis drop)
      - "C_vis_800ms": Giống hệt C_vis_200ms, CHỈ đổi độ trễ thị giác -> 800 ms
      - "C_vis_2000ms": Giống hệt C_vis_200ms, CHỈ đổi độ trễ thị giác -> 2000 ms (mô phỏng trễ RTMP)
    """
    rng = np.random.default_rng(seed)
    rng2 = np.random.default_rng(seed + 1)  # không làm lệch chuỗi ngẫu nhiên của v4

    px = rng.uniform(-30.0, 30.0, size=n_trials)
    py = rng.uniform(25.0, 100.0, size=n_trials)
    bx = np.zeros(n_trials)
    by = np.zeros(n_trials)
    b_heading = np.full(n_trials, np.pi / 2.0)

    # Triển khai thực tế: 45 s cất cánh/thả phao + 3–8 s trực ban xác nhận
    t_deploy = 45.0 + rng.uniform(3.0, 8.0, size=n_trials)
    v_usv_max = rng.uniform(2.1, 2.7, size=n_trials)
    if t_search > 0:  # phao chỉ xuất phát sau khi đã phát hiện và xác nhận
        t_deploy = np.maximum(t_deploy, t_search + (t_deploy - 45.0))
    bias_vx = rng2.normal(0.0, vis_bias, size=n_trials)
    bias_vy = rng2.normal(0.0, vis_bias, size=n_trials)
    tipx, tipy = np.zeros(n_trials), np.full(n_trials, -ROPE_LEN)
    v_contact = np.full(n_trials, np.nan)
    max_yaw_step = np.deg2rad(60.0) * DT

    flow_scale = rng.uniform(0.85, 1.15, size=n_trials)
    wave_phase = rng.uniform(0.0, 2.0 * np.pi, size=n_trials)
    wave_freq = rng.uniform(0.35, 0.75, size=n_trials)
    wave_amp_y = rng.uniform(0.25, 0.65, size=n_trials) * (0.6 + 0.35 * v_mid)

    # Bias GNSS tương quan dài (~3 phút) + jitter
    s_p_bias, s_p_jit = 1.5 * np.sqrt(0.8), 1.5 * np.sqrt(0.2)
    s_b_bias, s_b_jit = 2.0 * np.sqrt(0.8), 2.0 * np.sqrt(0.2)
    p_bias_x = rng.normal(0.0, s_p_bias, size=n_trials)
    p_bias_y = rng.normal(0.0, s_p_bias, size=n_trials)
    b_bias_x = rng.normal(0.0, s_b_bias, size=n_trials)
    b_bias_y = rng.normal(0.0, s_b_bias, size=n_trials)

    # Tách biến công bằng: mọi chế độ 5 Hz dùng chung update_steps=2, pkt_drop=0.02, vis_drop=0.08
    if mode == "B_5hz":
        update_steps = 2
        pkt_drop = 0.02
        use_visual = False
        vis_delay_steps = 2
        vis_drop = 1.0
    elif mode in ("B_outage", "C_outage"):
        update_steps = int(round(20.0 / DT))
        pkt_drop = 0.25
        use_visual = False
        vis_delay_steps = 2
        vis_drop = 1.0
    elif mode == "C_gnss_only":
        update_steps = int(round(0.2 / DT))
        pkt_drop = 0.02
        use_visual = False
        vis_delay_steps = 2
        vis_drop = 1.0
    elif mode == "C_vis_200ms":
        update_steps = int(round(0.2 / DT))
        pkt_drop = 0.02
        use_visual = True
        vis_delay_steps = 2   # 200 ms
        vis_drop = 0.08
    elif mode == "C_vis_800ms":
        update_steps = int(round(0.2 / DT))
        pkt_drop = 0.02
        use_visual = True
        vis_delay_steps = 8   # 800 ms (chỉ đổi độ trễ)
        vis_drop = 0.08
    elif mode == "C_vis_2000ms":
        update_steps = int(round(0.2 / DT))
        pkt_drop = 0.02
        use_visual = True
        vis_delay_steps = 20  # 2000 ms (chỉ đổi độ trễ, mô phỏng RTMP)
        vis_drop = 0.08
    else:
        raise ValueError(mode)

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

    buf_len = max(25, vis_delay_steps + 3)
    vis_dx_buf = np.zeros((buf_len, n_trials))
    vis_dy_buf = np.zeros((buf_len, n_trials))
    vis_valid_buf = np.zeros((buf_len, n_trials), dtype=bool)
    last_vis_dx = np.zeros(n_trials)
    last_vis_dy = np.zeros(n_trials)
    last_vis_age = np.full(n_trials, 99.0)

    # Bộ đếm tiêu chí khớp 100% với tên biến và mô tả
    reach5 = np.zeros(n_trials, dtype=bool)
    hold1_dur = np.zeros(n_trials)
    hit1_hold5 = np.zeros(n_trials, dtype=bool)    # R <= 1.0 m liên tục >= 5.0 s
    rope_dur = np.zeros(n_trials)
    rope_08m_2s = np.zeros(n_trials, dtype=bool)   # dây 3 m hoặc thân phao <= 0.8 m liên tục >= 2.0 s
    rope_08m_5s = np.zeros(n_trials, dtype=bool)   # dây 3 m hoặc thân phao <= 0.8 m liên tục >= 5.0 s
    t_hit1 = np.full(n_trials, np.nan)
    t_rope2 = np.full(n_trials, np.nan)
    t_rope5 = np.full(n_trials, np.nan)

    # Góc lệch dây do nhiễu xoáy nước (mỗi lượt có lệch chậm theo sóng)
    rope_sway_phase = rng.uniform(0.0, 2.0 * np.pi, size=n_trials)

    n_steps = int(round(t_max / DT))
    first_step = int(round(t_search / DT))
    for step in range(1, n_steps + 1):
        t = step * DT

        start_sub = (submerge_timer <= 0.0) & (rng.random(n_trials) < p_submerge_start)
        submerge_timer = np.where(start_sub, rng.uniform(4.0, 8.0, size=n_trials), np.maximum(0.0, submerge_timer - DT))
        visible = submerge_timer <= 0.0

        v_p_flow = river_flow_true(py, v_mid) * flow_scale
        vy_p_wave = wave_amp_y * np.sin(wave_freq * t + wave_phase)
        vx_p_turb = rng.normal(0.0, 0.25, size=n_trials)
        px = px + (v_p_flow + vx_p_turb) * DT
        py = np.clip(py + vy_p_wave * DT, 2.0, RIVER_WIDTH - 2.0)

        if first_step > 0 and step == first_step:  # phát hiện lần đầu: khởi tạo bộ ước lượng
            last_mx = px + p_bias_x + rng2.normal(0.0, s_p_jit, size=n_trials)
            last_my = py + p_bias_y + rng2.normal(0.0, s_p_jit, size=n_trials)
            kf_x, kf_y = last_mx.copy(), last_my.copy()
        if not mode.startswith("B_") and step > first_step:
            kf_x += kf_vx * DT
            kf_y += kf_vy * DT
            p00, p01, p11 = p00 + 2 * DT * p01 + (DT**2) * p11 + q_pos * DT, p01 + DT * p11, p11 + q_vel * DT
            p00_y, p01_y, p11_y = p00_y + 2 * DT * p01_y + (DT**2) * p11_y + q_pos * DT, p01_y + DT * p11_y, p11_y + q_vel * DT

        if step > first_step and step % update_steps == 0:
            got = visible & (rng.random(n_trials) >= pkt_drop)
            zx = px + p_bias_x + rng.normal(0.0, s_p_jit, size=n_trials)
            zy = py + p_bias_y + rng.normal(0.0, s_p_jit, size=n_trials)
            last_mx = np.where(got, zx, last_mx)
            last_my = np.where(got, zy, last_my)

            if not mode.startswith("B_"):
                sx = p00 + r_meas
                k0x, k1x = p00 / sx, p01 / sx
                ix = zx - kf_x
                kf_x = np.where(got, kf_x + k0x * ix, kf_x)
                kf_vx = np.where(got, kf_vx + k1x * ix, kf_vx)
                p00 = np.where(got, p00 * (1.0 - k0x), p00)
                p01 = np.where(got, p01 * (1.0 - k0x), p01)
                p11 = np.where(got, np.maximum(0.01, p11 - k1x * p01), p11)

                sy = p00_y + r_meas
                k0y, k1y = p00_y / sy, p01_y / sy
                iy = zy - kf_y
                kf_y = np.where(got, kf_y + k0y * iy, kf_y)
                kf_vy = np.where(got, kf_vy + k1y * iy, kf_vy)
                p00_y = np.where(got, p00_y * (1.0 - k0y), p00_y)
                p01_y = np.where(got, p01_y * (1.0 - k0y), p01_y)
                p11_y = np.where(got, np.maximum(0.01, p11_y - k1y * p01_y), p11_y)

        # Véc-tơ tương đối từ thị giác (với sai số sigma_vis)
        w_idx = step % buf_len
        vis_ok_now = use_visual & (step > first_step) & visible & (rng.random(n_trials) >= vis_drop)
        vis_dx_buf[w_idx] = (px - bx) + bias_vx + rng.normal(0.0, sigma_vis, size=n_trials)
        vis_dy_buf[w_idx] = (py - by) + bias_vy + rng.normal(0.0, sigma_vis, size=n_trials)
        vis_valid_buf[w_idx] = vis_ok_now

        r_idx = (step - vis_delay_steps) % buf_len
        got_vis = (step > vis_delay_steps) & vis_valid_buf[r_idx]
        last_vis_dx = np.where(got_vis, vis_dx_buf[r_idx], last_vis_dx)
        last_vis_dy = np.where(got_vis, vis_dy_buf[r_idx], last_vis_dy)
        last_vis_age = np.where(got_vis, vis_delay_steps * DT, last_vis_age + DT)

        deployed = t > t_deploy
        if np.any(deployed):
            bx_est = bx + b_bias_x + rng.normal(0.0, s_b_jit, size=n_trials)
            by_est = by + b_bias_y + rng.normal(0.0, s_b_jit, size=n_trials)

            if mode.startswith("B_"):
                dx_g = last_mx - bx_est
                dy_g = last_my - by_est
                est_dist = np.hypot(dx_g, dy_g) + 1e-9
                des_ux, des_uy = dx_g / est_dist, dy_g / est_dist
                v_cmd = np.where(est_dist <= 3.0, np.minimum(0.85, v_usv_max * est_dist / 3.0), v_usv_max)
            else:
                dx0 = kf_x - bx_est
                dy0 = kf_y - by_est
                gnss_dist = np.hypot(dx0, dy0) + 1e-9

                # Ngưỡng hết hạn dữ liệu thị giác 3,0 s để không tắt giả tạo chế độ trễ 2,0 s
                in_vis = use_visual & (gnss_dist <= 12.0) & (last_vis_age <= 3.0)
                dx_eff = np.where(in_vis, last_vis_dx, dx0)
                dy_eff = np.where(in_vis, last_vis_dy, dy0)
                est_dist = np.hypot(dx_eff, dy_eff) + 1e-9

                # 100% zero-oracle: ước lượng dòng chảy từ kf_vx, KHÔNG gọi river_flow_true()
                v_b_flow_est = np.clip(kf_vx, 0.0, 3.5)
                t_int = solve_intercept_time(dx0, dy0, kf_vx, kf_vy, v_usv_max, v_b_flow_est)
                tx = kf_x + kf_vx * t_int
                ty = np.clip(kf_y + kf_vy * t_int, 0.0, RIVER_WIDTH)
                int_dx = (tx - bx_est) - v_b_flow_est * t_int
                int_dy = ty - by_est
                int_norm = np.hypot(int_dx, int_dy) + 1e-9

                # Dẫn pha cuối: giảm tốc độ tương đối < 1,0 m/s ở 3 m cuối và giữ vị trí < 0,85 m/s
                kp_term = 0.90
                term_vx = kp_term * dx_eff
                term_vy = kp_term * dy_eff
                term_spd = np.hypot(term_vx, term_vy) + 1e-9
                max_term_spd = np.where(est_dist <= 3.0, 0.85, np.minimum(v_usv_max, 0.45 * est_dist))
                term_scale = np.minimum(1.0, max_term_spd / term_spd)
                term_ux = term_vx * term_scale
                term_uy = term_vy * term_scale

                use_term = in_vis | (gnss_dist <= 5.0)
                ux_des = np.where(use_term, term_ux, v_usv_max * int_dx / int_norm)
                uy_des = np.where(use_term, term_uy, v_usv_max * int_dy / int_norm)
                v_cmd = np.hypot(ux_des, uy_des)
                des_ux = ux_des / (v_cmd + 1e-9)
                des_uy = uy_des / (v_cmd + 1e-9)

            des_heading = np.arctan2(des_uy, des_ux)
            d_ang = wrap_angle(des_heading - b_heading)
            b_heading = np.where(deployed, wrap_angle(b_heading + np.clip(d_ang, -max_yaw_step, max_yaw_step)), b_heading)

            ux = np.where(deployed, v_cmd * np.cos(b_heading), 0.0)
            uy = np.where(deployed, v_cmd * np.sin(b_heading), 0.0)

            v_b_real = river_flow_true(by, v_mid) * flow_scale
            usv_wave_y = 0.55 * wave_amp_y * np.cos(wave_freq * t + wave_phase + 0.8) + rng.normal(0.0, 0.18, size=n_trials)
            bx = np.where(deployed, bx + (ux + v_b_real + rng.normal(0.0, 0.15, size=n_trials)) * DT, bx)
            by = np.where(deployed, np.clip(by + (uy + usv_wave_y) * DT, 0.0, RIVER_WIDTH), by)

            true_dist = np.hypot(px - bx, py - by)
            reach5 |= (deployed & (true_dist <= 5.0))

            # Mô hình dây nổi 3 m kéo lệch theo dòng nước tương đối (-ux, -uy) + độ lệch ngang ±20 độ do xoáy sóng
            rel_water_ang = np.where(np.hypot(ux, uy) > 0.15, np.arctan2(-uy, -ux), 0.0)
            rope_ang = rel_water_ang + np.deg2rad(20.0) * np.sin(0.5 * t + rope_sway_phase)
            rx = bx + ROPE_LEN * np.cos(rope_ang)
            ry = by + ROPE_LEN * np.sin(rope_ang)
            if rope == "drag":
                tipx = np.where(deployed, tipx + river_flow_true(tipy, v_mid) * flow_scale * DT, bx)
                tipy = np.where(deployed, tipy + usv_wave_y * DT, by - ROPE_LEN)
                d = np.hypot(tipx - bx, tipy - by)
                k = np.minimum(1.0, ROPE_LEN / (d + 1e-12))
                tipx, tipy = bx + (tipx - bx) * k, by + (tipy - by) * k
                rx, ry = tipx, tipy
            elif rope == "none":
                rx, ry = bx, by
            rope_dist = point_to_segment_dist(px, py, bx, by, rx, ry)
            first = deployed & np.isnan(v_contact) & (true_dist <= 1.0)
            v_contact = np.where(first, np.hypot(ux, uy), v_contact)

            # Tiêu chí 1: Chạm thân phao trực tiếp R <= 1,0 m liên tục >= 5,0 s
            in1 = deployed & (true_dist <= 1.0)
            hold1_dur = np.where(in1, hold1_dur + DT, 0.0)
            newly_hit1 = (~hit1_hold5) & (hold1_dur >= 5.0)
            hit1_hold5 |= newly_hit1
            t_hit1 = np.where(newly_hit1, t - 5.0, t_hit1)

            # Tiêu chí 2: Dây phao nổi 3 m hoặc thân phao trong <= 0,8 m (tính cả 2,0 s và 5,0 s)
            in_rope = deployed & (rope_dist <= 0.8)
            rope_dur = np.where(in_rope, rope_dur + DT, 0.0)

            newly_rope2 = (~rope_08m_2s) & (rope_dur >= 2.0)
            rope_08m_2s |= newly_rope2
            t_rope2 = np.where(newly_rope2, t - 2.0, t_rope2)

            newly_rope5 = (~rope_08m_5s) & (rope_dur >= 5.0)
            rope_08m_5s |= newly_rope5
            t_rope5 = np.where(newly_rope5, t - 5.0, t_rope5)

    return {
        "reach5": 100.0 * np.mean(reach5),
        "hit1_hold5": 100.0 * np.mean(hit1_hold5),
        "rope_08m_2s": 100.0 * np.mean(rope_08m_2s),
        "rope_08m_5s": 100.0 * np.mean(rope_08m_5s),
        "rope2_180s": 100.0 * np.mean(np.nan_to_num(t_rope2, nan=1e9) <= 180.0),
        "v_contact_p50": float(np.nanmedian(v_contact)),
        "v_contact_p95": float(np.nanpercentile(v_contact, 95)),
        "med_t1": float(np.nanmedian(t_hit1)) if np.any(hit1_hold5) else float("nan"),
        "med_t_rope2": float(np.nanmedian(t_rope2)) if np.any(rope_08m_2s) else float("nan"),
        "med_t_rope5": float(np.nanmedian(t_rope5)) if np.any(rope_08m_5s) else float("nan"),
    }


def main():
    """Chạy toàn bộ thí nghiệm của hồ sơ và ghi ra simulation_v5.csv."""
    base = dict(mode="C_vis_200ms", rope="drag", t_max=400.0)
    runs = []
    for v in SPEEDS:
        for ts in (0.0, 30.0, 60.0, 120.0):
            runs.append(("search", v, dict(base, t_search=ts)))
        for m in ("B_5hz", "C_gnss_only", "C_vis_200ms", "C_vis_800ms", "C_vis_2000ms"):
            runs.append(("ablation", v, dict(base, mode=m, t_search=60.0)))
        for r in ("none", "v4", "drag"):
            runs.append(("rope", v, dict(base, rope=r, t_search=60.0)))
        for bias in (0.0, 0.5, 1.0):
            runs.append(("vis_bias", v, dict(base, vis_bias=bias, t_search=60.0)))
    rows = []
    for exp, v, kw in runs:
        r = simulate(v, **kw)
        rows.append({"exp": exp, "v_mid": v, **{k: kw.get(k, 0.0) for k in ("mode", "rope", "t_search", "vis_bias")}, **r})
    with open("simulation_v5.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
