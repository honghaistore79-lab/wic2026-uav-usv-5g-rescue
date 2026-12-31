"""
Tái lập Hình 2 trong hồ sơ REV WIC 2026 (Đội T2TC) trực tiếp từ simulation_v6.csv.

Cách chạy:
    python uav_usv_simulation_v6_1.py    # sinh simulation_v6.csv (2.000 lượt / cấu hình)
    python ve_hinh2.py                   # xuất hinh2_ket_qua_v6_1.png
"""

import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

CSV_PATH = "simulation_v6.csv"
OUT_PNG = "hinh2_ket_qua_v6_1.png"
SPEEDS = [0.5, 1.0, 1.5, 2.0, 2.5]


def get_series(rows, exp, metric, **where):
    vals = []
    for sp in SPEEDS:
        matches = [
            float(r[metric]) for r in rows
            if r["exp"] == exp
            and abs(float(r["v_mid"]) - sp) < 1e-6
            and all(r[k] == v for k, v in where.items())
        ]
        if len(matches) != 1:
            raise SystemExit(f"Không tìm thấy đúng 1 dòng cho {exp}, v_mid={sp}, {where}")
        vals.append(matches[0])
    return vals


def main():
    with open(CSV_PATH, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    fmt_pct = lambda v: f"{v:.1f}%".replace(".", ",")
    comma = FuncFormatter(lambda x, _: f"{x:g}".replace(".", ","))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.edgecolor": "#94A3B8",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#E2E8F0",
        "grid.linewidth": 0.8,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.05), dpi=180, sharey=True)

    # Panel (A): Bộ đề xuất (v6.1) vs Cơ sở (v5) & vai trò dây nổi 3 m
    y_rope5 = get_series(rows, "guidance", "rope5", mode="C_vis_200ms", guidance="proposed")
    y_hit1_prop = get_series(rows, "guidance", "hit1", mode="C_vis_200ms", guidance="proposed")
    y_norope = get_series(rows, "rope", "rope5", rope="none")
    y_hit1_base = get_series(rows, "guidance", "hit1", mode="C_vis_200ms", guidance="base")

    ax1.plot(SPEEDS, y_rope5, "-s", color="#1E3A8A", lw=2.3, ms=6.5, label="Dây 3 m ≤ 0,8 m (5 s) — Đề xuất (v6.1)")
    ax1.plot(SPEEDS, y_hit1_prop, "-o", color="#0EA5E9", lw=2.3, ms=6.5, label="Thân ≤ 1 m (5 s) — Đề xuất (v6.1)")
    ax1.plot(SPEEDS, y_norope, "--^", color="#EA580C", lw=2.1, ms=6.5, label="Không dây ≤ 0,8 m (5 s) — Đề xuất (v6.1)")
    ax1.plot(SPEEDS, y_hit1_base, ":d", color="#4F46E5", lw=2.1, ms=6.5, label="Thân ≤ 1 m (5 s) — Cơ sở (v5)")

    for y_arr, color, dy in (
        (y_rope5, "#1E3A8A", 0),
        (y_hit1_prop, "#0EA5E9", 0),
        (y_norope, "#EA580C", 2),
        (y_hit1_base, "#4F46E5", -3),
    ):
        ax1.annotate(fmt_pct(y_arr[-1]), (2.5, y_arr[-1]), xytext=(7, dy), textcoords="offset points",
                     va="center", fontsize=9.5, fontweight="bold", color=color)

    ax1.set_title("(A) Bộ đề xuất (v6.1) vs Cơ sở (v5) & Vai trò dây 3 m", fontsize=11, fontweight="bold", pad=10)
    ax1.set_ylabel("Tỷ lệ đạt (%)", fontsize=10.5)
    ax1.set_xlabel("Tốc độ dòng giữa sông (m/s)", fontsize=10.5)
    ax1.set_xticks(SPEEDS)
    ax1.xaxis.set_major_formatter(comma)
    ax1.set_xlim(0.35, 2.95)
    ax1.set_ylim(-5, 108)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8.8, columnspacing=1.2)

    # Panel (B): Tách biến dẫn đường (đạt dây 2 s trong <= 180 s từ báo động)
    y_c200 = get_series(rows, "guidance", "rope2_180s", mode="C_vis_200ms", guidance="proposed")
    y_b5hz = get_series(rows, "ablation", "rope2_180s", mode="B_5hz")
    y_cout = get_series(rows, "ablation", "rope2_180s", mode="C_outage")
    y_bout = get_series(rows, "ablation", "rope2_180s", mode="B_outage")

    ax2.plot(SPEEDS, y_c200, "-o", color="#0F766E", lw=2.3, ms=6.5, label="Kalman + Thị giác biên 0,2 s (Đề xuất v6.1)")
    ax2.plot(SPEEDS, y_b5hz, "--s", color="#2563EB", lw=2.1, ms=6.5, label="Bám thẳng GNSS 5 Hz (không thị giác)")
    ax2.plot(SPEEDS, y_cout, "-^", color="#EA580C", lw=2.1, ms=6.5, label="Kalman khi mất sóng (20 s/tin)")
    ax2.plot(SPEEDS, y_bout, ":x", color="#64748B", lw=2.1, ms=6.5, label="Bám thẳng khi mất sóng (20 s/tin)")

    for y_arr, color, dy in (
        (y_c200, "#0F766E", 0),
        (y_b5hz, "#2563EB", 4),
        (y_cout, "#EA580C", -5),
        (y_bout, "#64748B", 5),
    ):
        ax2.annotate(fmt_pct(y_arr[-1]), (2.5, y_arr[-1]), xytext=(7, dy), textcoords="offset points",
                     va="center", fontsize=9.5, fontweight="bold", color=color)

    ax2.set_title("(B) Tách biến dẫn đường: Đạt dây 2 s trong ≤ 180 s", fontsize=11, fontweight="bold", pad=10)
    ax2.set_xlabel("Tốc độ dòng giữa sông (m/s)", fontsize=10.5)
    ax2.set_xticks(SPEEDS)
    ax2.xaxis.set_major_formatter(comma)
    ax2.set_xlim(0.35, 2.95)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8.8, columnspacing=1.0)

    fig.tight_layout(rect=(0, 0.14, 1, 1), w_pad=2.2)
    fig.savefig(OUT_PNG, dpi=180, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("Đã xuất", OUT_PNG)


if __name__ == "__main__":
    main()