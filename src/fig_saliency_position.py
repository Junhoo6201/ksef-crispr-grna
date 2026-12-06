#!/usr/bin/env python3
"""그림 — 서열 위치별 기여 비중 (Saliency).

본문 문장을 그림으로 옮긴 것이다 —
  「편집 효율은 PAM에 가까운 쪽(시드 영역, 위치 11–20)에 집중되었고,
   활성 유지율은 고르게 분포하였다」

규칙
  (1) 수치를 손으로 적지 않는다. out/figure_data.json 을 읽어 그린다.
  (2) out/phase4_summary.json 의 원시값에서 다시 계산해 교차확인하고,
      0.05%p 이상 어긋나면 그리지 않고 중단한다 (프로젝트 규칙 §3).
  (3) 색은 명세 1절 팔레트의 역할에서만 가져온다. 새로 고르지 않는다.
  (4) 가운뎃점·대시를 쓰지 않는다. 기호(Y1, Y2) 대신 이름으로 적는다.
"""
import json
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import Rectangle

for _p in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"):
    if pathlib.Path(_p).exists():
        fm.fontManager.addfont(_p)

HERE = pathlib.Path(__file__).resolve().parent
OUT_DIRS = [HERE.parent / "out", HERE / "out"]
OUT = next((d for d in OUT_DIRS if (d / "figure_data.json").exists()), None)
if OUT is None:
    raise SystemExit("[중단] figure_data.json 을 찾지 못했다: " + " · ".join(map(str, OUT_DIRS)))

# ---- 1. 그릴 값을 읽는다 (손으로 적지 않는다)
FD = json.loads((OUT / "figure_data.json").read_text(encoding="utf-8"))["fig4_saliency"]
POS = FD["positions"]
EFF = [100 * v for v in FD["position_importance_normalized"]["eff"]]
FID = [100 * v for v in FD["position_importance_normalized"]["fid"]]

# ---- 2. 원시값에서 다시 계산해 교차확인한다
RAW = json.loads((OUT / "phase4_summary.json").read_text(encoding="utf-8"))["pos_importance"]
for name, drawn, raw in (("편집 효율", EFF, RAW["eff"]), ("활성 유지율", FID, RAW["fid"])):
    s = sum(raw)
    recomputed = [100 * x / s for x in raw]
    gap = max(abs(a - b) for a, b in zip(drawn, recomputed))
    if gap > 0.05:
        raise SystemExit(f"[중단] {name}: figure_data 와 원시 재계산이 {gap:.3f}%p 어긋난다")
    print(f"  교차확인 {name}: 최대 차이 {gap:.4f}%p")

SEED0 = 10                                   # 시드 영역 = 위치 11~20 (0-기준 10부터)
SEED_EFF, SEED_FID = sum(EFF[SEED0:]), sum(FID[SEED0:])
FLAT = 100.0 / len(POS)                      # 완전히 고르면 한 자리가 차지하는 몫
TOP_EFF = sorted(range(len(POS)), key=lambda i: -EFF[i])[:3]
TOP_FID = sorted(range(len(POS)), key=lambda i: -FID[i])[:3]

# ---- 3. 팔레트 (명세 1절)
S1, S2 = "#2a78d6", "#eb6834"                # 계열 1 / 계열 2
INK, MUTED = "#0b0b0b", "#8a8985"
SURF, GRID, AXIS = "#fcfcfb", "#e8e7e3", "#c9c8c2"

W_MM, H_MM = 170.0, 66.0
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": ["Noto Sans CJK KR", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False,
})

fig, ax = plt.subplots(figsize=(W_MM * MM, H_MM * MM), dpi=300, layout="constrained")
fig.patch.set_facecolor(SURF); ax.set_facecolor(SURF)

# 시드 영역 음영 — 막대보다 뒤에 둔다
ax.add_patch(Rectangle((SEED0 + 0.5, 0), len(POS) - SEED0, 100,
                       facecolor="#f0efec", edgecolor="none", zorder=0))

bw = 0.40
x = range(len(POS))
ax.bar([i - bw / 2 for i in x], EFF, bw, color=S1, label="편집 효율", zorder=3)
ax.bar([i + bw / 2 for i in x], FID, bw, color=S2, label="활성 유지율", zorder=3)

# 완전히 고를 때의 높이 — 「고르게 분포」가 눈에 보이게 하는 기준선
ax.axhline(FLAT, color=MUTED, lw=0.8, ls=(0, (3, 2)), zorder=4)
ax.text(-0.45, FLAT + 0.12, f"20자리에 고르게 퍼졌을 때: {FLAT:.0f}%",
        fontsize=7.0, color=MUTED, va="bottom", ha="left", zorder=5)

for i in TOP_EFF:
    ax.text(i - bw / 2, EFF[i] + 0.12, f"{EFF[i]:.1f}", ha="center", va="bottom",
            fontsize=6.8, color=S1, fontweight="bold", zorder=5)
for i in TOP_FID:
    ax.text(i + bw / 2, FID[i] + 0.12, f"{FID[i]:.1f}", ha="center", va="bottom",
            fontsize=6.8, color=S2, fontweight="bold", zorder=5)

ymax = max(max(EFF), max(FID)) * 1.30
ax.set_ylim(0, ymax); ax.set_xlim(-0.7, len(POS) - 0.3)
ax.set_xticks(list(x)); ax.set_xticklabels([str(p) for p in POS], fontsize=7.2)
ax.set_xlabel("gRNA 서열 위치 (오른쪽이 PAM 쪽)", fontsize=8.0)
ax.set_ylabel("위치별 기여 비중 (%)", fontsize=8.0)
ax.tick_params(axis="y", labelsize=7.2)
ax.grid(axis="y", color=GRID, lw=0.6, zorder=1)
ax.set_axisbelow(True)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax.spines[side].set_color(AXIS); ax.spines[side].set_linewidth(0.8)

# 시드 영역 라벨 — 음영 위쪽에 둔다
ax.text((SEED0 + len(POS) - 1) / 2, ymax * 0.975,
        "시드 영역 (위치 11~20)", ha="center", va="top",
        fontsize=7.8, color=INK, fontweight="bold", zorder=5)
ax.text((SEED0 + len(POS) - 1) / 2, ymax * 0.895,
        f"편집 효율 {SEED_EFF:.1f}%,   활성 유지율 {SEED_FID:.1f}%",
        ha="center", va="top", fontsize=7.4, color=INK, zorder=5)

ax.legend(loc="upper left", fontsize=7.6, frameon=False, ncol=1,
          handlelength=1.2, handletextpad=0.5, borderaxespad=0.2)

# 출력은 저장소의 fig/ 로 보낸다 (스크립트 옆이 아니라). 2026-12-06
DEST = HERE.parent / "fig" / "fig_saliency_position"
DEST.parent.mkdir(exist_ok=True)
fig.savefig(DEST.with_suffix(".pdf"), facecolor=SURF)
fig.savefig(DEST.with_suffix(".png"), facecolor=SURF, dpi=400)
print(f"저장 완료 — {W_MM:.1f} x {H_MM:.1f} mm  →  {DEST}.pdf")
print(f"  시드 영역 비중: 편집 효율 {SEED_EFF:.1f}% · 활성 유지율 {SEED_FID:.1f}%")
print("  상위 3: 편집 효율 " + ", ".join(f"위치{POS[i]} {EFF[i]:.1f}%" for i in TOP_EFF))
print("          활성 유지율 " + ", ".join(f"위치{POS[i]} {FID[i]:.1f}%" for i in TOP_FID))
