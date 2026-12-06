#!/usr/bin/env python3
"""그림 1 — 연구 과정 개요. 본문 3장의 다섯 단계를 그대로 그린다.

색·선폭은 기존 도판(fig0_study_design.pdf)에서 직접 추출한 값이다.
글꼴과 수식 조판은 기존 도판(Noto Sans CJK + mathtext)에 맞췄다.
규칙 — 수치는 넣지 않는다. 마지막 상자의 결과는 방향만 적는다.

2026-11-15 교정 3건
  (1) 「세 효소」를 실제로 명기 — 야생형 SpCas9 · SpCas9-HF1 · eSpCas9(1.1)
  (4) 기호 $Y_1$·$Y_2$ 를 쓰지 않고 「절단 효율」·「활성 유지율」로 적는다
      (사용자 지시, 2026-11-15). 상자 3에 네 방법의 보는 층위를 덧붙였다.
  (2) 「판정」이라는 추상어 대신 판정 대상을 명제로 적는다 (사용자 지시, 2026-11-15)
      상자 4 「상충이 특정 구간에 한정되는지 본다」 · 상자 5 「구간 상충이 남는지 확인」.
      결과(수치·방향)는 여전히 넣지 않는다 — 무엇을 판정하는지만 밝힌다.
  (3) 귀무가설 문구 정정 — 「관계 없음」은 본문이 명시적으로 기각한 독립 귀무다.
      본문 3.2절: 「결합 분포가 전역 순위상관만으로 설명되어 … 구조가 없다」
"""
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

for _p in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"):
    if pathlib.Path(_p).exists():
        fm.fontManager.addfont(_p)

INK   = (0.3215686275, 0.3176470588, 0.3058823529)   # 본문 글자색
EDGE  = (0.5411764706, 0.5372549020, 0.5215686275)   # 상자 테두리
FILL  = (0.9411764706, 0.9372549020, 0.9254901961)   # 상자 채움
BG    = (0.9882352941, 0.9882352941, 0.9843137255)   # 배경
PLW, ALW, AMS = 0.9, 0.9, 9.0

W_MM, H_MM = 170.0, 57.0
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": ["Noto Sans CJK KR", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False,
})

STEPS = [
    ("문제 인식",      "고충실도 효소로 바꾸면\n엉뚱한 곳을 덜 자른다\n그런데 제 자리도\n덜 잘린다\n잃는 양은 gRNA마다 다르다\n어떤 gRNA가 활성을\n유지할지 미리 가릴 수 없다"),
    ("연구 질문과 가설", "질문 1  편집 효율이 높은\ngRNA일수록 활성 유지율이\n낮은가\n질문 2  상위 구간을\n좁힐수록 관계가 달라지는가\n가설  상충은 전체가 아니라\n상위 구간에만 있다"),
    ("검증 설계",      "한 가설 · 네 방법\n➀ 전역 상관\n➁ 동시 초과 빈도 검정\n➂ 비지배 해집합 크기\n➃ 단일 염기 치환 방향\n보는 층위  ➀ 전체\n➁➂ 상위 · ➃ 서열 자리\n실측 ➀➁➂ · 모델 ➃"),
    ("분석과 교란 배제", "공개 데이터 gRNA\n53,937개로 계산\n기대 수는 가상 자료를\n만들어 구한다\n계산 방식 · 측정 오차\n비교 기준을 바꿔도\n같은 결과인지 확인\n(교란 4종 배제)"),
    ("결과",          "전체로 보면 둘은\n서로 방해하지 않는다\n둘 다 최상위인 좁은\n구간에서만 함께 좋은\ngRNA가 드물다\n➁는 다른 효소에서\n재현되지 않았고\n➂는 두 효소 모두 같다"),
]

fig = plt.figure(figsize=(W_MM * MM, H_MM * MM), dpi=300)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_facecolor(BG)

# 머리 두 줄 — 세 효소를 이름으로 밝히고, 그 위에서 두 목적을 정의한다
ax.text(0.5, 1 - 0.5 / H_MM,
        "세 효소   야생형 SpCas9   ·   고충실도 SpCas9-HF1   ·   고충실도 eSpCas9(1.1)",
        ha="center", va="top", fontsize=7.8, color=INK)
ax.text(0.5, 1 - 4.4 / H_MM,
        "두 목적   편집 효율(얼마나 잘 자르나)   ·   "
        "활성 유지율(고충실도 효소로 바꿔도 얼마나 남나)",
        ha="center", va="top", fontsize=7.8, color=INK)
# 상자 2·3·5 가 전제하는 「상충」을 상자에 들어가기 전에 정의한다
ax.text(0.5, 1 - 8.3 / H_MM,
        "상충   두 목적 모두 상위인 gRNA가 전체 상관으로 기대되는 수보다 적은 것",
        ha="center", va="top", fontsize=7.8, color=INK)

n = len(STEPS)
gap, pad = 0.022, 0.012
w = (1 - 2 * pad - gap * (n - 1)) / n

# 세로 치수는 mm 로 고정한다 (H_MM 을 바꿔도 머리줄 band·여백·제목 위치가 그대로다)
BAND_MM, BOT_MM, TITLE_MM = 12.4, 2.0, 2.9   # 머리 두 줄 / 아래 여백 / 상자 위∼제목
y0 = BOT_MM / H_MM
h  = (H_MM - BAND_MM - BOT_MM) / H_MM

for i, (title, body) in enumerate(STEPS):
    x = pad + i * (w + gap)
    ax.add_patch(FancyBboxPatch((x, y0), w, h,
                                boxstyle="round,pad=0,rounding_size=0.008",
                                linewidth=PLW, edgecolor=EDGE, facecolor=FILL, zorder=2))
    ax.text(x + w / 2, y0 + h - TITLE_MM / H_MM, title, ha="center", va="top",
            fontsize=8.6, fontweight="bold", color=INK, zorder=3)
    ax.text(x + w / 2, y0 + h * 0.42, body, ha="center", va="center",
            fontsize=7.0, color=INK, linespacing=1.55, zorder=3)
    if i < n - 1:
        ax.add_patch(FancyArrowPatch((x + w, y0 + h / 2), (x + w + gap, y0 + h / 2),
                                     arrowstyle="-|>", mutation_scale=AMS,
                                     linewidth=ALW, color=INK, shrinkA=0, shrinkB=0, zorder=1))

# 출력은 저장소의 fig/ 로 보낸다 (스크립트 옆이 아니라). 2026-12-06
OUT = pathlib.Path(__file__).resolve().parent.parent / "fig" / "fig_research_process.pdf"
OUT.parent.mkdir(exist_ok=True)
fig.savefig(OUT, facecolor=BG, bbox_inches=None)
fig.savefig(OUT.with_suffix(".png"), facecolor=BG, bbox_inches=None, dpi=400)
print(f"저장 완료 — {W_MM:.1f} x {H_MM:.1f} mm  →  {OUT}")
