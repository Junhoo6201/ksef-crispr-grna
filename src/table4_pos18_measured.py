"""표 4 — 위치 18 염기별 측정값 대조 (측정 Y2 차와 측정 Y1 차).

표 4 의 예측 두 열은 phase4_interpret.py 가 낸다. 이 스크립트는 나머지
측정 두 열을 낸다. 평가셋에서 위치 18 에 A와 T와 C를 보유한 가이드 집단과
G 보유 집단(1,199개)의 측정 Y1, Y2 평균차를 구하고, Mann-Whitney U 검정
(양측)과 부트스트랩 신뢰구간을 함께 산출한다.

같은 가이드의 염기를 바꾼 전후 비교가 아니라 서로 다른 가이드 집단의
비교다. 논문 표 4 의 주와 4.6 절에 같은 내용을 적었다.

입력  out/dataset.npz   (seq 원핫 X_seq, y1, y2, split)
출력  out/table4_pos18_measured.json  (+ 표준출력에 표)
"""
import json
import pathlib

import numpy as np
from scipy.stats import mannwhitneyu

ROOT = pathlib.Path(__file__).resolve().parents[1]

POS = 18          # 1-based. 원핫 색인은 POS-1
NTS = "ACGT"
BASE = "G"        # 기준 집단
SPLIT = 2         # 평가셋
BOOT = 2000
SEED = 20260906

d = np.load(ROOT / "out" / "dataset.npz")
X, split = d["X_seq"], d["split"]
y1, y2 = d["y1"].astype(float), d["y2"].astype(float)

ev = split == SPLIT
sel = {nt: (X[:, NTS.index(nt), POS - 1] == 1) & ev for nt in NTS}
g = sel[BASE]
rng = np.random.default_rng(SEED)


def boot_ci(a, b):
    """두 집단 평균차의 95% 신뢰구간 — 각 집단에서 중복 허용 재표집."""
    diffs = np.empty(BOOT)
    for i in range(BOOT):
        diffs[i] = (rng.choice(a, a.size, replace=True).mean()
                    - rng.choice(b, b.size, replace=True).mean())
    return np.percentile(diffs, [2.5, 97.5])


rows = []
for nt in NTS:
    if nt == BASE:
        continue
    m = sel[nt]
    row = dict(substitution=f"{BASE}->{nt}", n=int(m.sum()), n_base=int(g.sum()))
    for key, y in (("Y2", y2), ("Y1", y1)):
        lo, hi = boot_ci(y[m], y[g])
        row[key] = dict(diff=float(y[m].mean() - y[g].mean()),
                        p=float(mannwhitneyu(y[m], y[g]).pvalue),
                        ci95=[float(lo), float(hi)])
    rows.append(row)

print(f"평가셋 n = {int(ev.sum()):,}   위치 {POS} 염기 분포 "
      + ", ".join(f"{nt} {int(sel[nt].sum()):,}" for nt in NTS))
print(f"\n{'치환':10s}{'n':>7s}{'측정 Y2 차':>13s}{'p':>11s}"
      f"{'측정 Y1 차':>13s}{'p':>9s}   Y1 95% CI")
for r in rows:
    print(f"{r['substitution']:10s}{r['n']:7,d}"
          f"{r['Y2']['diff']:+13.4f}{r['Y2']['p']:11.1e}"
          f"{r['Y1']['diff']:+13.4f}{r['Y1']['p']:9.2f}"
          f"   [{r['Y1']['ci95'][0]:+.4f}, {r['Y1']['ci95'][1]:+.4f}]")

json.dump(dict(position=POS, base=BASE, split=SPLIT, bootstrap=BOOT, seed=SEED,
               n_eval=int(ev.sum()),
               base_counts={nt: int(sel[nt].sum()) for nt in NTS},
               rows=rows),
          open(ROOT / "out" / "table4_pos18_measured.json", "w"),
          ensure_ascii=False, indent=2)
print("\n[save] out/table4_pos18_measured.json")
