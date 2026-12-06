"""표 1 — 효소별 유효 gRNA 수와 교집합 구성.

원자료(DeepHF Supplementary Data 2)를 직접 세어 논문 표 1 을 재산출한다.
세 효소에 모두 측정값이 있는 공통 20-mer 가 분석 대상이다.

입력  data/DeepHF_SuppData2_original.xlsx
출력  out/table1_enzyme_counts.json  (+ 표준출력에 표)
"""
import json
import pathlib

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
XLSX = ROOT / "data" / "DeepHF_SuppData2_original.xlsx"

COLS = {
    "야생형 SpCas9": "Wt_Efficiency",
    "eSpCas9(1.1)": "eSpCas 9_Efficiency",
    "SpCas9-HF1": "SpCas9-HF1_Efficiency",
}

df = pd.read_excel(XLSX, header=1)
df = df.loc[:, [c for c in df.columns if not str(c).startswith("Unnamed")]]
df = df.dropna(subset=["gRNA_Seq"])

# 효소별 유효 20-mer — 해당 효소에 측정값이 있는 가이드의 고유 20-mer
valid = {name: set(df.loc[df[col].notna(), "gRNA_Seq"]) for name, col in COLS.items()}

# 교집합 — 세 효소에 모두 측정값이 있는 20-mer
common = set.intersection(*valid.values())

rows = []
for name in COLS:
    n = len(valid[name])
    drop = n - len(common)
    rows.append(dict(enzyme=name, valid=n, kept=len(common),
                     dropped=drop, dropped_pct=round(100 * drop / n, 1)))

print(f"{'효소':16s}{'유효 gRNA':>12s}{'교집합 잔류':>12s}{'교집합 탈락':>14s}")
for r in rows:
    print(f"{r['enzyme']:16s}{r['valid']:12,d}{r['kept']:12,d}"
          f"{r['dropped']:9,d} ({r['dropped_pct']:.1f}%)")
print(f"\n공통 20-mer {len(common):,}개")

(ROOT / "out").mkdir(exist_ok=True)
json.dump(dict(rows=rows, n_common=len(common), source=XLSX.name),
          open(ROOT / "out" / "table1_enzyme_counts.json", "w"),
          ensure_ascii=False, indent=2)
print(f"[save] out/table1_enzyme_counts.json")
