# CRISPR-Cas9 gRNA 편집 효율과 고충실도 효소 활성 유지율의 상충 검증

KSEF 2027 출품 연구의 코드와 파생 데이터와 결과. **새로운 실험을 하지 않고 이미 공개된
측정 데이터를 다시 분석한 전산(in-silico) 연구다.**

한 라이브러리를 세 효소로 측정한 공개 데이터 53,937개에서, 야생형 SpCas9의 편집 효율과
SpCas9-HF1의 활성 유지율이 상충하는지 검증하였다. 상위 분위를 0.30에서 0.03까지 좁히며
두 목적을 동시에 만족하는 가이드 수를 가우시안 코퓰러 귀무분포와 대조하였다.

---

## 1. 데이터 출처와 라이선스

원자료는 아래 논문의 공개 보충자료다. 본 저장소는 그 자료에서 파생시킨 CSV를 포함한다.

> Wang, D., Zhang, C., Wang, B. *et al.* (2019).
> Optimized CRISPR guide RNA design for two high-fidelity Cas9 variants by deep learning.
> *Nature Communications* 10, 4284.
> https://doi.org/10.1038/s41467-019-12281-8 — **CC BY 4.0**

| 대상 | 라이선스 |
|---|---|
| `data/` 파생 데이터 | CC BY 4.0 (원자료를 따른다) |
| `src/` 코드 | MIT — `LICENSE` 참고 |

세 효소 공통 20-mer **53,937개**가 분석 대상이다.

---

## 2. 폴더 구성

| 폴더 | 내용 |
|---|---|
| `data/` | 원자료 `DeepHF_SuppData2_original.xlsx`와 거기서 만든 CSV 3개 |
| `out/` | 계산 결과 JSON 34개, 분할 `dataset.npz`, 학습된 모델 `model_lam050.pt`, 사전 등록 `preregistration.md` |
| `src/` | 분석, 도판 코드 34개 |
| `fig/` | 논문에 실린 그림 6장 (PDF) |

`out/preregistration.md`는 분석 전에 등록한 예측 세 건이다. 논문 4.4절이 이 문서를
근거로 P2, P3를 기각으로 보고한다.

---

## 3. 실행

### 3-1. 그림만 다시 그리기 — 모델 불필요

`out/`에 결과가 들어 있으므로 바로 돌아간다. **torch 없이 동작하는 것을 깨끗한 환경에서
확인하였다.**

```bash
pip install -r requirements.txt     # torch 줄은 주석대로 생략 가능
python src/figures.py               # 그림 15장
python src/fig_research_process.py  # 그림 1
```

논문에 실린 그림 6장이 커밋된 파일과 **픽셀 단위로 일치**함을 확인하였다.

### 3-2. 판정을 다시 내기 — 모델 불필요

**논문의 판정 세 가지(전역 상관, 동시 초과 빈도, 비지배 해집합)는 전부 측정값에서 나오며
신경망을 거치지 않는다.** `out/`의 결과가 커밋되어 있으므로 아래는 그것을 입력 삼아
바로 돌아간다. 표 2, 표 3과 교란 대조가 재산출된다.

```bash
python src/phase3_qscan_null.py      # 분위별 동시 초과 (평가셋)
python src/B1_qscan_fullsample.py    # 분위별 동시 초과 (전체 53,937)
python src/phase3_front_null.py      # 비지배 해집합 크기와 귀무분포
python src/front_tie_robustness.py   # 동점 분리 30회
python src/B2_ratio_controls.py      # 교란 ① 비율 결합
python src/CD_noise_copula.py        # 교란 ③④ 측정 잡음, 코퓰러 족
python src/E_esp_qscan_null.py       # eSpCas9(1.1) 기준 재검정
python src/J_front_null_rho.py       # 귀무 전선의 상관 민감도
python src/table1_enzyme_counts.py   # 표 1 (원자료 xlsx 집계)
python src/table4_pos18_measured.py  # 표 4 측정 두 열
```

### 3-3. 학습, 예측이 필요한 것 — torch 필요

`requirements.txt`에 적은 10개 스크립트다. 논문 4.5~4.7절의 예측 수치가 여기서 나온다.

```bash
python src/phase1_data.py       # 전처리, 분할 → dataset.npz   (torch 불필요)
python src/phase2_model.py      # 멀티태스크 1D CNN 학습 → model_lam050.pt
python src/phase3_pareto.py     # 예측값 전선 → phase3_points.npz
python src/phase4_interpret.py  # Saliency, 가상 돌연변이 시뮬레이션
python src/phase5_validate.py   # 모델 밖 검증
```

원자료부터 전부 다시 돌리려면 `phase1 → phase2 → phase3` 순서를 먼저 거쳐야 한다.
`phase3_points.npz`가 3-2절 스크립트들의 입력이기 때문이다.

**예측값은 계산 환경에 따라 달라진다.** 논문 5.1절에 기록한 대로, 다른 환경에서
재실행하면 상위 25%, 10%, 5%의 예측 관측값이 587, 87, 0에서 565, 121, 7로 바뀐다.
재현하려면 커밋된 `out/model_lam050.pt`를 그대로 쓰는 편이 확실하다.

---

## 4. 논문의 그림과 표 ↔ 코드

### 그림

| 논문 | 출력 | 생성 코드 |
|---|---|---|
| 그림 1 연구 과정 개요 | `fig/fig_research_process.pdf` | `src/fig_research_process.py` |
| 그림 2 분석 절차 개요 | `fig/fig0_study_design.pdf` | `src/figures.py` → `fig0_study_design()` |
| 그림 3 주변분포와 결합분포 | `fig/fig1_distributions.pdf` | `src/figures.py` → `fig1()` |
| 그림 4 분위별 z | `fig/fig12_qscan.pdf` | `src/figures.py` → `fig12()` |
| 그림 5 전선 크기와 귀무분포 | `fig/fig_front_null.pdf` | `src/figures.py` → `fig_front_null()` |
| 그림 6 위치별 염기별 치환 효과 | `fig/fig5_ism.pdf` | `src/figures.py` → `fig5()` |

`src/figures.py`는 논문에 싣지 않은 그림도 함께 만든다. 위 여섯 개만 본문에 쓰였다.

### 표

| 논문 | 결과 파일 | 생성 코드 |
|---|---|---|
| 표 1 효소별 유효 gRNA 수와 교집합 | `out/table1_enzyme_counts.json` | `src/table1_enzyme_counts.py` (원자료 xlsx 직접 집계) |
| 표 2 분위별 동시 초과 빈도 | `out/phase3_qscan_null.json`(평가셋), `out/B1_fullsample.json`(전체) | `src/phase3_qscan_null.py`, `src/B1_qscan_fullsample.py` |
| 표 3 전선 크기와 귀무분포 | `out/phase3_front_null.json`, `out/front_fullsample.json`, `out/front_recheck.json` | `src/phase3_front_null.py`, `src/front_tie_robustness.py`, `src/G_front_exact_recheck.py` |
| 표 4 — 예측 두 열 (ΔŶ₂, ΔŶ₁) | `out/phase4_summary.json` 의 `rescue` | `src/phase4_interpret.py` |
| 표 4 — 측정 두 열 | `out/table4_pos18_measured.json` | `src/table4_pos18_measured.py` |

---

## 5. 알려진 제약

**① 표 4의 신뢰구간은 부트스트랩이라 4자리에서 흔들린다.** `table4_pos18_measured.py`는
시드 20260906으로 2,000회 재표집하여 G → C의 효율 차 95% 신뢰구간 [−0.0124, +0.0152]를
낸다. 논문도 이 값을 쓴다. 다른 시드로 돌리면 네 번째 자리가 ±0.0001 움직인다.
평균차와 Mann-Whitney p는 재표집과 무관하므로 흔들리지 않는다.

**② 원 학습 환경의 라이브러리 판본이 기록되어 있지 않다.** 논문 5.1절에 같은 내용을
적었다. 그래서 `model_lam050.pt`를 다시 학습으로 복원할 수 없고, 커밋된 가중치를
쓰는 것이 유일한 재현 경로다.

**③ 표 3의 평가셋 행에 값이 두 개 있다.** `out/phase3_front_null.json`은
귀무 8.831 ± 2.719(z = +0.7977), `out/front_recheck.json`은 8.9615 ± 2.766
(z = +0.7370)이다. 관측값은 양쪽 11로 같고 판정(귀무분포 안에 있어 판정력이 없다)도
같다. 차이는 귀무 표본을 다시 뽑은 데서 온다. 논문은 앞쪽 값을 쓴다.

**④ 효소별 건수가 원 논문 본문과 450건 어긋난다.** eSpCas9는 본 저장소 집계와
DeepHF 본문값(58,167)이 다르다. 본 저장소는 보충자료를 직접 센 값을 쓴다.

**⑤ `out/phase4_maps.npz`가 빠져 있다.** `phase4_interpret.py`가 저장 대상으로 삼지만
커밋되지 않았다. 스크립트를 돌리면 생성된다.

---

## 6. 실행 환경

깨끗한 환경에서 재현을 확인한 판본이다.

```
Python 3.13, NumPy 2.5.3, SciPy 1.18.1, pandas 3.0.5, matplotlib 3.11.2
```

`matplotlib`은 **3.11.2로 고정**해야 `fig/`의 그림과 바이트까지 맞는다.
torch가 필요한 스크립트는 `requirements.txt`에 적어 두었다.

---

## 7. 인용

이 저장소를 인용할 때는 논문과 원자료 논문(Wang et al., 2019)을 함께 밝혀 주기 바란다.
