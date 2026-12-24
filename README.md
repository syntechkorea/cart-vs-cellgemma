# CellGemma 기반 역중개 CAR-T 가상 섭동 스크리닝 (`cart-vs-cellgemma`)

Google DeepMind의 오픈소스 생물학 파운데이션 모델 **[`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b)**를 로컬 Apple Silicon(**MLX + PyTorch**) 환경에서 구동하여, 실제 임상 CD19 CAR-T 주입 산물 단일세포 RNA-seq 데이터(**Deng et al., *Nature Medicine* 2020, `GSE151511`**) 기반의 **탈진 극복 타겟 발굴 파이프라인**을 구축한 Dry-lab 포트폴리오입니다.

> **연구 동기 (제1원칙 관점):**  
> 기존 *ex vivo* CAR-T는 환자 맞춤형 체외 배양·물류 공정 때문에 1회 5~6억 원대의 높은 비용과 접근성 한계를 안고 있습니다. 이를 대체할 차세대 ***in vivo* CAR-T**는 체외 선별 과정 없이 환자 체내의 이질적이고 이미 기능 저하된(Exhausted) 내인성 T세포를 직접 리프로그래밍해야 합니다. 그러나 `[CAR 구조 × 유전자 편집 조합 × 사이토카인 회로]`의 설계 공간은 실험 스크리닝만으로 탐색하기에 너무 방대합니다.  
> 본 프로젝트는 **실제 임상 비반응(PD) CAR-T 전사체에서 출발(역중개)**하여, **가상 세포(Virtual Cell) 모델로 실험 전에 수백 개 후보를 검증된 소수로 좁힐 수 있는지**를 검증합니다.

---

## 1. 전체 파이프라인 구조

1. **임상 CAR-T 코호트 전처리 (`src/prepare_cart_data.py`)**
   - `GSE151511` (LBCL 환자 axi-cel CD19 CAR-T 주입 산물) 중 3개월 PET/CT 기준 **완전관해(CR) 4명 vs 질병진행(PD) 4명**, 총 **32,460개 QC 통과 인간 CAR-T 세포**를 수집·전처리했습니다.
   - CellGemma 공식 전처리 규격(Pseudobulk → 18,238개 Jurkat 인간 단백질 코딩 유전자 정렬 → Library-size 정규화 → `log1p`)을 적용하고, 임상 구제 방향 벡터 **$\Delta_{\text{clinical}} = \text{CR} - \text{PD}$**를 정의했습니다.
2. **로컬 2단계 CellGemma 추론 엔진 (`src/cellgemma_engine.py`)**
   - **Stage 1 (Core LLM):** Apple Silicon 최적화 **`galinilin/cellgemma-e4b-MLX-8bit`** (`mlx-lm`, 통합 메모리 ~8–9 GB, Apple M6 기준 섭동당 ~41초). 공식 `google/cellgemma-e4b` 프롬프트 템플릿 및 `kg_sentences.json` 지식그래프 문장을 그대로 사용합니다.
   - **Stage 2 (`ExpressionDecoder`):** 공식 PyTorch 3층 MLP 디코더(`decoders/jurkat/` 인간 T세포 CRISPR KO용, `decoders/parse/` 인간 면역세포 사이토카인용)로 연속 Log-Fold Change(LFC)를 복원합니다.
3. **Positive / Negative Control 벤치마크 (`src/run_benchmark.py`)**
   - 임상 비반응(`PD`) CAR-T 전사체 위에서 기존 CAR-T 핵심 문헌으로 검증된 **탈진 브레이크 KO 7종**(`PRDM1`, `NR4A3`, `EGR2`, `TET2`, `DGKA`, `DGKZ`, `TOX`)과 **기억 마스터 조절자 소실 대조군(`FOXO1` KO)**을 시뮬레이션해 모델의 생물학적 신뢰도를 선행 검증했습니다.
4. **역중개 가상 섭동 스크리닝 (`src/run_virtual_screen.py`)**
   - 신규 단일 유전자 KO 8종, 2중 KO 조합 시너지 4쌍, 사이토카인 자극 3종(`IL7`, `IL15`, `TGFB1`) 등 **총 23개 섭동**을 스크리닝하고, Stage 2 수치와 **디코더 독립적인 Stage 1 순위 일치도(`Stage1Net`)**를 교차 평가했습니다.

---

## 2. 주요 실험 결과

### A. 실제 임상 CAR-T 코호트 분석 (`GSE151511`, 32,460개 세포)
완전관해군(`CR`)은 비반응군(`PD`) 대비 **줄기성·기억 시그니처(`TCF7`, `FOXO1`, `IL7R` 등)**가 뚜렷하게 높고(`0.577` vs `0.439`, $\Delta = +0.138$), **탈진·기능저하 시그니처(`PDCD1`, `TOX`, `PRDM1`, `NR4A3`, `EGR2` 등)**는 낮았습니다(`0.297` vs `0.374`, $\Delta = -0.077$).

![임상 CAR-T 코호트 분석](figures/fig1_clinical_cohort.png)

### B. 문헌 기반 Positive / Negative Control 벤치마크 검증
- **Mean-Shift 베이스라인 전원 돌파:** 베이스라인(`cos = -0.2178`) 대비 **Positive Control 7개 전부**가 임상 완전관해(CR) 방향으로 크게 이동했습니다(`+0.14 ~ +0.25` 개선).
- **벤치마크 1·2위 정확히 재현:**
  - **1위 `TET2` KO** (*Science Advances*, 2024): 임상 전환도 **`cos = +0.0309`** (최고), Stemness **`+0.187`**, Stage 1 순전환 **`+43`**
  - **2위 `NR4A3` KO** (*Science Translational Medicine*, 2022): 임상 전환도 **`cos = +0.0090`**, Stemness **`+0.212`** (최고), 종합 점수 **`+0.198`**
- **역방향 대조군(Negative Control) 검증 성공:** CAR-T 기억 프로그램의 마스터 조절자인 **`FOXO1` KO** (*Nature*, 2024)는 벤치마크 8개 중 **가장 낮은 임상 전환도(`cos = -0.0825`)**를 보였으며 Stemness 증가도 전무했습니다.

![Positive/Negative Control 벤치마크](figures/fig2_positive_control_benchmark.png)

### C. 역중개 가상 스크리닝 및 조합 시너지 발굴 (총 23개 섭동)
- **상호 탈진 완충 기전 재현 (`PRDM1 + NR4A3` 2중 KO):** 단독 `PRDM1` KO에서 관찰된 탈진 상승(`+0.127`)이 **`PRDM1 + NR4A3` 2중 KO**에서 **`+0.0018`(98.6% 감소, 전체 23개 중 최저)**로 억제되며, 기존 문헌(*Sci. Transl. Med.* 2022)의 상호 조절 기전을 재현했습니다.
- **신규 2중 KO 조합 시너지 (`TET2 + EGR2` dKO):** `EGR2` 단독 KO의 탈진 점수(`+0.238`)를 **`+0.015`(93.6% 감소)**로 낮추면서 Stemness(`+0.106`)를 유지해 높은 종합 점수(`+0.091`)를 기록했습니다.
- **신규 단일 KO 최상위 후보:** **`PTPN2` KO**가 디코더 독립적 **Stage 1 임상 일치도 전체 1위(`+46`)** (`cos = +0.0019`, `ΔStem = +0.100`)를 기록했으며, **`ZC3H12A(Regnase-1)` KO**(`Stage1Net = +34`), **`PDCD1` KO**(`ΔStem = +0.173`)가 뒤를 이었습니다.
- **사이토카인 맥락 비교 (`parse` 디코더):** **`TGFB1` 자극**이 전체 임상 전환도 1위(`cos = +0.104`, `Stage1Net = +36`)를 기록해 TGF-β 기반 줄기세포 유사 조직상주 기억($T_{RM}$) CAR-T 리프로그래밍(*Cell Reports Medicine*, 2023)과 부합하는 경향을 보인 반면, 비제어 `IL7`/`IL15` 자극은 활성화 연관 탈진 마커가 동반 상승(`ΔExh +0.47 ~ +0.68`)했습니다.

![23개 가상 섭동 스크리닝 맵](figures/fig3_virtual_screen_landscape.png)

![2중 KO 탈진 완충 및 Stage 1 교차 검증](figures/fig4_dual_ko_buffering_and_stage1.png)

---

## 3. 모델 한계점 분석 및 Wet-lab 검증 실험 제안

| In silico 분석에서 확인된 한계 | 생물학적·기술적 해석 | 제안하는 Wet-lab 검증 실험 |
| :--- | :--- | :--- |
| **전사체(mRNA) 수준 예측 한계** | mRNA LFC만으로는 표면 CAR 안정성, 단백질 인산화, 실제 암세포 살상력(Cytotoxicity)을 직접 보장할 수 없음 | 인간 일차 CD19 CAR-T에 CRISPR RNP로 Top 후보(`PTPN2`, `TET2+EGR2`, `NR4A3+CBLB`) 편집 → 반복 항원 자극(Stress test) → FACS(`TCF7`, `CCR7`, `PD-1`, `TIM-3`) 및 IncuCyte 살상력 검증 |
| **휴지기 Jurkat vs 만성 TME 분포 차이 (OOD)** | `DNMT3A`·`BATF` KO 등은 수 주에 걸친 후성유전·만성 자극 효과가 핵심이라 단기 Jurkat 기반 예측에서 과소평가됨 | Type I IFN 및 TGF-β 만성 스트레스 *in vitro* 조건과 고형암 *in vivo* 이종이식 모델에서 Top 후보의 지속성 교차 검증 |
| **Stage 2 디코더의 플랫폼 의존성** | 데이터셋별 MLP 디코더(`jurkat`, `parse`)마다 출력 스케일 특성이 다름 | 모든 후보를 Stage 2 LFC뿐 아니라 **디코더 독립적인 Stage 1 `+GENE/-GENE` 순위 일치도(`Stage1Net`)**로 이중 검증 |

---

## 4. 재현 방법 (Apple Silicon Mac, RAM 16–24 GB 이상)

```bash
# 1. 의존성 설치 (uv 환경)
uv sync

# 2. GSE151511 임상 CAR-T 코호트 다운로드 및 전처리
uv run python src/prepare_cart_data.py

# 3. Step 4: Positive / Negative Control 벤치마크 실행
uv run python src/run_benchmark.py

# 4. Step 5: 역중개 가상 섭동 스크리닝 실행
uv run python src/run_virtual_screen.py

# 5. 핵심 Figure 4장 재생성
uv run python src/generate_figures.py
```

---

## 5. 디렉토리 구조

```text
cart-vs-cellgemma/
├── src/
│   ├── cellgemma_engine.py     # Apple Silicon MLX Stage 1 + 공식 PyTorch ExpressionDecoder 엔진
│   ├── smoke_test.py           # 로컬 추론 동작 검증 스크립트
│   ├── prepare_cart_data.py    # GSE151511 임상 CAR-T scRNA-seq 다운로드 및 전처리
│   ├── run_benchmark.py        # 문헌 기반 Positive/Negative Control 벤치마크
│   ├── run_virtual_screen.py   # 단일 KO · 2중 KO · 사이토카인 가상 스크리닝
│   └── generate_figures.py     # 포트폴리오 핵심 Figure 4장 생성
├── figures/                    # 생성된 고해상도 결과 Figure 4장
├── results/                    # JSON 요약 및 LFC 결과 파일
├── pyproject.toml              # 프로젝트 의존성 정의
└── README.md
```
