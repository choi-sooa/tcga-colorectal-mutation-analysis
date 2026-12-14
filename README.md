# TCGA 대장암의 병기와 MSI 점수에 따른 주요 유전자 변이 분석

TCGA 대장암 공개 데이터를 이용해 **KRAS, APC, TP53, PIK3CA의 변이 기록 비율을 병기별로 비교**하고, **MSI 점수에 따라 전체 변이 수와 개별 유전자 변이 비율이 어떻게 다른지** 살펴보는 파이썬 프로젝트입니다.

이 연구 데이터에서 MSI 그룹의 표본당 변이 수 중앙값은 MSS 그룹보다 **약 12.2배** 높았습니다. 그러나 비교한 유전자 네 개의 변이 기록 비율이 모두 높은 것은 아니었습니다. 이 결과는 **종양 표본의 전체 변이 수**와 **특정 유전자에 변이가 기록된 표본의 비율**이 서로 다른 정보를 준다는 것을 보여 줍니다.

## 1. 연구 질문

1. **병기별 비교:** 병기 I–II 환자군과 III–IV 환자군에서 주요 유전자 네 개의 변이 기록 비율은 어떻게 다른가?
2. **MSI 점수와 전체 변이 수:** MSI 점수가 높은 표본에서 변이가 더 많이 기록되는 경향이 있는가?
3. **MSI 그룹별 유전자 비교:** 전체 변이 수가 많은 MSI 그룹에서, 분석 대상 유전자 각각의 변이도 더 자주 기록되는가?

**병기**는 암이 얼마나 진행됐는지를 나타냅니다. **MSI(미세부수체 불안정성)** 는 DNA에서 짧게 반복되는 구간이 얼마나 불안정한지와 관련된 개념입니다. 여기서는 공개 데이터에 기록된 **MANTIS 점수**를 기준으로 표본을 나눴습니다. 병기와 MSI는 같은 개념이 아니며, 이 프로젝트에서는 두 기준을 각각 분석했습니다.

## 2. 실행 환경 및 설치

| 항목 | 내용 |
|---|---|
| 운영체제 | Windows 기준으로 실행 방법을 안내합니다. |
| 파이썬 | Python 3. 새로 설치한다면 Python 3.11을 권장합니다. |
| 외부 패키지 | `matplotlib` — 결과 그래프를 그려 PNG로 저장합니다. |
| 파이썬 표준 라이브러리 | `csv`, `json`, `pathlib`, `statistics`, `urllib` 등 — 별도 설치가 필요하지 않습니다. |
| 인터넷 | 첫 실행 시 cBioPortal에서 자료를 가져오기 위해 필요합니다. |
| 실행 방식 | Windows 명령 프롬프트에서 `.py` 파일을 실행합니다. Jupyter Notebook은 필요하지 않습니다. |

### Windows에서 실행하기

`tcga_colorectal_integrated_no_comments.py`가 있는 폴더를 엽니다. 파일 탐색기 위쪽 주소창에 `cmd`를 입력하고 Enter를 누르면 해당 폴더에서 명령 프롬프트가 열립니다. 아래 명령을 한 줄씩 실행합니다.

```bat
py --version
py -m pip install matplotlib
py tcga_colorectal_integrated_no_comments.py
```

- `py --version`: 현재 사용할 파이썬 버전을 확인합니다.
- `py -m pip install matplotlib`: 그래프에 필요한 패키지를 설치합니다. 이미 설치했다면 다시 설치할 필요는 없습니다.
- 마지막 명령: 데이터를 읽고 분석한 뒤 표와 그래프를 저장합니다.

첫 실행 때 공식 자료를 자동으로 내려받으므로 연구 데이터를 별도로 다운로드할 필요는 없습니다. 터미널에 **`결과 폴더:`** 가 표시되면 해당 경로에서 결과를 확인할 수 있습니다.

## 3. 사용 데이터

- **출처:** [cBioPortal — Colorectal Adenocarcinoma, TCGA PanCancer Atlas 2018](https://www.cbioportal.org/study/summary?id=coadread_tcga_pan_can_atlas_2018)
- **연구 ID:** `coadread_tcga_pan_can_atlas_2018`
- **분석 유전자:** `KRAS`, `APC`, `TP53`, `PIK3CA`
- **변이 검사 대상:** 종양 표본 **534개**, 고유 환자 **534명**

| 입력 자료 | 주요 항목 | 분석에서 쓰는 이유 |
|---|---|---|
| 유전자별 변이 기록 | 표본 ID, 유전자 ID | 각 유전자에 변이가 한 번이라도 기록됐는지 확인합니다. |
| 변이 검사 대상 표본 목록 | 검사 대상 표본 ID | 변이 기록이 없는 검사 대상도 비교의 분모에 포함합니다. |
| 표본–환자 연결 정보 | 표본 ID, 환자 ID | 종양 표본의 변이 기록을 환자의 병기 정보와 연결합니다. |
| 환자 병리 병기 | `AJCC_PATHOLOGIC_TUMOR_STAGE` | 환자를 I–II군과 III–IV군으로 나눕니다. |
| 표본 MSI 점수 | `MSI_SCORE_MANTIS` | MANTIS 기준으로 표본의 MSI 그룹을 정합니다. |
| 표본 변이 수 | `MUTATION_COUNT` | 선택한 네 유전자에 한정하지 않고, 연구 데이터에 기록된 표본별 변이 수를 비교합니다. |

공식 자료: [임상 항목과 점수 기준](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-attributes) · [변이 검사 대상 목록](https://www.cbioportal.org/api/sample-lists/coadread_tcga_pan_can_atlas_2018_sequenced/sample-ids) · [병기 자료](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=PATIENT&attributeId=AJCC_PATHOLOGIC_TUMOR_STAGE&pageSize=1000) · [MSI 점수 자료](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=SAMPLE&attributeId=MSI_SCORE_MANTIS&pageSize=1000) · [변이 수 자료](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=SAMPLE&attributeId=MUTATION_COUNT&pageSize=1000)

자동으로 내려받은 JSON 파일은 `tcga_stage_data/` 폴더에 저장합니다. 이후 실행에서는 해당 폴더에 저장된 자료를 우선 사용합니다. 이 폴더는 **입력 자료를 보관하는 곳**이고, 결과표와 그래프는 `tcga_integrated_results/`에 저장됩니다.

## 4. 분석 방법 및 코드 구조

### 4.1 병기별 비교 — 분석 단위: 환자

1. 검사 대상 표본 ID를 환자 ID와 연결합니다.
2. `STAGE IIA`처럼 세분된 병기를 정리해 **I–II군** 또는 **III–IV군**으로 묶습니다.
3. 병기를 확인할 수 없는 환자 또는 두 병기 그룹에 충돌해 기록된 환자는 제외합니다.
4. 검사 대상인 같은 환자에게 같은 유전자의 변이가 여러 번 기록되어 있어도 **한 명**으로 셉니다.
5. 각 유전자에 대해 **변이가 기록된 환자 수 ÷ 해당 병기군의 비교 대상 환자 수 × 100**으로 비율을 계산합니다.

### 4.2 MSI 비교 — 분석 단위: 종양 표본

| MANTIS 점수 조건 | 이 프로젝트의 분류 |
|---|---|
| 0.4 미만 | MSS |
| 0.4 이상 0.6 이하 | 중간 범위 |
| 0.6 초과 | MSI |
| 점수를 확인할 수 없음 | 미확인 |

- **산점도**에는 MANTIS 점수와 변이 수가 모두 있는 표본을 넣습니다. 점 하나가 종양 표본 하나입니다.
- **유전자별 비율**은 MSS와 MSI 표본을 비교합니다. 중간 범위와 점수 미확인 표본은 대상 수를 별도로 기록하되, 두 그룹의 비율 비교에는 넣지 않습니다.
- 한 표본에서 같은 유전자 변이가 여러 번 기록돼도 **한 표본**으로 셉니다.
- 비율은 **해당 유전자 변이가 기록된 표본 수 ÷ 해당 MSI 그룹의 비교 대상 표본 수 × 100**으로 계산합니다. 이는 전체 변이 가운데 그 유전자가 차지하는 비중이 아닙니다.

### 4.3 파이썬 코드의 주요 기능

| 코드 | 역할 |
|---|---|
| `TARGET_GENES` | 분석에 사용할 유전자 목록을 지정합니다. |
| `get_inputs()`, `load_sample_attribute()` | 공식 API 또는 이미 저장된 JSON에서 데이터를 읽습니다. |
| `stage_group()`, `compare()` | 병기 표기를 정리하고 환자별로 중복을 제거해 병기별 비율을 계산합니다. |
| `msi_group()`, `compare_msi()` | 표본을 점수 그룹으로 분류하고 변이 수 중앙값과 유전자별 비율을 계산합니다. |
| `write_outputs()`, `write_msi_outputs()` | 분석 결과를 CSV, PNG, TXT 파일로 저장합니다. |
| `test_compare()`, `test_msi()` | 가상 자료로 중복 제거, 비교 분모, 결측 처리, MSI 점수 경계값을 확인합니다. |

코드를 다시 실행할 때 `TARGET_GENES`를 `["KRAS", "TP53"]`으로 바꾸면 두 유전자만 비교할 수 있습니다. 실제 데이터 분석 전에 가상 자료 테스트를 먼저 실행해 계산 규칙을 점검합니다. 이 테스트는 코드가 의도한 대로 계산하는지 확인하는 것이며, 실제 데이터의 차이가 통계적으로 유의한지 검정하는 것은 아닙니다.

## 5. 실제 분석 결과

### 5.1 병기별 유전자 변이 기록 비율

검사 대상 **534명** 중 병기를 확인할 수 없는 **14명**을 제외했습니다. 병기 그룹 기록이 충돌한 환자는 없었으며, **I–II군 296명**과 **III–IV군 224명**을 비교했습니다.

| 유전자 | 병기 I–II | 병기 III–IV |
|---|---:|---:|
| KRAS | 121/296명 (40.9%) | 89/224명 (39.7%) |
| APC | 205/296명 (69.3%) | 171/224명 (76.3%) |
| TP53 | 149/296명 (50.3%) | 155/224명 (69.2%) |
| PIK3CA | 91/296명 (30.7%) | 49/224명 (21.9%) |

네 유전자 중 병기 그룹 간 변이 기록 비율 차이가 가장 컸던 유전자는 **TP53**이었습니다. TP53은 I–II군에서 **50.3%**, III–IV군에서 **69.2%** 로 약 **18.9퍼센트포인트** 차이가 났습니다. 반면 KRAS의 비율은 두 병기군에서 비슷했습니다. 이 결과는 서로 다른 병기군을 비교한 것이므로, TP53 변이가 암의 진행을 일으켰다는 뜻은 아닙니다.

![병기 I–II와 III–IV의 주요 유전자 변이 기록 비율](tcga_integrated_results/stage_mutation_rates.png)

### 5.2 MSI 점수와 표본당 전체 변이 수

| MANTIS 그룹 | 표본 수 | 표본당 변이 수 중앙값 |
|---|---:|---:|
| MSS | 444개 | 97개 |
| 중간 범위 | 21개 | 127개 |
| MSI | 64개 | 1,184개 |
| 점수 미확인 | 5개 | 0개 |

점수 미확인 그룹의 중앙값은 **변이 수 항목에 실제로 기록된 값**이며, MSI 점수가 0이라는 뜻이 아닙니다. 이 5개 표본은 점수를 알 수 없어 산점도에 들어가지 않았습니다.

**MSI 그룹의 변이 수 중앙값은 1,184개로, MSS 그룹의 97개보다 약 12.2배 높았습니다.** 중앙값은 각 그룹의 값을 순서대로 놓았을 때 가운데에 있는 값입니다. 두 그룹의 중앙값을 비교한 결과이며, 모든 MSI 표본에서 모든 MSS 표본보다 변이가 많았다는 뜻은 아닙니다. 그래프의 세로축은 변이 수가 큰 표본과 0에 가까운 표본을 함께 볼 수 있도록 눈금 간격을 조정했습니다.

![표본별 MSI MANTIS 점수와 기록된 변이 수](tcga_integrated_results/msi_score_vs_mutation_count.png)

### 5.3 MSI 그룹별 주요 유전자 변이 기록 비율

중간 범위 **21개**와 점수 미확인 **5개**를 제외하고, **MSS 444개**와 **MSI 64개** 표본을 비교했습니다.

| 유전자 | MSS | MSI |
|---|---:|---:|
| KRAS | 186/444개 (41.9%) | 18/64개 (28.1%) |
| APC | 345/444개 (77.7%) | 26/64개 (40.6%) |
| TP53 | 285/444개 (64.2%) | 18/64개 (28.1%) |
| PIK3CA | 111/444개 (25.0%) | 27/64개 (42.2%) |

MSI 그룹에서 전체 변이 수의 중앙값은 더 높았지만, **KRAS·APC·TP53 변이 기록 비율은 MSS 그룹에서 더 높았고, PIK3CA는 MSI 그룹에서 더 높았습니다.** 즉, 표본 전체에 변이가 얼마나 많이 기록됐는지와 특정 유전자에 변이가 얼마나 자주 기록됐는지는 구분해서 해석해야 합니다.

![MSS와 MSI 그룹의 주요 유전자 변이 기록 비율](tcga_integrated_results/msi_mutation_rates.png)

## 6. 저장소 파일 및 결과물

**실행 코드:** [`tcga_colorectal_integrated_no_comments.py`](tcga_colorectal_integrated_no_comments.py)

| 파일 | 설명 |
|---|---|
| [`stage_mutation_rates.csv`](tcga_integrated_results/stage_mutation_rates.csv) | 병기별 변이 기록 환자 수, 전체 비교 환자 수, 비율 |
| [`stage_mutation_rates.png`](tcga_integrated_results/stage_mutation_rates.png) | 병기별 유전자 변이 기록 비율 그래프 |
| [`stage_summary.txt`](tcga_integrated_results/stage_summary.txt) | 병기 분석의 대상 수, 제외 수, 결과 및 해석 범위 |
| [`msi_sample_summary.csv`](tcga_integrated_results/msi_sample_summary.csv) | 점수 그룹별 표본 수, 변이 수 결측 건수, 중앙값 |
| [`msi_score_vs_mutation_count.png`](tcga_integrated_results/msi_score_vs_mutation_count.png) | MSI 점수와 표본당 변이 수의 관계를 나타낸 산점도 |
| [`msi_mutation_rates.csv`](tcga_integrated_results/msi_mutation_rates.csv) | MSS·MSI 그룹별 변이 기록 표본 수, 비교 표본 수, 비율 |
| [`msi_mutation_rates.png`](tcga_integrated_results/msi_mutation_rates.png) | MSS·MSI 그룹별 유전자 변이 기록 비율 그래프 |

## 7. 한계 및 후속 분석

- **탐색적 분석입니다.** 관찰된 비율을 비교했으며, 통계적 유의성을 검정하거나 인과관계를 입증하지 않았습니다.
- **분석 단위가 다릅니다.** 병기 분석의 단위는 환자, MSI 분석의 단위는 종양 표본입니다. 결과에서 `명`과 `개`를 구분했습니다.
- **변이 기록 없음은 변이가 없다는 증명이 아닙니다.** 이 프로젝트에서는 유전자별 세부 검사 범위를 별도로 검증하지 않았습니다.
- **그룹 크기가 다릅니다.** MSI 그룹은 64개, MSS 그룹은 444개이므로 비율뿐 아니라 분모도 함께 확인해야 합니다.
- **병기와 MSI를 각각 비교했습니다.** 병기별 차이가 MSI 그룹의 구성과 관련 있는지까지 분석하지는 않았습니다. 후속 분석에서는 먼저 병기 × MSI 그룹별 대상 수를 확인한 뒤, **같은 MSI 그룹 안에서도 TP53의 병기별 차이가 관찰되는지** 살펴볼 수 있습니다.

