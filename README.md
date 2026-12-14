# TCGA 대장암의 병기와 MSI 점수에 따른 주요 유전자 변이 분석

TCGA 대장암 공개 데이터를 이용해 **KRAS, APC, TP53, PIK3CA**의 변이 기록 비율을 병기별로 비교하고, **MSI 점수에 따라 표본당 전체 변이 수와 유전자별 변이 기록 비율이 어떻게 달라지는지** 살펴보는 파이썬 프로젝트입니다.

**핵심 결과:** MSI 그룹의 표본당 변이 수 중앙값은 MSS 그룹보다 약 **12.2배** 높았습니다. 그러나 분석한 네 유전자 중 MSI 그룹에서 변이 기록 비율이 더 높았던 유전자는 **PIK3CA**뿐이었습니다. 이는 **전체 변이 수**와 **특정 유전자에 변이가 기록된 비율**이 서로 다른 정보를 준다는 것을 보여 줍니다.

## 1. 연구 질문

1. 병기 **I–II**와 **III–IV** 환자군에서 주요 유전자 네 개의 변이 기록 비율은 어떻게 다른가?
2. **MSI 점수가 높은 표본**에서 변이가 더 많이 기록되는 경향이 있는가?
3. 전체 변이 수가 더 많은 그룹에서 **개별 유전자의 변이도 더 자주** 기록되는가?

**병기**는 암이 얼마나 진행됐는지를 나타냅니다. **MSI(미세부수체 불안정성)** 는 DNA의 짧은 반복 구간이 얼마나 불안정한지와 관련된 개념입니다. 이 프로젝트에서는 공개 연구에 기록된 **MANTIS 점수**로 종양 표본을 분류했습니다.

## 2. 실행 환경 및 실행 방법

| 항목 | 내용 |
|---|---|
| 운영체제 | Windows 기준 |
| 파이썬 | Python 3. 새로 설치한다면 Python 3.11 권장 |
| 추가 패키지 | `matplotlib` — 결과 그래프를 그려 PNG로 저장 |
| 표준 라이브러리 | `csv`, `json`, `pathlib`, `statistics`, `urllib` 등. 별도 설치 불필요 |
| 인터넷 | 첫 실행 시 cBioPortal에서 입력 자료를 받기 위해 필요 |
| 실행 파일 | [`tcga_colorectal_integrated_no_comments.py`](./tcga_colorectal_integrated_no_comments.py) |
| 주피터 노트북 | 이 파이썬 파일을 실행하는 데 필요하지 않음 |

윈도우에서 파이썬 파일이 있는 폴더를 엽니다. **파일 탐색기 주소창에 `cmd`를 입력하고 Enter**를 누르면 해당 폴더에서 명령 프롬프트가 열립니다. 아래 명령을 한 줄씩 실행합니다.

```bat
py --version
py -m pip install matplotlib
py tcga_colorectal_integrated_no_comments.py
```

- `py --version`: 실행에 사용할 파이썬 버전을 확인합니다.
- `py -m pip install matplotlib`: 그래프 라이브러리를 설치합니다. 이미 설치돼 있으면 건너뛸 수 있습니다.
- 마지막 명령: 입력 자료를 읽고 실제 분석을 실행합니다.

**첫 실행에서 프로그램이 데이터를 자동으로 내려받습니다.** 입력 JSON은 `tcga_stage_data/`에 저장하고, 다음 실행부터는 저장된 자료를 우선 사용합니다. 내 컴퓨터에서 다시 실행해 생성한 결과는 `tcga_integrated_results/`에 저장됩니다. **이 GitHub 저장소에서는 열람하기 쉽도록 제출용 결과 파일을 `README.md`와 같은 위치에 올렸습니다.**

## 3. 사용 데이터

- **출처:** [cBioPortal — Colorectal Adenocarcinoma, TCGA PanCancer Atlas 2018](https://www.cbioportal.org/study/summary?id=coadread_tcga_pan_can_atlas_2018)
- **연구 ID:** `coadread_tcga_pan_can_atlas_2018`
- **분석 유전자:** `KRAS`, `APC`, `TP53`, `PIK3CA`
- **변이 검사 대상:** 종양 표본 **534개**, 고유 환자 **534명**

| 입력 자료 | 분석에서 사용하는 방법 |
|---|---|
| 유전자별 변이 기록 | 각 종양 표본에서 특정 유전자 변이가 한 번이라도 기록됐는지 확인 |
| 변이 검사 대상 표본 목록 | 해당 유전자 변이가 기록되지 않은 검사 대상도 비율 계산의 분모에 포함 |
| 표본 ID와 환자 ID 연결 정보 | 종양 표본의 변이 기록을 환자 단위 병기 정보와 연결 |
| 병리 병기 `AJCC_PATHOLOGIC_TUMOR_STAGE` | 환자를 I–II군과 III–IV군으로 분류 |
| MSI 점수 `MSI_SCORE_MANTIS` | 공개 자료의 점수 기준에 따라 종양 표본을 분류 |
| 변이 수 `MUTATION_COUNT` | 네 유전자로 범위를 제한하지 않고, 연구에 기록된 표본별 변이 수를 비교 |

공식 자료 링크: [임상 항목 및 MANTIS 점수 기준](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-attributes) · [변이 검사 대상 표본 목록](https://www.cbioportal.org/api/sample-lists/coadread_tcga_pan_can_atlas_2018_sequenced/sample-ids) · [MSI 점수 자료](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=SAMPLE&attributeId=MSI_SCORE_MANTIS&pageSize=1000) · [변이 수 자료](https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=SAMPLE&attributeId=MUTATION_COUNT&pageSize=1000)

## 4. 분석 방법과 코드 구조

### 4.1 병기별 비교: 환자 단위

1. 종양 표본 ID를 환자 ID와 연결합니다.
2. `STAGE IIA` 같은 세부 병기를 정리해 **I–II군** 또는 **III–IV군**으로 묶습니다. 병기가 없거나 그룹 기록이 충돌한 환자는 제외합니다.
3. 한 환자에게 같은 유전자의 변이가 여러 번 기록되어도 **한 명**으로 셉니다.
4. **유전자 변이가 기록된 환자 수 ÷ 해당 병기군의 비교 대상 환자 수 × 100**으로 비율을 구합니다.

### 4.2 MSI 비교: 종양 표본 단위

| MANTIS 점수 | 분류 |
|---|---|
| 0.4 미만 | MSS |
| 0.4 이상 0.6 이하 | 중간 범위 |
| 0.6 초과 | MSI |
| 점수 없음 | 미확인 |

- **산점도**에는 MSI 점수와 변이 수가 모두 있는 표본만 넣습니다. 점 하나가 종양 표본 하나입니다.
- **유전자별 비율**은 MSS와 MSI를 비교합니다. 중간 범위와 미확인 표본은 요약표에 별도로 남기고 비율 비교에서는 제외합니다.
- 한 표본에서 같은 유전자 변이가 여러 번 기록되어도 **한 표본**으로 셉니다.
- **유전자 변이가 기록된 표본 수 ÷ 해당 MSI 그룹의 비교 대상 표본 수 × 100**으로 비율을 구합니다. 전체 변이 중 특정 유전자가 차지하는 비중을 계산한 것이 아닙니다.

### 4.3 주요 코드

| 코드 | 기능 |
|---|---|
| `TARGET_GENES` | 분석 대상 유전자 목록을 지정합니다. |
| `get_inputs()`, `load_sample_attribute()` | 공식 API 또는 저장된 JSON에서 분석 자료를 불러옵니다. |
| `stage_group()`, `compare()` | 병기를 분류하고 환자별로 중복을 제거해 병기별 비율을 계산합니다. |
| `msi_group()`, `compare_msi()` | 표본을 점수 기준으로 나누고 변이 수 중앙값과 유전자별 비율을 구합니다. |
| `write_outputs()`, `write_msi_outputs()` | 결과를 CSV, PNG, TXT 파일로 저장합니다. |
| `test_compare()`, `test_msi()` | 가상 자료로 중복 제거, 분모, 결측 처리, MSI 경계값을 확인합니다. |

예를 들어 `TARGET_GENES`를 `["KRAS", "TP53"]`으로 바꾸고 다시 실행하면 두 유전자만 비교합니다. 가상 자료 테스트는 **코드가 정한 규칙대로 계산하는지** 확인하며, 실제 데이터의 차이가 통계적으로 유의한지 검정하는 절차는 아닙니다.

## 5. 실제 분석 결과

### 5.1 병기별 변이 기록 비율

검사 대상 534명 중 병기 미확인 **14명**을 제외했습니다. 병기 그룹이 충돌한 환자는 없었으며, **I–II군 296명**과 **III–IV군 224명**을 비교했습니다.

| 유전자 | 병기 I–II | 병기 III–IV |
|---|---:|---:|
| KRAS | 121/296명 (40.9%) | 89/224명 (39.7%) |
| APC | 205/296명 (69.3%) | 171/224명 (76.3%) |
| TP53 | 149/296명 (50.3%) | 155/224명 (69.2%) |
| PIK3CA | 91/296명 (30.7%) | 49/224명 (21.9%) |

![병기 I–II와 III–IV의 주요 유전자 변이 기록 비율](./stage_mutation_rates.png)

네 유전자 중 병기 그룹 간 차이가 가장 크게 관찰된 것은 **TP53**이었습니다. III–IV군의 변이 기록 비율이 I–II군보다 약 **18.9퍼센트포인트** 높았습니다. 반면 KRAS는 두 그룹에서 비슷했습니다. 서로 다른 병기군을 비교한 결과이므로, **TP53 변이가 암의 진행을 일으켰다는 뜻은 아닙니다.**

### 5.2 MSI 점수와 전체 변이 수

| MANTIS 그룹 | 표본 수 | 표본당 변이 수 중앙값 |
|---|---:|---:|
| MSS | 444개 | 97개 |
| 중간 범위 | 21개 | 127개 |
| MSI | 64개 | 1,184개 |
| 점수 미확인 | 5개 | 0개 |

![표본별 MSI MANTIS 점수와 기록된 변이 수](./msi_score_vs_mutation_count.png)

**MSI 그룹의 중앙값은 1,184개로, MSS 그룹의 97개보다 약 12.2배 높았습니다.** 중앙값은 값을 크기순으로 늘어놓았을 때 가운데에 해당하는 값입니다. 그룹의 중앙값을 비교한 것이므로, 모든 MSI 표본에서 모든 MSS 표본보다 변이가 많았다는 뜻은 아닙니다. 산점도의 세로축은 0에 가까운 값과 큰 값을 함께 보기 위해 로그를 이용해 눈금 간격을 조정했습니다.

점수 미확인 그룹의 `0개`는 **변이 수의 중앙값**이지 MSI 점수가 0이라는 뜻이 아닙니다. 점수 미확인 표본 5개는 산점도에 포함하지 않았습니다.

### 5.3 MSI 그룹별 주요 유전자 변이 기록 비율

| 유전자 | MSS | MSI |
|---|---:|---:|
| KRAS | 186/444개 (41.9%) | 18/64개 (28.1%) |
| APC | 345/444개 (77.7%) | 26/64개 (40.6%) |
| TP53 | 285/444개 (64.2%) | 18/64개 (28.1%) |
| PIK3CA | 111/444개 (25.0%) | 27/64개 (42.2%) |

![MSS와 MSI 그룹의 주요 유전자 변이 기록 비율](./msi_mutation_rates.png)

MSI 그룹에서 전체 변이 수 중앙값은 더 높았지만, **KRAS·APC·TP53의 변이 기록 비율은 MSS 그룹에서 더 높았습니다.** 반대로 **PIK3CA는 MSI 그룹에서 42.2%, MSS 그룹에서 25.0%** 였습니다. 전체 변이가 많이 기록된 그룹이라고 해서, 선택한 유전자 모두에 변이가 더 흔한 것은 아니었습니다.

## 6. 파일 안내

| 파일 | 내용 |
|---|---|
| [`tcga_colorectal_integrated_no_comments.py`](./tcga_colorectal_integrated_no_comments.py) | 데이터 수집, 집계, 테스트, 결과 저장을 수행하는 파이썬 코드 |
| [`stage_mutation_rates.csv`](./stage_mutation_rates.csv) | 병기별 유전자 변이 기록 환자 수와 비율 |
| [`stage_mutation_rates.png`](./stage_mutation_rates.png) | 병기별 유전자 변이 기록 비율 그래프 |
| [`stage_summary.txt`](./stage_summary.txt) | 병기 분석의 대상 수, 제외 수, 주요 결과 요약 |
| [`msi_sample_summary.csv`](./msi_sample_summary.csv) | MSI 그룹별 표본 수, 변이 수 결측 건수와 중앙값 |
| [`msi_score_vs_mutation_count.png`](./msi_score_vs_mutation_count.png) | MSI 점수와 변이 수를 나타낸 산점도 |
| [`msi_mutation_rates.csv`](./msi_mutation_rates.csv) | MSS·MSI 그룹별 유전자 변이 기록 표본 수와 비율 |
| [`msi_mutation_rates.png`](./msi_mutation_rates.png) | MSS·MSI 그룹별 유전자 변이 기록 비율 그래프 |

## 7. 해석 범위와 후속 분석

- **탐색적 분석입니다.** 결과는 이 TCGA 연구에서 관찰된 차이를 보여 주며, 통계적 유의성이나 인과관계를 입증하지 않습니다.
- **병기 분석은 환자 단위, MSI 분석은 종양 표본 단위입니다.** 결과의 분모를 해석할 때 두 단위를 구분해야 합니다.
- **변이 기록이 없다고 해서 실제 변이가 없다는 뜻은 아닙니다.** 유전자별 세부 검사 범위는 별도로 검증하지 않았습니다.
- **MSS와 MSI의 그룹 크기가 다릅니다.** 비율만 보지 않고 비교 대상 표본 수인 444개와 64개를 함께 확인해야 합니다.
- **병기와 MSI는 각각 비교했습니다.** 다음에는 병기와 MSI를 교차로 나눈 그룹의 환자 수를 먼저 확인하고, 표본이 충분하다면 **같은 MSI 그룹 안에서도 TP53의 병기별 차이가 보이는지** 살펴볼 수 있습니다.


