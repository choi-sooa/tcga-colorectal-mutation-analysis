# TCGA 대장암 유전자 변이 분석 프로젝트

본 저장소는 TCGA 대장암(`coadread_tcga_pan_can_atlas_2018`) 실제 연구 데이터를 활용해 단계별로 진행한 파이썬 데이터 분석 프로젝트입니다.

---

## [1차 프로젝트] KRAS 단일 유전자 아미노산 치환 위치별 변이 분석

### 1. 프로그램 목적
- TCGA 대장암 환자 데이터에서 주요 종양유전자인 `KRAS`의 단일 아미노산 치환(missense) 변이가 어떤 아미노산 위치에 집중되어 나타나는지 파악합니다
- 위치별 종양 표본 수를 집계하여 주요 변이 핫스팟(예: G12, G13 등)의 분포를 확인합니다.

### 2. 필요한 자료
- **실행 환경**: Python 3, 시각화 패키지(`matplotlib` 등)
- **데이터 출처(cBioPortal API)**:
  - 연구: `coadread_tcga_pan_can_atlas_2018`
  - `KRAS` (`entrezGeneId: 3845`) 변이 프로파일 데이터

### 3. 분석하는 데이터 및 입력·처리·출력
- **분석 대상**: `KRAS` 유전자의 단일 아미노산 치환 변이 기록 및 종양 표본 데이터
- **입력**: cBioPortal API에서 조회한 `KRAS` 변이 데이터
- **처리**: 단일 아미노산 치환 변이만 필터링한 뒤, 아미노산 치환 위치별로 종양 표본 수를 집계 및 정렬
- **출력 및 결과 파일**: 아미노산 위치별 종양 표본 수 집계 결과표 및 분포 시각화 그래프

---

## [2차 프로젝트] 병리 병기별 주요 유전자 변이 기록 비율 비교

### 1. 프로그램 목적
- TCGA 대장암 코호트에서 병리 병기 그룹(`I-II` vs `III-IV`)에 따라 주요 유전자(`KRAS`, `APC`, `TP53`, `PIK3CA`)의 변이 기록 비율이 어떻게 다르게 나타나는지 비교합니다.
- 1차 분석(단일 유전자 위치별 종양 표본 수 집계)과 달리, 여러 유전자를 대상으로 **고유 환자 단위**의 기록 비율을 산출합니다.
- 본 분석은 기술적 탐색 비교를 목적으로 하며, 인과관계·예측·통계적 유의성을 의미하지 않고, 변이 기록 없음이 생물학적 변이 부재를 증명하지 않습니다.

### 2. 필요한 자료
- **실행 환경 및 라이브러리**: Python 3, `matplotlib` 패키지, 첫 데이터 다운로드 시 인터넷 연결
- **외부 데이터 출처(cBioPortal API)**:
  - 연구: `coadread_tcga_pan_can_atlas_2018`
  - 환자 병리 병기(`AJCC_PATHOLOGIC_TUMOR_STAGE`): `/studies/coadread_tcga_pan_can_atlas_2018/clinical-data`
  - 표본-환자 연결 정보: `/studies/coadread_tcga_pan_can_atlas_2018/samples`
  - 
### 3. 분석하는 데이터 및 실행 요약
- **변이 검사 대상**: `534`개 표본 / `534`명
- **병기 그룹 분류 및 제외 기준**:
  - `I-II`: `296`명 (`I`, `IA`, `IB`, `IC`, `II`, `IIA`, `IIB`, `IIC`)
  - `III-IV`: `224`명 (`III`, `IIIA`, `IIIB`, `IIIC`, `IV`, `IVA`, `IVB`, `IVC`)
  - 제외: 병기 미확인 `14`명, 병기 그룹 충돌 `0`명
- **분모**: 해당 병기 그룹에 속하면서 변이 검사 대상인 고유 환자 수
- **분자**: 분모 환자 중 검사 대상 표본 하나 이상에서 해당 유전자 변이가 기록된 고유 환자 수(동일 환자 중복 집계 방지)

| 유전자 | 병기 그룹 | 변이 기록 환자 / 그룹 전체 | 비율 |
| :--- | :--- | :---: | :---: |
| KRAS | I-II | 121 / 296 | 40.9% |
| KRAS | III-IV | 89 / 224 | 39.7% |
| APC | I-II | 205 / 296 | 69.3% |
| APC | III-IV | 171 / 224 | 76.3% |
| TP53 | I-II | 149 / 296 | 50.3% |
| TP53 | III-IV | 155 / 224 | 69.2% |
| PIK3CA | I-II | 91 / 296 | 30.7% |
| PIK3CA | III-IV | 49 / 224 | 21.9% |

### 4. 입력 처리
1. `validate_genes()`로 대상 유전자 목록(`KRAS`, `APC`, `TP53`, `PIK3CA`)을 정규화하고 유효성을 검증합니다.
2. `fetch_json()`, `fetch_all_pages()`, `load_or_download()`, `get_inputs()`로 cBioPortal API에서 데이터를 받아 `tcga_stage_data/` 폴더에 JSON으로 캐시하고, 이후 실행에서는 저장된 파일을 재사용합니다.
3. `stage_group()`으로 병기 문자열을 정리해 `"I-II"`, `"III-IV"`, 또는 판별 불가(`None`)로 분류합니다.
4. `build_patient_groups()`와 `compare()`에서 딕셔너리로 표본 ID와 환자 ID를 연결하고, 집합(`set`)으로 중복을 제거한 뒤 병기 미확인·충돌 환자를 제외하고 유전자별·병기별 환자 수와 비율을 계산합니다.
5. `test_compare()`로 가상 데이터를 이용한 단위 검증을 먼저 수행합니다.

### 5. 출력 및 결과 파일
- **콘솔 출력**: 단위 테스트 통과 안내 및 요약 결과표 출력
- **캐시 폴더 (`tcga_stage_data/`)**: 내려받은 원본 JSON 데이터 보관
- **결과 폴더 (`tcga_stage_results/`)**:
  - `stage_mutation_rates.csv`: 유전자별·병기 그룹별 변이 유무 환자 수, 전체 환자 수, 변이 비율(%) 표
  - `stage_mutation_rates.png`: 병기 그룹(`I-II`, `III-IV`)별 유전자 변이 기록 비율 비교 막대그래프
  - `stage_summary.txt`: 코호트 집계 기준, 제외 인원, 주의사항 및 요약 표 텍스트

### 6. 사용한 코드 구성
- `tcga_stage_class.py`: 데이터 수집(`validate_genes`, `fetch_json`, `fetch_all_pages`, `load_or_download`, `get_inputs`), 병기 분류 및 코호트 비교(`stage_group`, `build_patient_groups`, `compare`), 검증(`test_compare`), 결과 저장 및 시각화(`write_outputs`, `main`)를 담은 메인 파이썬 스크립트
