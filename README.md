# TCGA 대장암 유전자 변이 분석 프로젝트

본 저장소는 TCGA 대장암(`coadread_tcga_pan_can_atlas_2018`) 실제 연구 데이터를 활용해 단계별로 진행한 파이썬 데이터 분석 프로젝트입니다[cite: 1].

---

## [1차 프로젝트] KRAS 단일 유전자 아미노산 치환 위치별 변이 분석

### 1. 프로그램 목적
- TCGA 대장암 환자 데이터에서 주요 종양유전자인 `KRAS`의 단일 아미노산 치환(missense) 변이가 어떤 아미노산 위치에 집중되어 나타나는지 파악합니다[cite: 1].
- 위치별 종양 표본 수를 집계하여 주요 변이 핫스팟(예: G12, G13 등)의 분포를 확인합니다[cite: 1].

### 2. 필요한 자료
- **실행 환경**: Python 3, 시각화 패키지(`matplotlib` 등)[cite: 1]
- **데이터 출처(cBioPortal API)**:
  - 연구: `coadread_tcga_pan_can_atlas_2018`[cite: 1]
  - `KRAS` (`entrezGeneId: 3845`) 변이 프로파일 데이터[cite: 1]

### 3. 분석하는 데이터 및 입력·처리·출력
- **분석 대상**: `KRAS` 유전자의 단일 아미노산 치환 변이 기록 및 종양 표본 데이터[cite: 1]
- **입력**: cBioPortal API에서 조회한 `KRAS` 변이 데이터[cite: 1]
- **처리**: 단일 아미노산 치환 변이만 필터링한 뒤, 아미노산 치환 위치별로 종양 표본 수를 집계 및 정렬[cite: 1]
- **출력 및 결과 파일**: 아미노산 위치별 종양 표본 수 집계 결과표 및 분포 시각화 그래프[cite: 1]

---

## [2차 프로젝트] 병리 병기별 주요 유전자 변이 기록 비율 비교

### 1. 프로그램 목적
- TCGA 대장암 코호트에서 병리 병기 그룹(`I-II` vs `III-IV`)에 따라 주요 유전자(`KRAS`, `APC`, `TP53`, `PIK3CA`)의 변이 기록 비율이 어떻게 다르게 나타나는지 비교합니다[cite: 1].
- 1차 분석(단일 유전자 위치별 종양 표본 수 집계)과 달리, 여러 유전자를 대상으로 **고유 환자 단위**의 기록 비율을 산출합니다[cite: 1].
- 본 분석은 기술적 탐색 비교를 목적으로 하며, 인과관계·예측·통계적 유의성을 의미하지 않고, 변이 기록 없음이 생물학적 변이 부재를 증명하지 않습니다[cite: 1].

### 2. 필요한 자료
- **실행 환경 및 라이브러리**: Python 3, `matplotlib` 패키지, 첫 데이터 다운로드 시 인터넷 연결[cite: 1]
- **외부 데이터 출처(cBioPortal API)**:
  - 연구: `coadread_tcga_pan_can_atlas_2018`[cite: 1]
  - 환자 병리 병기(`AJCC_PATHOLOGIC_TUMOR_STAGE`): `/studies/coadread_tcga_pan_can_atlas_2018/clinical-data`[cite: 1]
  - 표본-환자 연결 정보: `/studies/coadread_tcga_pan_can_atlas_2018/samples`[cite: 1]
