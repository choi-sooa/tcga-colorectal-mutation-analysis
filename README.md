# tcga-colorectal-mutation-analysis
 대장암 유전자 변이 분석
TCGA 대장암 연구 데이터를 파이썬으로 분석하는 프로젝트입니다.
현재 공개한 1차 분석에서는 **KRAS 아미노산 치환이 단백질의 어느 위치에서 많이 나타나는지** 확인했습니다.

## 데이터와 분석 방법

- 데이터 출처: [cBioPortal — Colorectal Adenocarcinoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study/summary?id=coadread_tcga_pan_can_atlas_2018)
- 입력 데이터: 해당 연구에서 받은 KRAS 변이 기록 223행
- 집계 기준: `G12D`처럼 아미노산 하나가 다른 아미노산으로 바뀐 기록에서 위치 번호를 추출했습니다. 같은 종양 표본의 같은 위치는 한 번만 셌습니다.

## 주요 결과

- KRAS 아미노산 치환은 총 **12개 위치**에서 관찰됐습니다.
- 가장 많이 관찰된 위치는 **12번(141개 표본)** 이었고, **13번에서는 39개 표본**이 확인됐습니다.
- 집계 대상 치환이 있는 216개 고유 표본 중 179개(82.9%)에서 12번 또는 13번 치환이 관찰됐습니다. 이 수치는 전체 대장암 환자의 비율이 아닙니다.

![KRAS 아미노산 위치별 종양 표본 수 그래프](kras_positions.png)

## 실행 방법

Windows에서 저장소 파일을 내려받고, 파일이 있는 폴더의 터미널에서 아래 명령을 실행합니다.

```powershell
py -m pip install matplotlib
py analyze_kras_fixed.py tcga_kras_input.csv --out tcga_result
```

실행하면 `tcga_result` 폴더에 결과표, 그래프, 요약 파일이 생성됩니다.

## 파일 안내

- [분석 코드](analyze_kras_fixed.py)
- [입력 데이터](tcga_kras_input.csv)
- [결과표](kras_counts.csv)
- [결과 그래프](kras_positions.png)
- [결과 요약](kras_summary.txt)
