TARGET_GENES = ["KRAS", "APC", "TP53", "PIK3CA"]

import csv
import json
from pathlib import Path
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

STUDY = "coadread_tcga_pan_can_atlas_2018"
API = "https://www.cbioportal.org/api"
STAGE_ATTRIBUTE = "AJCC_PATHOLOGIC_TUMOR_STAGE"
GENE_IDS = {"KRAS": 3845, "APC": 324, "TP53": 7157, "PIK3CA": 5290}
STAGE_GROUPS = ("I-II", "III-IV")
MODEL_DIR = Path("tcga_stage_data")
RESULT_DIR = Path("tcga_integrated_results")





def validate_genes(genes):
    genes = list(dict.fromkeys(g.strip().upper() for g in genes))
    if not genes or any(g not in GENE_IDS for g in genes):
        raise ValueError("KRAS, APC, TP53, PIK3CA 중 하나 이상을 선택하세요.")
    return genes


def read_json(path, params=None):
    """공식 API에서 한 요청의 JSON 목록을 읽습니다."""
    url = API + path + ("?" + urlencode(params) if params else "")
    req = Request(url, headers={"Accept": "application/json", "User-Agent": "TCGA-Stage-Notebook/1.0"})
    try:
        with urlopen(req, timeout=45) as response:
            rows = json.load(response)
    except (URLError, TimeoutError, ValueError) as exc:
        raise RuntimeError(f"cBioPortal 데이터를 읽지 못했습니다: {exc}\n주소: {url}") from exc
    if not isinstance(rows, list):
        raise ValueError(f"cBioPortal 응답이 데이터 목록이 아닙니다: {url}")
    return rows


def read_all_pages(path, params=None):
    rows, page_size = [], 1000
    for page in range(20):
        batch = read_json(path, {**(params or {}), "pageSize": page_size, "pageNumber": page})
        rows.extend(batch)
        if len(batch) < page_size:
            return rows
    raise RuntimeError("페이지 제한에 도달했습니다. 일부 데이터만으로 분석하지 않습니다.")


def get_inputs(genes, data_dir=MODEL_DIR):
    """처음에는 내려받고, 이후에는 같은 폴더의 원본 JSON을 사용합니다."""
    data_dir.mkdir(parents=True, exist_ok=True)
    profile = f"/molecular-profiles/{STUDY}_mutations/mutations"
    study = f"/studies/{STUDY}"
    sequenced = f"{STUDY}_sequenced"

    def cached(name, download):
        path = data_dir / f"{name}.json"
        if path.exists():
            data = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(data, list):
                raise ValueError(f"데이터 목록이 아닙니다: {path}")
            return data
        data = download()
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
        tmp.replace(path)
        return data

    stages = cached("patient_stages", lambda: read_all_pages(study + "/clinical-data", {
        "clinicalDataType": "PATIENT", "attributeId": STAGE_ATTRIBUTE}))
    samples = cached("study_samples", lambda: read_all_pages(study + "/samples"))
    sequenced_ids = cached("sequenced_sample_ids", lambda: read_json(f"/sample-lists/{sequenced}/sample-ids"))
    mutations = {}
    for gene in genes:
        mutations[gene] = cached(f"mutations_{gene}", lambda: read_all_pages(profile, {
            "sampleListId": sequenced, "entrezGeneId": GENE_IDS[gene], "projection": "SUMMARY"}))
        if any(row.get("entrezGeneId") != GENE_IDS[gene] for row in mutations[gene]):
            raise ValueError(f"{gene} 파일에 다른 유전자의 기록이 있습니다.")
    if not stages or not samples or not sequenced_ids:
        raise ValueError("병기, 표본 정보 또는 검사 대상 목록이 비어 있습니다.")
    return stages, samples, sequenced_ids, mutations

from math import isfinite
from statistics import median


def load_sample_attribute(attribute):
    """첫 실행에는 공식 API에서 받고, 이후에는 저장된 JSON을 읽습니다."""
    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    path = MODEL_DIR / f"sample_{attribute}.json"
    if path.exists():
        rows = json.loads(path.read_text(encoding="utf-8"))
    else:
        rows = read_all_pages(f"/studies/{STUDY}/clinical-data", {
            "clinicalDataType": "SAMPLE", "attributeId": attribute})
        if not rows:
            raise ValueError(f"공식 API가 {attribute} 데이터를 반환하지 않았습니다.")
        temp = path.with_suffix(".tmp")
        temp.write_text(json.dumps(rows, ensure_ascii=False), encoding="utf-8")
        temp.replace(path)
    if not isinstance(rows, list) or not rows:
        raise ValueError(f"읽을 수 있는 표본 기록이 없습니다: {path}")
    return rows


def numeric_by_sample(rows, is_count=False):
    """표본 ID별 숫자 딕셔너리를 만듭니다. 빈칸·잘못된 값은 제외합니다."""
    by_sample = {}
    for row in rows:
        sample_id = row["sampleId"]
        try:
            value = float(row["value"])
        except (TypeError, ValueError):
            continue
        if not isfinite(value) or value < 0 or (is_count and not value.is_integer()):
            continue
        if sample_id in by_sample and by_sample[sample_id] != value:
            raise ValueError(f"한 표본에 서로 다른 값이 기록됐습니다: {sample_id}")
        by_sample[sample_id] = int(value) if is_count else value
    return by_sample

def stage_group(value):
    """병기 표기를 정리한 뒤 두 그룹 중 하나를 반환합니다."""
    stage = str(value or "").strip().upper()
    if stage.startswith("STAGE "):
        stage = stage[6:].strip()
    if stage in ("I", "IA", "IB", "IC", "II", "IIA", "IIB", "IIC"):
        return "I-II"
    if stage in ("III", "IIIA", "IIIB", "IIIC", "IV", "IVA", "IVB", "IVC"):
        return "III-IV"
    return None


def compare(stages, samples, sequenced_ids, mutations):
    sample_to_patient = {}
    for record in samples:
        sample_to_patient[record["sampleId"]] = record["patientId"]

    sequenced_samples = set(sequenced_ids)
    sequenced_patients = set()
    for sample_id in sequenced_samples:
        if sample_id not in sample_to_patient:
            raise ValueError(f"검사 표본을 환자 ID와 연결할 수 없습니다: {sample_id}")
        sequenced_patients.add(sample_to_patient[sample_id])

    patient_to_group = {}
    conflicting_patients = set()
    for record in stages:
        patient_id = record["patientId"]
        group = stage_group(record.get("value"))
        if group is None:
            continue
        if patient_id in patient_to_group and patient_to_group[patient_id] != group:
            conflicting_patients.add(patient_id)
        else:
            patient_to_group[patient_id] = group

    cohorts = {"I-II": set(), "III-IV": set()}
    no_stage = 0
    conflict = 0
    for patient_id in sequenced_patients:
        if patient_id in conflicting_patients:
            conflict += 1
        elif patient_id not in patient_to_group:
            no_stage += 1
        else:
            group = patient_to_group[patient_id]
            cohorts[group].add(patient_id)
    if not cohorts["I-II"] or not cohorts["III-IV"]:
        raise ValueError("환자가 0명인 병기 그룹이 있어 비교할 수 없습니다.")

    results = []
    for gene, records in mutations.items():
        mutated_patients = set()
        for record in records:
            sample_id = record["sampleId"]
            if sample_id in sequenced_samples:
                mutated_patients.add(sample_to_patient[sample_id])

        for group in STAGE_GROUPS:
            patients = cohorts[group]
            total = len(patients)
            mutated = 0
            for patient_id in patients:
                if patient_id in mutated_patients:
                    mutated += 1

            results.append({"gene": gene, "stage_group": group,
                            "with_recorded_mutation": mutated,
                            "without_recorded_mutation": total - mutated,
                            "total_patients": total,
                            "mutation_pct": mutated / total * 100})

    audit = {"sequenced_samples": len(sequenced_samples),
             "sequenced_patients": len(sequenced_patients),
             "stage_group_counts": {"I-II": len(cohorts["I-II"]), "III-IV": len(cohorts["III-IV"])},
             "excluded_no_usable_stage": no_stage,
             "excluded_conflicting_groups": conflict}
    return results, audit

MSI_GROUPS = ("MSS", "Indeterminate", "MSI", "Missing")
MSI_COLORS = {"MSS": "#1751D0", "Indeterminate": "#505A74", "MSI": "#E2661E"}


def msi_group(score):
    if score is None:
        return "Missing"
    if score < 0.4:
        return "MSS"
    if score > 0.6:
        return "MSI"
    return "Indeterminate"


def compare_msi(sequenced_ids, msi_records, count_records, mutations):
    scores = numeric_by_sample(msi_records)
    counts = numeric_by_sample(count_records, is_count=True)
    cohorts = {group: set() for group in MSI_GROUPS}
    points = []
    for sample_id in sorted(set(sequenced_ids)):
        score = scores.get(sample_id)
        group = msi_group(score)
        cohorts[group].add(sample_id)
        if score is not None and sample_id in counts:
            points.append((score, counts[sample_id], group))

    audit_rows = []
    for group in MSI_GROUPS:
        cohort = cohorts[group]
        available_counts = [counts[sample_id] for sample_id in cohort if sample_id in counts]
        audit_rows.append({"mantis_group": group, "sequenced_samples": len(cohort),
                           "mutation_count_available": len(available_counts),
                           "mutation_count_missing": len(cohort) - len(available_counts),
                           "median_mutation_count": median(available_counts) if available_counts else None})

    rates = []
    for gene, records in mutations.items():
        mutated = set()
        for row in records:
            mutated.add(row["sampleId"])
        for group in ("MSS", "MSI"):
            cohort = cohorts[group]
            n = len(cohort)
            hits = len(cohort & mutated)
            rates.append({"gene": gene, "mantis_group": group, "mutated_samples": hits,
                          "total_samples": n, "mutation_pct": round(100 * hits / n, 2) if n else None})
    return audit_rows, rates, points


def test_msi():
    assert [msi_group(x) for x in (0.39, 0.4, 0.6, 0.61, None)] == list(("MSS", "Indeterminate", "Indeterminate", "MSI", "Missing"))
    scores = [{"sampleId": s, "value": v} for s, v in [("A", "0.2"), ("B", "0.8"), ("C", "0.5"), ("D", "0.3"), ("E", "NA")]]
    counts = [{"sampleId": "A", "value": "0"}, {"sampleId": "B", "value": "120"}]
    audit, rates, points = compare_msi("ABCDE", scores, counts, {"KRAS": [{"sampleId": "A"}, {"sampleId": "A"}]})
    assert audit[0]["median_mutation_count"] == 0 and audit[0]["mutation_count_missing"] == 1
    assert rates[0]["mutation_pct"] == 50 and rates[1]["mutation_pct"] == 0
    assert len(points) == 2 and audit[3]["sequenced_samples"] == 1
    no_msi_audit, no_msi_rates, _ = compare_msi("A", scores, counts, {"KRAS": []})
    assert no_msi_audit[2]["sequenced_samples"] == 0 and no_msi_rates[1]["mutation_pct"] is None
    print("MSI 테스트 통과: 경계값, 결측, 중복과 분모")

def test_compare():
    """가상 환자: 중복은 한 명으로, 변이 기록 없는 검사 환자도 분모에."""
    stages = [{"patientId": "A", "value": "STAGE IIA"},
              {"patientId": "B", "value": "STAGE I"},
              {"patientId": "C", "value": "STAGE IIIC"}]
    samples = [{"sampleId": s, "patientId": p}
               for s, p in [("s1", "A"), ("s2", "B"), ("s3", "C"), ("s4", "D"), ("s5", "A")]]
    mutations = {"KRAS": [{"sampleId": s} for s in ("s1", "s1", "s5", "s4")]}
    rows, audit = compare(stages, samples, [s["sampleId"] for s in samples], mutations)
    assert stage_group("STAGE IVB") == "III-IV" and stage_group("Unknown") is None
    assert rows[0]["with_recorded_mutation"] == 1 and rows[0]["total_patients"] == 2
    assert rows[0]["mutation_pct"] == 50 and rows[1]["mutation_pct"] == 0
    assert audit["excluded_no_usable_stage"] == 1
    print("테스트 통과: 환자 중복 제거, 분모, 병기 결측 처리")


def write_outputs(rows, audit, folder=RESULT_DIR):
    try:
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:
        raise RuntimeError("matplotlib가 필요합니다. 노트북에서 %pip install matplotlib 실행 후 재시도하세요.") from exc

    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "stage_mutation_rates.csv").open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "mutation_pct": f'{row["mutation_pct"]:.2f}'})

    counts = audit["stage_group_counts"]
    summary = [
        "TCGA 대장암 주요 유전자 변이와 병리 병기 비교",
        f'변이 검사 대상: {audit["sequenced_samples"]}개 표본 / {audit["sequenced_patients"]}명',
        f'비교 대상: I–II {counts["I-II"]}명 / III–IV {counts["III-IV"]}명',
        f'제외: 병기 미확인 {audit["excluded_no_usable_stage"]}명 / 병기 그룹 충돌 {audit["excluded_conflicting_groups"]}명',
        "변이 있음: 검사 대상 표본 중 하나 이상에 해당 유전자 변이가 기록된 환자.",
        "원본 변이 프로파일에 올라온 기록을 사용하며, 이전 KRAS 위치 분석과 달리 단일 아미노산 치환으로 제한하지 않습니다.",
        "기록 없음은 변이 부재의 증명이 아닙니다. 유전자별 세부 검사 범위는 따로 검증하지 않았습니다.",
        "기술적 탐색 비교이며 인과관계·예측·통계적 유의성을 뜻하지 않습니다.",
        "", "유전자 | 병기 | 변이 기록 환자 / 그룹 전체 | 비율",
    ]
    for row in rows:
        summary.append(f'{row["gene"]:6} | {row["stage_group"]:6} | '
                       f'{row["with_recorded_mutation"]:>3} / {row["total_patients"]:<3} | {row["mutation_pct"]:5.1f}%')
    text = "\n".join(summary)
    (folder / "stage_summary.txt").write_text(text + "\n", encoding="utf-8")
    print(text)

    genes = list(dict.fromkeys(r["gene"] for r in rows))
    lookup = {(r["gene"], r["stage_group"]): r["mutation_pct"] for r in rows}
    surface, ink, secondary = "#FDFDFF", "#1E2433", "#505A74"
    fig, ax = plt.subplots(figsize=(8.1, 4.5), facecolor=surface, layout="constrained")
    ax.set_facecolor(surface)
    for group, color, shift in [("I-II", "#1751D0", -0.19), ("III-IV", "#E2661E", 0.19)]:
        values = [lookup[(gene, group)] for gene in genes]
        ax.bar([i + shift for i in range(len(genes))], values, width=0.36,
               label=f"Stage {group} (n={counts[group]})", color=color)
    ax.set_xticks(range(len(genes)), genes)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Patients with recorded mutation (%)", color=secondary)
    ax.set_title("Colorectal cancer mutations by pathologic stage", loc="left", color=ink, fontweight="bold")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E2E6F0", linewidth=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#CDD3E0")
    ax.tick_params(colors=secondary)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2, frameon=False, labelcolor=secondary)
    fig.savefig(folder / "stage_mutation_rates.png", dpi=160, bbox_inches="tight", facecolor=surface)
    plt.close(fig)

def save_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_msi_outputs(audit, rates, points, folder=RESULT_DIR):
    import matplotlib.pyplot as plt
    folder.mkdir(parents=True, exist_ok=True)
    save_csv(folder / "msi_sample_summary.csv", audit)
    save_csv(folder / "msi_mutation_rates.csv", rates)
    print("\nMANTIS 그룹 | 검사 대상 표본 | 변이 수 확인 | 변이 수 결측 | 중앙값")
    for row in audit:
        med = row["median_mutation_count"]
        med = "NA" if med is None else med
        print(row["mantis_group"], row["sequenced_samples"], row["mutation_count_available"],
              row["mutation_count_missing"], med, sep=" | ")
    print("\n유전자 | MANTIS 그룹 | 변이 기록 표본 / 비교 표본 | 비율")
    for row in rates:
        pct = "NA" if row["mutation_pct"] is None else f'{row["mutation_pct"]:.1f}%'
        print(f'{row["gene"]} | {row["mantis_group"]} | {row["mutated_samples"]}/{row["total_samples"]} | {pct}')

    fig, ax = plt.subplots(figsize=(8, 4.7), layout="constrained", facecolor="#FDFDFF")
    for group in MSI_GROUPS[:3]:
        selected = [(x, y) for x, y, label in points if label == group]
        if selected:
            x, y = zip(*selected)
            ax.scatter(x, y, color=MSI_COLORS[group], alpha=0.65, s=22,
                       label=f"{group} (n={len(x)})")
    ax.set(xlabel="MSI MANTIS score", ylabel="Recorded mutation count",
           title="Recorded mutation count by MANTIS score")
    if points:
        ax.set_yscale("symlog", linthresh=1)
        ax.set_ylim(bottom=0)
        ax.axvline(0.4, color="#9CA5BE", linestyle="--", linewidth=0.8)
        ax.axvline(0.6, color="#9CA5BE", linestyle="--", linewidth=0.8)
        ax.legend(frameon=False)
    else:
        ax.text(.5, .5, "No samples with both measurements", transform=ax.transAxes, ha="center")
    fig.savefig(folder / "msi_score_vs_mutation_count.png", dpi=170)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 4.7), layout="constrained", facecolor="#FDFDFF")
    genes = list(dict.fromkeys(row["gene"] for row in rates))
    for group, shift in (("MSS", -.19), ("MSI", .19)):
        subset = [row for row in rates if row["mantis_group"] == group]
        total = subset[0]["total_samples"]
        xs = [i + shift for i in range(len(genes))]
        if total:
            bars = ax.bar(xs, [row["mutation_pct"] for row in subset], width=.36,
                          color=MSI_COLORS[group], label=f"{group} (n={total})")
            ax.bar_label(bars, fmt="%.1f%%", fontsize=8, padding=2)
        else:
            for x in xs:
                ax.text(x, 2, "NA", ha="center", fontsize=8, color=MSI_COLORS[group])
    ax.set_xticks(range(len(genes)), genes)
    ax.set(ylim=(0, 108), yticks=range(0, 101, 20), ylabel="Samples with recorded mutation (%)",
           title="Recorded gene mutations by MANTIS group")
    ax.grid(axis="y", alpha=.23)
    ax.set_axisbelow(True)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False)
    fig.savefig(folder / "msi_mutation_rates.png", dpi=170)
    plt.close(fig)
    if any(row["total_samples"] == 0 for row in rates):
        print("주의: 비교 표본이 없는 그룹은 0%가 아닌 NA로 표시했습니다.")

if __name__ == "__main__":
    test_compare()
    test_msi()
    genes = validate_genes(TARGET_GENES)
    stages, samples, sequenced_ids, mutations = get_inputs(genes)
    msi_records = load_sample_attribute("MSI_SCORE_MANTIS")
    count_records = load_sample_attribute("MUTATION_COUNT")
    stage_rows, stage_audit = compare(stages, samples, sequenced_ids, mutations)
    msi_audit, msi_rates, points = compare_msi(sequenced_ids, msi_records, count_records, mutations)
    write_outputs(stage_rows, stage_audit)
    write_msi_outputs(msi_audit, msi_rates, points)
    print(f"\n결과 폴더: {RESULT_DIR.resolve()}")
