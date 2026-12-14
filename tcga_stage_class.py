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
DATA_DIR = Path("tcga_stage_data")
RESULT_DIR = Path("tcga_stage_results")

TARGET_GENES = ["KRAS", "APC", "TP53", "PIK3CA"]


def validate_genes(genes):
    cleaned = []
    for g in genes:
        name = g.strip().upper()
        if name not in cleaned:
            cleaned.append(name)
    if not cleaned:
        raise ValueError("유전자를 하나 이상 선택하세요.")
    for name in cleaned:
        if name not in GENE_IDS:
            raise ValueError(f"지원하지 않는 유전자입니다: {name}")
    return cleaned


def fetch_json(path, params=None):
    url = API + path
    if params:
        url = url + "?" + urlencode(params)
    req = Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "TCGA-Stage-Script/1.0",
        },
    )
    try:
        with urlopen(req, timeout=45) as resp:
            data = json.load(resp)
    except (URLError, TimeoutError, ValueError) as exc:
        raise RuntimeError(f"API 요청 실패: {exc}\n주소: {url}") from exc

    if not isinstance(data, list):
        raise ValueError(f"예상한 목록 형태가 아닙니다: {url}")
    return data


def fetch_all_pages(path, params=None):
    all_rows = []
    page_size = 1000
    for page in range(20):
        query = dict(params or {})
        query["pageSize"] = page_size
        query["pageNumber"] = page
        batch = fetch_json(path, query)
        all_rows.extend(batch)
        if len(batch) < page_size:
            return all_rows
    raise RuntimeError("최대 페이지 수에 도달했습니다.")


def load_or_download(cache_name, fetcher, data_dir=DATA_DIR):
    data_dir.mkdir(parents=True, exist_ok=True)
    cache_path = data_dir / f"{cache_name}.json"

    if cache_path.exists():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        if not isinstance(cached, list):
            raise ValueError(f"캐시 파일 형식이 올바르지 않습니다: {cache_path}")
        return cached

    rows = fetcher()
    tmp_path = cache_path.with_suffix(".tmp")
    tmp_path.write_text(json.dumps(rows, ensure_ascii=False), encoding="utf-8")
    tmp_path.replace(cache_path)
    return rows


def get_inputs(genes, data_dir=DATA_DIR):
    study_path = f"/studies/{STUDY}"
    seq_list_id = f"{STUDY}_sequenced"
    mut_path = f"/molecular-profiles/{STUDY}_mutations/mutations"

    stages = load_or_download(
        "patient_stages",
        lambda: fetch_all_pages(
            study_path + "/clinical-data",
            {"clinicalDataType": "PATIENT", "attributeId": STAGE_ATTRIBUTE},
        ),
        data_dir=data_dir,
    )
    samples = load_or_download(
        "study_samples",
        lambda: fetch_all_pages(study_path + "/samples"),
        data_dir=data_dir,
    )
    sequenced_ids = load_or_download(
        "sequenced_sample_ids",
        lambda: fetch_json(f"/sample-lists/{seq_list_id}/sample-ids"),
        data_dir=data_dir,
    )

    mutations = {}
    for gene in genes:
        gene_id = GENE_IDS[gene]
        rows = load_or_download(
            f"mutations_{gene}",
            lambda gid=gene_id: fetch_all_pages(
                mut_path,
                {"sampleListId": seq_list_id, "entrezGeneId": gid, "projection": "SUMMARY"},
            ),
            data_dir=data_dir,
        )
        for row in rows:
            if row.get("entrezGeneId") != gene_id:
                raise ValueError(f"{gene} 데이터에 다른 유전자 기록이 섞여 있습니다.")
        mutations[gene] = rows

    if not stages or not samples or not sequenced_ids:
        raise ValueError("필수 데이터(병기, 표본, 검사 대상)가 비어 있습니다.")

    return stages, samples, sequenced_ids, mutations


def stage_group(value):
    text = str(value or "").strip().upper()
    if text.startswith("STAGE "):
        text = text[6:].strip()

    if text in ("I", "IA", "IB", "IC", "II", "IIA", "IIB", "IIC"):
        return "I-II"
    if text in ("III", "IIIA", "IIIB", "IIIC", "IV", "IVA", "IVB", "IVC"):
        return "III-IV"
    return None


def build_patient_groups(stages, sequenced_patients):
    patient_to_group = {}
    conflicting_patients = set()

    for row in stages:
        patient_id = row["patientId"]
        group = stage_group(row.get("value"))
        if group is None:
            continue

        if patient_id in patient_to_group and patient_to_group[patient_id] != group:
            conflicting_patients.add(patient_id)
        else:
            patient_to_group[patient_id] = group

    cohorts = {"I-II": set(), "III-IV": set()}
    no_stage_count = 0
    conflict_count = 0

    for patient_id in sequenced_patients:
        if patient_id in conflicting_patients:
            conflict_count += 1
        elif patient_id not in patient_to_group:
            no_stage_count += 1
        else:
            group = patient_to_group[patient_id]
            cohorts[group].add(patient_id)

    if not cohorts["I-II"] or not cohorts["III-IV"]:
        raise ValueError("비교할 수 없는 병기 그룹(환자 0명)이 있습니다.")

    audit_counts = {
        "stage_group_counts": {
            "I-II": len(cohorts["I-II"]),
            "III-IV": len(cohorts["III-IV"]),
        },
        "excluded_no_usable_stage": no_stage_count,
        "excluded_conflicting_groups": conflict_count,
    }
    return cohorts, audit_counts


def compare(stages, samples, sequenced_ids, mutations):
    sample_to_patient = {}
    for s in samples:
        sample_to_patient[s["sampleId"]] = s["patientId"]

    sequenced_samples = set(sequenced_ids)
    sequenced_patients = set()
    for sample_id in sequenced_samples:
        if sample_id not in sample_to_patient:
            raise ValueError(f"검사 표본에 대응하는 환자가 없습니다: {sample_id}")
        sequenced_patients.add(sample_to_patient[sample_id])

    cohorts, group_audit = build_patient_groups(stages, sequenced_patients)

    rows = []
    for gene, records in mutations.items():
        mutated_patients = set()
        for rec in records:
            sample_id = rec["sampleId"]
            if sample_id in sequenced_samples:
                mutated_patients.add(sample_to_patient[sample_id])

        for group in STAGE_GROUPS:
            group_patients = cohorts[group]
            total = len(group_patients)
            mutated = 0
            for patient_id in group_patients:
                if patient_id in mutated_patients:
                    mutated += 1

            rows.append(
                {
                    "gene": gene,
                    "stage_group": group,
                    "with_recorded_mutation": mutated,
                    "without_recorded_mutation": total - mutated,
                    "total_patients": total,
                    "mutation_pct": mutated / total * 100,
                }
            )

    audit = {
        "sequenced_samples": len(sequenced_samples),
        "sequenced_patients": len(sequenced_patients),
        **group_audit,
    }
    return rows, audit


def test_compare():
    stages = [
        {"patientId": "P1", "value": "STAGE IIA"},
        {"patientId": "P2", "value": "STAGE I"},
        {"patientId": "P3", "value": "STAGE IIIC"},
    ]
    samples = [
        {"sampleId": "S1", "patientId": "P1"},
        {"sampleId": "S2", "patientId": "P2"},
        {"sampleId": "S3", "patientId": "P3"},
        {"sampleId": "S4", "patientId": "P4"},
        {"sampleId": "S5", "patientId": "P1"},
    ]
    mutations = {
        "KRAS": [
            {"sampleId": "S1"},
            {"sampleId": "S1"},
            {"sampleId": "S5"},
            {"sampleId": "S4"},
        ]
    }
    seq_ids = [s["sampleId"] for s in samples]
    rows, audit = compare(stages, samples, seq_ids, mutations)

    assert stage_group("STAGE IVB") == "III-IV"
    assert stage_group("Unknown") is None
    assert rows[0]["with_recorded_mutation"] == 1
    assert rows[0]["total_patients"] == 2
    assert rows[0]["mutation_pct"] == 50.0
    assert rows[1]["mutation_pct"] == 0.0
    assert audit["excluded_no_usable_stage"] == 1
    print("테스트 통과: 중복 환자 집계, 분모 기준, 병기 결측 처리")


def write_outputs(rows, audit, out_dir=RESULT_DIR):
    try:
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:
        raise RuntimeError(
            "matplotlib가 설치되어 있지 않습니다. 먼저 'pip install matplotlib'을 실행하세요."
        ) from exc

    out_dir.mkdir(parents=True, exist_ok=True)

    csv_path = out_dir / "stage_mutation_rates.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for r in rows:
            updated = dict(r)
            updated["mutation_pct"] = f'{r["mutation_pct"]:.2f}'
            writer.writerow(updated)

    counts = audit["stage_group_counts"]
    lines = [
        "TCGA 대장암 주요 유전자 변이와 병리 병기 비교",
        f'변이 검사 대상: {audit["sequenced_samples"]}개 표본 / {audit["sequenced_patients"]}명',
        f'비교 대상: I–II {counts["I-II"]}명 / III–IV {counts["III-IV"]}명',
        f'제외: 병기 미확인 {audit["excluded_no_usable_stage"]}명 / 병기 그룹 충돌 {audit["excluded_conflicting_groups"]}명',
        "변이 있음: 검사 대상 표본 중 하나 이상에 해당 유전자 변이가 기록된 환자.",
        "원본 변이 프로파일 기록 기준이며, 이전 KRAS 단일 아미노산 위치 집계와 다릅니다.",
        "기록 없음은 생물학적 변이 부재를 증명하지 않으며, 유전자별 세부 검사 범위는 별도 검증하지 않았습니다.",
        "기술적 비교 결과이며 인과관계, 예측, 통계적 유의성 검정을 뜻하지 않습니다.",
        "",
        "유전자 | 병기 | 변이 기록 환자 / 그룹 전체 | 비율",
    ]
    for r in rows:
        lines.append(
            f'{r["gene"]:6} | {r["stage_group"]:6} | '
            f'{r["with_recorded_mutation"]:>3} / {r["total_patients"]:<3} | {r["mutation_pct"]:5.1f}%'
        )
    summary_text = "\n".join(lines)
    (out_dir / "stage_summary.txt").write_text(summary_text + "\n", encoding="utf-8")
    print(summary_text)

    genes = []
    for r in rows:
        if r["gene"] not in genes:
            genes.append(r["gene"])

    rate_lookup = {(r["gene"], r["stage_group"]): r["mutation_pct"] for r in rows}
    bg_color = "#FDFDFF"
    title_color = "#1E2433"
    sub_color = "#505A74"

    fig, ax = plt.subplots(figsize=(8.1, 4.5), facecolor=bg_color, layout="constrained")
    ax.set_facecolor(bg_color)

    series = [
        ("I-II", "#1751D0", -0.19),
        ("III-IV", "#E2661E", 0.19),
    ]
    x_positions = list(range(len(genes)))
    for group, color, offset in series:
        heights = [rate_lookup[(g, group)] for g in genes]
        bars_x = [x + offset for x in x_positions]
        ax.bar(
            bars_x,
            heights,
            width=0.36,
            label=f"Stage {group} (n={counts[group]})",
            color=color,
        )

    ax.set_xticks(x_positions, genes)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Patients with recorded mutation (%)", color=sub_color)
    ax.set_title(
        "Colorectal cancer mutations by pathologic stage",
        loc="left",
        color=title_color,
        fontweight="bold",
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E2E6F0", linewidth=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    for spine_side in ("left", "bottom"):
        ax.spines[spine_side].set_color("#CDD3E0")
    ax.tick_params(colors=sub_color)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        ncol=2,
        frameon=False,
        labelcolor=sub_color,
    )

    fig.savefig(
        out_dir / "stage_mutation_rates.png",
        dpi=160,
        bbox_inches="tight",
        facecolor=bg_color,
    )
    plt.close(fig)
    print(f"\n결과 저장 위치: {out_dir.resolve()}")


def main():
    test_compare()
    genes = validate_genes(TARGET_GENES)
    stages, samples, sequenced_ids, mutations = get_inputs(genes)
    rows, audit = compare(stages, samples, sequenced_ids, mutations)
    write_outputs(rows, audit)


if __name__ == "__main__":
    main()