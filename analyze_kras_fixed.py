"""KRAS 아미노산 치환이 기록된 종양 표본을 단백질 위치별로 집계합니다."""
import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'
SUBSTITUTION = re.compile(rf'(?:p\.)?([{AMINO_ACIDS}])([1-9][0-9]*)([{AMINO_ACIDS}])')
REQUIRED = {'Hugo_Symbol', 'Tumor_Sample_Barcode', 'HGVSp_Short'}


def protein_position(label):
    """G12D 또는 p.G12D → 12. 단일 아미노산 치환이 아니면 None."""
    match = SUBSTITUTION.fullmatch(label.strip())
    if match and match[1] != match[3]:
        return int(match[2])
    return None


def collect_samples(input_path):
    # 위치 번호를 키로, 그 위치에서 관찰된 표본 ID의 집합(set)을 값으로 저장합니다.
    samples = defaultdict(set)
    audit = Counter()
    delimiter = ',' if input_path.suffix.lower() == '.csv' else '\t'
    with input_path.open(encoding='utf-8-sig', newline='') as source:
        # 원본이 커도 한 줄씩 읽으므로 파일 전체를 메모리에 올리지 않습니다.
        reader = csv.DictReader(
            (line for line in source if line.strip() and not line.lstrip().startswith('#')),
            delimiter=delimiter,
        )
        headers = reader.fieldnames or []
        if headers and headers[0].startswith('version https://git-lfs.github.com/spec/'):
            raise ValueError('원본 대신 Git LFS 안내 파일을 받았습니다. 연구 자료 또는 실제 raw 파일을 내려받으세요.')
        missing = REQUIRED - set(headers)
        if missing:
            raise ValueError('필수 열이 없습니다: ' + ', '.join(sorted(missing)))
        for row in reader:
            audit['input_rows'] += 1
            if (row['Hugo_Symbol'] or '').strip() != 'KRAS':
                audit['other_gene_rows'] += 1
                continue
            audit['kras_rows'] += 1
            sample = (row['Tumor_Sample_Barcode'] or '').strip()
            position = protein_position(row['HGVSp_Short'] or '')
            if not sample:
                audit['missing_sample_rows'] += 1
            elif position is None:
                audit['excluded_change_rows'] += 1
            elif sample in samples[position]:
                audit['duplicate_position_sample_rows'] += 1
            else:
                samples[position].add(sample)
    return dict(samples), audit


def write_counts(samples, path):
    with path.open('w', encoding='utf-8', newline='') as output:
        writer = csv.writer(output)
        writer.writerow(['position', 'sample_count'])
        for position in sorted(samples):
            writer.writerow([position, len(samples[position])])


def plot_counts(csv_path, png_path):
    # 집계 결과 CSV를 다시 읽어, 표와 그래프의 입력을 동일하게 유지합니다.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    with csv_path.open(encoding='utf-8', newline='') as source:
        rows = [(int(r['position']), int(r['sample_count'])) for r in csv.DictReader(source)]
    positions, counts = zip(*rows)
    surface, ink, secondary = '#FDFDFF', '#1E2433', '#505A74'
    fig, ax = plt.subplots(figsize=(9.4, 4.8), facecolor=surface, layout='constrained')
    ax.set_facecolor(surface)
    # 관찰된 위치를 범주로 표시해 가까운 위치의 눈금도 겹치지 않게 합니다.
    x = range(len(positions))
    bars = ax.bar(x, counts, width=0.65, color='#1751D0')
    ax.set_title('KRAS substitutions by protein position', loc='left', color=ink, fontweight='bold', pad=14)
    ax.set_xlabel('Amino acid position', color=secondary)
    ax.set_ylabel('Tumor samples (count)', color=secondary)
    ax.set_ylim(0, max(counts) * 1.18)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#E2E6F0', linewidth=0.7)
    ax.tick_params(colors=secondary)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#CDD3E0')
    ax.set_xticks(x)
    ax.set_xticklabels(positions, rotation=45 if len(positions) > 16 else 0,
                       ha='right' if len(positions) > 16 else 'center')
    for bar, count in zip(bars, counts):
        if len(rows) <= 12 or count == max(counts):
            ax.annotate(str(count), (bar.get_x() + bar.get_width() / 2, count),
                        xytext=(0, 3), textcoords='offset points', ha='center', color=ink, fontsize=9)
    fig.savefig(png_path, dpi=160, bbox_inches='tight', facecolor=surface)
    plt.close(fig)


def write_summary(input_name, samples, audit, path):
    unique_samples = set().union(*samples.values())
    at_12_or_13 = samples.get(12, set()) | samples.get(13, set())
    peak = max(map(len, samples.values()))
    top = ', '.join(str(pos) for pos in sorted(samples) if len(samples[pos]) == peak)
    lines = [
        f'입력 파일: {input_name}',
        f'전체 데이터 행: {audit["input_rows"]:,}',
        f'KRAS 데이터 행: {audit["kras_rows"]:,}',
        f'제외: 표본 ID 없음 {audit["missing_sample_rows"]:,}행 / 치환 표기 아님·빈칸 {audit["excluded_change_rows"]:,}행',
        f'중복 제거: 같은 (위치, 표본 ID) {audit["duplicate_position_sample_rows"]:,}행',
        f'집계된 단백질 위치: {len(samples):,}곳',
        f'가장 많이 기록된 위치: {top}번 (각 {peak:,}개 표본)',
        f'12번: {len(samples.get(12, set())):,}개 / 13번: {len(samples.get(13, set())):,}개',
        f'12번 또는 13번이 기록된 표본: {len(at_12_or_13):,}/{len(unique_samples):,}개 ({len(at_12_or_13) / len(unique_samples):.1%})',
        '비율의 분모: 집계 대상 KRAS 아미노산 치환이 하나 이상 기록된 고유 표본 수.',
        '위치별 표본 수를 모두 더한 값은 고유 표본 수와 다를 수 있습니다.',
        '전체 대장암 환자의 비율이나 인과관계를 뜻하지 않습니다.',
    ]
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('\n'.join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='연습 CSV 또는 cBioPortal 변이 TSV(.txt)')
    parser.add_argument('--out', type=Path, required=True, help='결과를 저장할 폴더')
    args = parser.parse_args()
    try:
        samples, audit = collect_samples(args.input)
        if not samples:
            raise ValueError('집계 가능한 KRAS 치환 기록이 없습니다. 파일과 단백질 변화 열을 확인하세요.')
        args.out.mkdir(parents=True, exist_ok=True)
        csv_path = args.out / 'kras_counts.csv'
        write_counts(samples, csv_path)
        plot_counts(csv_path, args.out / 'kras_positions.png')
        write_summary(args.input.name, samples, audit, args.out / 'kras_summary.txt')
    except ModuleNotFoundError as exc:
        if exc.name != 'matplotlib':
            raise
        parser.exit(1, '오류: 먼저 python -m pip install -r requirements.txt 를 실행하세요.\n')
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f'오류: {exc}\n')
    print(f'\n결과 폴더: {args.out.resolve()}')


if __name__ == '__main__':
    main()
