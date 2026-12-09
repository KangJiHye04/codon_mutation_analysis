import csv
import sys
import unittest
from collections import Counter
from typing import Any, Dict, List

import matplotlib.pyplot as plt
import numpy as np
from Bio import Entrez, SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

# NCBI Entrez API 사용을 위한 이메일 설정 (본인 이메일로 변경 권장)
Entrez.email = "rachelkang04@gmail.com"

# 8개 대표 생물군 (기존 5종 + 척추동물 mtDNA, 섬모충류, 식물 모델 생물 확장)
REPRESENTATIVE_SPECIES = [
    {
        "group": "Vertebrate (Nuclear)",
        "species": "Homo sapiens (Human)",
        "table": 1,
        "gene_symbol": "TP53",
        "accession": "NM_000546.6",
    },
    {
        "group": "Vertebrate (Mitochondrial)",
        "species": "Mus musculus (Mouse mtDNA)",
        "table": 2,
        "gene_symbol": "mt-Co1 (mtDNA)",
        "accession": "NC_005089.1",
    },
    {
        "group": "Prokaryote (Mycoplasma)",
        "species": "Mycoplasma genitalium",
        "table": 4,
        "gene_symbol": "tuf (EF-Tu)",
        "accession": "X66006.1",
    },
    {
        "group": "Invertebrate (Mitochondrial)",
        "species": "Drosophila melanogaster (Fruit fly mtDNA)",
        "table": 5,
        "gene_symbol": "COI (mtDNA)",
        "accession": "NC_024511.2",
    },
    {
        "group": "Ciliate (Non-standard Stop)",
        "species": "Tetrahymena thermophila",
        "table": 6,
        "gene_symbol": "BTU1",
        "accession": "XM_001023071.2",
    },
    {
        "group": "Prokaryote (Standard Bacteria)",
        "species": "Escherichia coli (E. coli)",
        "table": 11,
        "gene_symbol": "lacZ",
        "accession": "V00296.1",
    },
    {
        "group": "Eukaryotic Microbe (Alt Yeast)",
        "species": "Candida albicans (Yeast)",
        "table": 12,
        "gene_symbol": "ACT1",
        "accession": "XM_717232.1",
    },
    {
        "group": "Plant (Nuclear)",
        "species": "Arabidopsis thaliana",
        "table": 1,
        "gene_symbol": "ACT2",
        "accession": "NM_112764.4",
    },
]


def normalize_codon(raw_codon: str) -> str:
    """입력 코돈을 대문자 DNA(U -> T) 3자리 문자열로 검증·정규화합니다."""
    if not isinstance(raw_codon, str):
        raise ValueError("코돈은 문자열(str)이어야 합니다.")
    codon = raw_codon.strip().upper().replace("U", "T")
    if len(codon) != 3 or any(base not in {"A", "T", "G", "C"} for base in codon):
        raise ValueError(f"유효하지 않은 3자리 코돈입니다: '{raw_codon}'")
    return codon


def classify_mutation(wt_aa: str, mut_aa: str) -> str:
    """기준 아미노산과 변이 후 아미노산을 비교해 변이 유형을 분류합니다."""
    if wt_aa == "*":
        return "Stop-retained" if mut_aa == "*" else "Read-through"
    if mut_aa == "*":
        return "Nonsense"
    if wt_aa == mut_aa:
        return "Silent"
    return "Missense"


def analyze_single_codon_for_species(raw_codon: str, table: int = 1) -> Dict[str, Any]:
    """
    단일 코돈과 지정 유전암호 테이블에 대해 9가지 단일 염기 치환 변이 분포를 요약합니다.
    (단일 코돈 확인 및 다중 생물종 비교의 공통 핵심 함수)
    """
    wt_codon = normalize_codon(raw_codon)
    try:
        wt_aa = str(Seq(wt_codon).translate(table=table, to_stop=False))
    except CodonTable.TranslationError as e:
        raise ValueError(f"번역 오류 (코돈: {wt_codon}, 테이블: {table}): {e}")

    bases = ["A", "T", "G", "C"]
    counts = Counter()

    for pos in range(3):
        ref = wt_codon[pos]
        for alt in bases:
            if alt == ref:
                continue
            mut_list = list(wt_codon)
            mut_list[pos] = alt
            mut_codon = "".join(mut_list)
            mut_aa = str(Seq(mut_codon).translate(table=table, to_stop=False))
            counts[classify_mutation(wt_aa, mut_aa)] += 1

    return {
        "WT_Codon": wt_codon,
        "Table": table,
        "WT_AA": wt_aa,
        "Silent": counts["Silent"],
        "Missense": counts["Missense"],
        "Nonsense": counts["Nonsense"],
        "Stop-retained": counts["Stop-retained"],
        "Read-through": counts["Read-through"],
    }


def compare_codon_across_species(target_codon: str) -> List[Dict[str, Any]]:
    """확장된 8개 대표 생물군에 대해 특정 코돈의 변이 양상을 비교하고 CSV/PNG로 저장합니다."""
    rows = []
    for sp in REPRESENTATIVE_SPECIES:
        res = analyze_single_codon_for_species(target_codon, sp["table"])
        rows.append({
            "Taxonomic_Group": sp["group"],
            "Species": sp["species"],
            "Codon_Table": sp["table"],
            "WT_Codon": res["WT_Codon"],
            "WT_AA": res["WT_AA"],
            "Silent": res["Silent"],
            "Missense": res["Missense"],
            "Nonsense": res["Nonsense"],
            "Stop-retained": res["Stop-retained"],
            "Read-through": res["Read-through"],
        })

    csv_path = f"species_comparison_{target_codon}.csv"
    with open(csv_path, mode="w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n[생물종 비교 완료] 코돈 '{target_codon}' -> {csv_path} 저장됨")
    for r in rows:
        print(
            f" - {r['Species']} (Table {r['Codon_Table']}): WT AA='{r['WT_AA']}' | "
            f"Silent={r['Silent']}, Missense={r['Missense']}, Nonsense={r['Nonsense']}, "
            f"Stop-retained={r['Stop-retained']}, Read-through={r['Read-through']}"
        )

    plot_species_comparison(rows, target_codon, f"species_plot_{target_codon}.png")
    return rows


def plot_species_comparison(rows: List[Dict[str, Any]], target_codon: str, output_path: str) -> None:
    """생물종별 변이 유형 분포를 누적 막대 그래프로 저장합니다."""
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(12.5, 5.8))

    labels = [
        f"{r['Species'].split('(')[0].strip()}\n(T{r['Codon_Table']}, AA:{r['WT_AA']})"
        for r in rows
    ]
    mut_types = ["Silent", "Missense", "Nonsense", "Stop-retained", "Read-through"]
    colors = {
        "Silent": "#4CAF50",
        "Missense": "#2196F3",
        "Nonsense": "#F44336",
        "Stop-retained": "#9E9E9E",
        "Read-through": "#FF9800",
    }

    x = np.arange(len(labels))
    bottom = np.zeros(len(labels))

    for m_type in mut_types:
        vals = np.array([r[m_type] for r in rows])
        if np.sum(vals) == 0:
            continue
        ax.bar(
            x,
            vals,
            width=0.52,
            bottom=bottom,
            label=m_type,
            color=colors[m_type],
            edgecolor="black",
            alpha=0.88,
        )
        for i, v in enumerate(vals):
            if v > 0:
                ax.text(
                    x[i],
                    bottom[i] + v / 2.0,
                    str(int(v)),
                    ha="center",
                    va="center",
                    color="white",
                    fontweight="bold",
                    fontsize=9,
                )
        bottom += vals

    ax.set_title(f"Mutation Impact of Codon '{target_codon}' Across 8 Representative Taxa", fontsize=13, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=18, ha="right", fontsize=9)
    ax.set_ylabel("Number of Single-Nucleotide Substitutions (Total = 9)", fontsize=10)
    ax.set_ylim(0, 10.5)
    ax.legend(title="Mutation Type", loc="upper right")
    ax.grid(axis="y", linestyle="--", alpha=0.5)

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)
    print(f" -> 비교 그래프 저장 완료: {output_path}")


def fetch_ncbi_cds_and_codon_usage() -> None:
    """NCBI Entrez에서 대표 유전자 CDS 서열을 조회해 코돈 사용 빈도(‰)를 CSV로 저장합니다."""
    target_codons = ["TGA", "CTG", "AGA", "GCT", "TTT"]
    usage_rows = []

    print("\n[NCBI 실제 유전자 서열(CDS) 조회 및 코돈 사용 빈도 계산 중...]")
    for sp in REPRESENTATIVE_SPECIES:
        acc = sp["accession"]
        gene = sp["gene_symbol"]
        try:
            handle = Entrez.efetch(db="nucleotide", id=acc, rettype="gb", retmode="text")
            record = SeqIO.read(handle, "genbank")
            handle.close()

            cds_seq = ""
            for feature in record.features:
                if feature.type == "CDS":
                    cds_seq = str(feature.extract(record.seq)).upper().replace("U", "T")
                    break

            if not cds_seq:
                cds_seq = str(record.seq).upper().replace("U", "T")

            codons = [cds_seq[i:i + 3] for i in range(0, len(cds_seq) - 2, 3) if len(cds_seq[i:i + 3]) == 3]
            total_codons = len(codons)
            counts = Counter(codons)

            row = {
                "Species": sp["species"],
                "Gene": gene,
                "Accession": acc,
                "Codon_Table": sp["table"],
                "Total_Codons": total_codons,
            }
            for c in target_codons:
                freq_per_1000 = round((counts[c] / total_codons) * 1000, 2) if total_codons > 0 else 0.0
                row[f"{c}_Count"] = counts[c]
                row[f"{c}_Per1000"] = freq_per_1000

            usage_rows.append(row)
            print(f" - {sp['species']} ({gene}, {acc}): 총 {total_codons}개 코돈 분석 완료")

        except Exception as e:
            print(f" - [경고] {sp['species']} ({acc}) NCBI 조회 실패 (네트워크 확인 필요): {e}")

    if usage_rows:
        out_csv = "ncbi_gene_codon_usage.csv"
        with open(out_csv, mode="w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(usage_rows[0].keys()))
            writer.writeheader()
            writer.writerows(usage_rows)
        print(f"-> NCBI 실제 유전자 코돈 빈도표 저장 완료: {out_csv}")


# ==============================================================================
# 간단한 단위 테스트 (단일 코돈 요약 및 비표준 암호표 판별 검증)
class TestMultiSpeciesCodonAnalyzer(unittest.TestCase):
    def test_normalization_and_validation(self):
        self.assertEqual(normalize_codon("  cug "), "CTG")
        with self.assertRaises(ValueError):
            normalize_codon("ATN")

    def test_single_codon_tables(self):
        res_t1 = analyze_single_codon_for_species("CTG", table=1)
        self.assertEqual((res_t1["WT_AA"], res_t1["Silent"], res_t1["Missense"]), ("L", 4, 5))

        res_t12 = analyze_single_codon_for_species("CTG", table=12)
        self.assertEqual((res_t12["WT_AA"], res_t12["Silent"], res_t12["Missense"]), ("S", 0, 9))

    def test_stop_reassignment(self):
        res_aga_t2 = analyze_single_codon_for_species("AGA", table=2)
        self.assertEqual((res_aga_t2["WT_AA"], res_aga_t2["Stop-retained"], res_aga_t2["Read-through"]), ("*", 1, 8))

        res_taa_t6 = analyze_single_codon_for_species("TAA", table=6)
        self.assertEqual(res_taa_t6["WT_AA"], "Q")


def run_tests() -> None:
    print("\n[다중 생물종 코돈 분석기 단위 테스트 실행]")
    suite = unittest.TestLoader().loadTestsFromTestCase(TestMultiSpeciesCodonAnalyzer)
    unittest.TextTestRunner(verbosity=2).run(suite)


def main():
    # 실행 인자에 test가 있으면 단위 테스트만 빠르게 실행 (python multi_species_codon_analyzer.py test)
    if len(sys.argv) > 1 and sys.argv[1].lower() == "test":
        run_tests()
        return

    print("=" * 70)
    print("다중 생물군(8종) 유전암호 테이블 및 실제 유전자 코돈 사용 빈도 분석기")
    print("=" * 70)

    # 1. 대표 코돈 3종에 대한 8개 생물군 비교 CSV 및 그래프 생성
    for codon in ["TGA", "CTG", "AGA"]:
        compare_codon_across_species(codon)

    # 2. NCBI 실제 유전자(CDS) 서열을 조회해 코돈 사용 빈도 계산
    fetch_ncbi_cds_and_codon_usage()
    print("\n모든 분석이 완료되었습니다!")


if __name__ == "__main__":
    main()