import csv
import os
import tempfile
import unittest
from collections import Counter
from typing import Dict, List, Any
import matplotlib.pyplot as plt
from Bio.Seq import Seq
from Bio.Data import CodonTable

# 생물학적 해석 범위 및 한계 명시
ANALYSIS_DISCLAIMER = (
    "[해석 범위 및 한계 안내]\n"
    "본 분석 결과는 지정된 유전암호 테이블(Codon Table) 기반의 코돈 번역 및 단일 염기 변이 유형 분류 결과이다.\n"
    "입력 기준: DNA(A, T, G, C) 및 RNA(U) 염기를 모두 허용하며, 분석 일관성을 위해 내부적으로 DNA(U -> T) 기준으로 표준화하여 처리한다.\n"
    "실제 생체 내(in vivo) 전사·번역 조절, mRNA 안정성, 단백질의 3차원 구조 및 기능 변화, "
    "나아가 개체 수준의 표현형 변화까지 직접적으로 증명하거나 보장하지 않는다."
)


class CodonValidationError(ValueError):
    """코돈 입력값이 유효하지 않을 때 발생하는 사용자 정의 예외"""
    pass


def validate_codon(codon: Any) -> str:
    """
    입력된 코돈의 타입, 길이, 염기 구성을 엄격하게 검증하고 DNA 표준 염기서열(대문자)로 반환한다.
    """
    if not isinstance(codon, str):
        raise CodonValidationError(
            f"입력 오류: 문자열(str) 타입이어야 한다. (입력된 타입: {type(codon).__name__})"
        )

    cleaned_codon = codon.strip().upper()

    if len(cleaned_codon) != 3:
        raise CodonValidationError(
            f"길이 오류: 코돈은 정확히 3개의 염기로 구성되어야 한다. "
            f"(입력값: '{codon}', 길이: {len(cleaned_codon)})"
        )

    valid_bases = {"A", "T", "G", "C", "U"}
    invalid_chars = [ch for ch in cleaned_codon if ch not in valid_bases]
    if invalid_chars:
        raise CodonValidationError(
            f"염기 서열 오류: 허용되지 않은 문자({', '.join(sorted(set(invalid_chars)))})가 포함되어 있다. "
            f"(허용 염기: A, T, G, C, U / 입력값: '{codon}')"
        )

    # RNA 염기(U) 입력 시 DNA 기준(T)으로 통일
    return cleaned_codon.replace("U", "T")


def generate_mutations(wt_codon: str) -> List[Dict[str, Any]]:
    """
    검증된 원본 코돈의 1, 2, 3번째 위치에 대해 단일 염기 치환 모든 경우의 수(9가지)를 생성한다.
    """
    bases = ["A", "T", "G", "C"]
    mutations = []

    for pos_idx in range(3):
        ref_base = wt_codon[pos_idx]
        for alt_base in bases:
            if alt_base == ref_base:
                continue

            mut_codon_list = list(wt_codon)
            mut_codon_list[pos_idx] = alt_base
            mut_codon = "".join(mut_codon_list)

            mutations.append({
                "Position": pos_idx + 1,
                "Ref_Base": ref_base,
                "Alt_Base": alt_base,
                "WT_Codon": wt_codon,
                "Mut_Codon": mut_codon,
            })

    return mutations


def translate_codon(codon: str, table: int = 1) -> str:
    """
    Biopython의 Seq 객체를 사용하여 단일 코돈을 아미노산(1글자 표기)으로 번역한다.
    to_stop=False를 명시하여 종결 코돈도 '*' 기호로 정확히 반환받는다.
    """
    try:
        seq_obj = Seq(codon)
        return str(seq_obj.translate(table=table, to_stop=False))
    except CodonTable.TranslationError as e:
        raise ValueError(f"Biopython 번역 오류 (코돈: {codon}, 테이블: {table}): {e}")


def classify_mutation(wt_aa: str, mut_aa: str) -> str:
    """
    원본 아미노산과 변이 후 아미노산을 비교하여 돌연변이 유형을 판별한다.
    """
    if wt_aa == "*":
        if mut_aa == "*":
            return "Stop-retained"
        return "Read-through"
    if mut_aa == "*":
        return "Nonsense"
    if wt_aa == mut_aa:
        return "Silent"
    return "Missense"


def analyze_codon(raw_codon: str, table: int = 1) -> List[Dict[str, Any]]:
    """
    코돈 검증, 변이 생성, 번역 및 유형 판별을 통합 수행하여 딕셔너리 리스트로 반환한다.
    """
    wt_codon = validate_codon(raw_codon)
    wt_aa = translate_codon(wt_codon, table=table)
    mutations = generate_mutations(wt_codon)

    results = []
    for mut in mutations:
        mut_aa = translate_codon(mut["Mut_Codon"], table=table)
        mut_type = classify_mutation(wt_aa, mut_aa)

        results.append({
            "Table": table,
            "Position": mut["Position"],
            "Ref_Base": mut["Ref_Base"],
            "Alt_Base": mut["Alt_Base"],
            "WT_Codon": mut["WT_Codon"],
            "Mut_Codon": mut["Mut_Codon"],
            "WT_AA": wt_aa,
            "Mut_AA": mut_aa,
            "Mutation_Type": mut_type,
        })

    return results


def export_to_csv(results: List[Dict[str, Any]], output_path: str) -> None:
    """
    파이썬 내장 csv 모듈을 사용하여 분석 결과와 해석 범위 안내 주석을 CSV 파일로 저장한다.
    """
    if not results:
        return

    fieldnames = list(results[0].keys())
    with open(output_path, mode="w", encoding="utf-8-sig", newline="") as f:
        for line in ANALYSIS_DISCLAIMER.splitlines():
            f.write(f"# {line}\n")

        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)


def visualize_results(results: List[Dict[str, Any]], wt_codon: str, wt_aa: str, table: int, output_path: str) -> None:
    """
    돌연변이 유형별 빈도 및 코돈 위치별(1, 2, 3번 자리) 변이 영향도를 Matplotlib으로 시각화하여 저장한다.
    """
    plt.rcParams["axes.unicode_minus"] = False

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    fig.suptitle(
        f"Single Nucleotide Mutation Analysis for Codon '{wt_codon}' (WT AA: {wt_aa}, Table: {table})",
        fontsize=14,
        fontweight="bold",
    )

    all_types = ["Silent", "Missense", "Nonsense", "Stop-retained", "Read-through"]
    color_map = {
        "Silent": "#4CAF50",
        "Missense": "#2196F3",
        "Nonsense": "#F44336",
        "Stop-retained": "#9E9E9E",
        "Read-through": "#FF9800",
    }

    # Counter를 활용한 빈도 집계
    type_counter = Counter(row["Mutation_Type"] for row in results)
    present_types = [t for t in all_types if type_counter[t] > 0]
    counts = [type_counter[t] for t in present_types]

    # --- 차트 1: 전체 돌연변이 유형별 빈도 ---
    bars = axes[0].bar(
        present_types,
        counts,
        color=[color_map[t] for t in present_types],
        edgecolor="black",
        alpha=0.85,
    )
    axes[0].set_title("1. Overall Mutation Type Distribution (Total = 9)", fontsize=11, fontweight="bold")
    axes[0].set_xlabel("Mutation Type", fontsize=10)
    axes[0].set_ylabel("Count", fontsize=10)
    axes[0].set_ylim(0, max(counts) + 1.5)
    axes[0].grid(axis="y", linestyle="--", alpha=0.5)

    for bar in bars:
        height = bar.get_height()
        axes[0].text(
            bar.get_x() + bar.get_width() / 2.0,
            height + 0.15,
            f"{int(height)}",
            ha="center",
            va="bottom",
            fontweight="bold",
        )

    # --- 차트 2: 코돈 위치별(1, 2, 3번째 염기) 돌연변이 유형 누적 막대 그래프 ---
    bottom_vals = [0, 0, 0]
    positions = ["Pos 1\n(1st Base)", "Pos 2\n(2nd Base)", "Pos 3\n(3rd / Wobble)"]

    for m_type in present_types:
        vals = [
            sum(1 for r in results if r["Position"] == pos and r["Mutation_Type"] == m_type)
            for pos in [1, 2, 3]
        ]
        axes[1].bar(
            positions,
            vals,
            bottom=bottom_vals,
            label=m_type,
            color=color_map[m_type],
            edgecolor="black",
            alpha=0.85,
        )
        for idx, val in enumerate(vals):
            if val > 0:
                axes[1].text(
                    idx,
                    bottom_vals[idx] + val / 2.0,
                    str(int(val)),
                    ha="center",
                    va="center",
                    color="white",
                    fontweight="bold",
                )
        bottom_vals = [b + v for b, v in zip(bottom_vals, vals)]

    axes[1].set_title("2. Mutation Impact by Codon Position", fontsize=11, fontweight="bold")
    axes[1].set_xlabel("Nucleotide Position in Codon", fontsize=10)
    axes[1].set_ylabel("Count (3 possible substitutions per position)", fontsize=10)
    axes[1].set_ylim(0, 4.2)
    axes[1].legend(title="Mutation Type", loc="upper right")
    axes[1].grid(axis="y", linestyle="--", alpha=0.5)

    disclaimer_short = (
        f"Note: Based on NCBI Codon Table {table} translation only. Does not directly prove in vivo transcriptional/translational regulation, "
        "protein structure/function, or organism-level phenotypic changes."
    )
    plt.figtext(0.5, 0.01, disclaimer_short, ha="center", fontsize=8.5, style="italic", color="#555555")

    plt.tight_layout(rect=[0, 0.04, 1, 0.94])
    plt.savefig(output_path, dpi=300)
    plt.close(fig)


def print_results_table(results: List[Dict[str, Any]]) -> None:
    """표준 라이브러리만으로 콘솔에 깔끔한 표 형태로 결과를 출력한다."""
    headers = ["Pos", "Ref", "Alt", "WT_Codon", "Mut_Codon", "WT_AA", "Mut_AA", "Mutation_Type"]
    row_format = "{:<4} {:<4} {:<4} {:<9} {:<10} {:<6} {:<7} {:<15}"
    print(row_format.format(*headers))
    print("-" * 68)
    for r in results:
        print(row_format.format(
            r["Position"], r["Ref_Base"], r["Alt_Base"],
            r["WT_Codon"], r["Mut_Codon"], r["WT_AA"], r["Mut_AA"], r["Mutation_Type"]
        ))


# ==============================================================================
# 단위 테스트 (정상, 경계, 오류, 파일 입출력 케이스 검증)
class TestCodonMutationAnalyzer(unittest.TestCase):
    def test_normal_cases(self):
        """정상 케이스: 표준 DNA 코돈(ATG, GCT) 분석 검증"""
        res_atg = analyze_codon("ATG")
        self.assertEqual(len(res_atg), 9)
        self.assertTrue(all(r["WT_AA"] == "M" for r in res_atg))
        self.assertTrue(all(r["Mutation_Type"] == "Missense" for r in res_atg))

        res_gct = analyze_codon("GCT")
        pos3_types = [r["Mutation_Type"] for r in res_gct if r["Position"] == 3]
        self.assertEqual(pos3_types, ["Silent", "Silent", "Silent"])

    def test_boundary_cases(self):
        """경계 케이스: 소문자/공백/RNA(U) 입력 및 종결 코돈(TAA) 판별 검증"""
        self.assertEqual(validate_codon("  aug \n"), "ATG")

        res_stop = analyze_codon("TAA")
        self.assertTrue(all(r["WT_AA"] == "*" for r in res_stop))
        type_counts = Counter(r["Mutation_Type"] for r in res_stop)
        self.assertEqual(type_counts["Stop-retained"], 2)
        self.assertEqual(type_counts["Read-through"], 7)

    def test_error_cases(self):
        """오류 케이스: 잘못된 길이, 비허용 문자, 비문자열 타입 입력 시 예외 발생 검증"""
        for invalid_len_input in ["", "A", "AT", "ATGC", "   "]:
            with self.subTest(input=invalid_len_input):
                with self.assertRaises(CodonValidationError):
                    validate_codon(invalid_len_input)

        for invalid_char_input in ["ATN", "123", "A-G", "XYZ", "AT*"]:
            with self.subTest(input=invalid_char_input):
                with self.assertRaises(CodonValidationError):
                    validate_codon(invalid_char_input)

        for invalid_type_input in [None, 123, ["A", "T", "G"]]:
            with self.subTest(input=invalid_type_input):
                with self.assertRaises(CodonValidationError):
                    validate_codon(invalid_type_input)

    def test_file_export_and_visualization(self):
        """파일 입출력 검증: 임시 디렉토리에 CSV 및 PNG 그래프가 정상 생성되는지 확인"""
        results = analyze_codon("GCT", table=1)
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = os.path.join(tmpdir, "test_GCT.csv")
            png_path = os.path.join(tmpdir, "test_GCT.png")

            export_to_csv(results, csv_path)
            visualize_results(results, "GCT", "A", 1, png_path)

            self.assertTrue(os.path.exists(csv_path))
            self.assertGreater(os.path.getsize(csv_path), 0)
            self.assertTrue(os.path.exists(png_path))
            self.assertGreater(os.path.getsize(png_path), 0)


# ==============================================================================
# 메인 실행부
def main():
    print("=" * 70)
    print("코돈 단일 염기 변이(Point Mutation) 분석 및 시각화 프로그램 (v1.2)")
    print("=" * 70)
    print(ANALYSIS_DISCLAIMER)
    print("-" * 70)

    while True:
        user_input = input(
            "\n3자리 코돈 입력 (예: GCT 또는 AGA,2 / 종료: Q / 단위 테스트: TEST): "
        ).strip()

        if user_input.upper() == "Q":
            print("프로그램을 종료합니다.")
            break

        if user_input.upper() == "TEST":
            print("\n[단위 테스트 실행 중...]")
            suite = unittest.TestLoader().loadTestsFromTestCase(TestCodonMutationAnalyzer)
            unittest.TextTestRunner(verbosity=2).run(suite)
            continue

        try:
            parts = [p.strip() for p in user_input.split(",")]
            raw_codon = parts[0]
            table_id = 1

            if len(parts) >= 2 and parts[1] != "":
                table_id = int(parts[1])
                if table_id <= 0:
                    raise ValueError("유전암호 테이블 번호는 1 이상의 정수여야 합니다.")

            wt_codon = validate_codon(raw_codon)
            results = analyze_codon(wt_codon, table=table_id)
            wt_aa = results[0]["WT_AA"]

            print(f"\n[분석 완료] 기준 코돈: {wt_codon} (번역 아미노산: {wt_aa}, 유전암호 테이블: {table_id})")
            print("-" * 68)
            print_results_table(results)
            print("-" * 68)

            csv_filename = f"codon_analysis_{wt_codon}_table{table_id}.csv"
            png_filename = f"codon_plot_{wt_codon}_table{table_id}.png"

            export_to_csv(results, csv_filename)
            visualize_results(results, wt_codon, wt_aa, table_id, png_filename)

            print(f"-> CSV 데이터 저장 완료: {os.path.abspath(csv_filename)}")
            print(f"-> 시각화 그래프 저장 완료: {os.path.abspath(png_filename)}")

        except ValueError as e:
            print(f"\n[입력 검증 실패] {e}")
        except Exception as e:
            print(f"\n[예상치 못한 오류 발생] {e}")


if __name__ == "__main__":
    main()