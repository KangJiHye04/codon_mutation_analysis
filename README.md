# codon_mutation_analysis

코돈 내 단일 염기 치환 위치(1·2·3번째 염기) 및 NCBI 유전암호 테이블 차이에 따른 아미노산 변이 양상과 실제 유전자 CDS 코돈 사용 빈도(‰)를 분석하는 파이썬 프로젝트입니다.

## 분석 대상 및 기준
- 단일 코돈·암호표 비교 (`codon_mutation_analyzer_2.py`): `GCT`, `TTT`, `CTG`, `AGA` 등 3자리 코돈과 테이블 번호 입력 시 9가지 단일 염기 치환 변이(`Silent`, `Missense`, `Nonsense`, `Stop-retained`, `Read-through`) 분류 및 시각화
- 8개 대표 생물군 비교 및 NCBI CDS 빈도 (`multi_species_codon_analyzer.py`):
  - Table 1 (표준 핵 유전체): *Homo sapiens* (`TP53`, `NM_000546.6`), *Arabidopsis thaliana* (`ACT2`, `NM_112764.4`)
  - Table 2 / 5 (미토콘드리아): *Mus musculus* mtDNA (`mt-Co1`, `NC_005089.1`), *Drosophila melanogaster* mtDNA (`COI`, `NC_024511.2`)
  - Table 4 / 11 (원핵생물): *Mycoplasma genitalium* (`tuf`, `X66006.1`), *Escherichia coli* (`lacZ`, `V00296.1`)
  - Table 6 / 12 (종결·아미노산 재할당): *Tetrahymena thermophila* (`BTU1`, `XM_001023071.2`), *Candida albicans* (`ACT1`, `XM_717232.1`)
  - 주요 비교 코돈: `TGA`, `CTG`, `AGA`

## 실행 환경 및 입력 조건
- 환경: Python 3, `biopython`, `matplotlib`, `numpy`, Linux (`cnubio`)
- 조건: 5'→3' 방향 3자리 염기서열 입력(대소문자·공백 허용, RNA `U` → DNA `T` 표준화, 지정 유전암호 테이블 기준 번역)

## 실행 방법
- 단위 테스트: `python multi_species_codon_analyzer.py test`
- 8종 비교 및 NCBI 코돈 빈도 산출: `python multi_species_codon_analyzer.py`
- 단일 코돈 대화형 분석: `python codon_mutation_analyzer_2.py` (`GCT` 또는 `CTG,12` 입력, 테스트 `TEST`, 종료 `Q`)

## 주요 결과물 및 테스트
- 단위 테스트 통과: `TestCodonMutationAnalyzer` 및 `TestMultiSpeciesCodonAnalyzer` 정상 통과
- 생성 파일: `species_comparison_AGA.csv`, `species_comparison_CTG.csv`, `species_comparison_TGA.csv`, `species_plot_*.png`, `ncbi_gene_codon_usage.csv`, `codon_analysis_*.csv`, `codon_plot_*.png`

## 한계
- 지정된 유전암호 테이블과 염기서열 기반의 *in silico* 번역 및 빈도 계산 결과이며, 실제 생체 내(*in vivo*) 전사·번역 조절, 단백질 구조·기능 및 개체 수준 표현형 변화까지 직접 증명하지 않습니다.
