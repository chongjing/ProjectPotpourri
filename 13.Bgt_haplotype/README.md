# Protein haplotypes in wheat powdery mildew

This workflow describes how we compared protein haplotypes at three loci using public whole-genome resequencing data from **124 wheat powdery mildew isolates**. We treated each isolate as one observation and analysed each gene separately.

[Reference genome](#reference-genome) · [Isolate metadata](#isolate-metadata) · [Build the run list](#reproduce-the-isolate-panel) · [Read QC](#retrieve-and-trim-paired-reads) · [Analysis stages](#from-alignments-to-the-protein-table) · [Calculate frequencies](#recalculate-frequencies-from-a-protein-table) · [File formatting](#file-formatting) · [Software and versions](#software-and-versions) · [References](#references) · [BibTeX](references.bib)

## Data sources

| Source | Accession | Contribution |
| --- | --- | --- |
| NCBI BioProject [1] | [PRJNA625429](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA625429) | 104 isolates |
| Sequence Read Archive study [2] | [SRP062198](https://www.ncbi.nlm.nih.gov/sra/?term=SRP062198) | 20 isolates |
| Reference genome [5] | [GCA_900519115.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900519115.1/) | *Blumeria graminis* f. sp. *tritici* isolate 96224, assembly Bgt v3.16 |

### Reference genome

Use *Blumeria graminis* f. sp. *tritici* isolate 96224, assembly **Bgt v3.16** (GenBank **GCA_900519115.1**). The project selected chromosome records `LR026991.1` and `LR026994.1` for its analysis reference, `GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta`. Use this two-chromosome FASTA consistently for read mapping, variant calling, base-quality recalibration and consensus generation. The LiftOn command specifies the full v3.16 genomic FASTA as its source reference for annotation transfer. [Download the full genomic FASTA from NCBI](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/900/519/115/GCA_900519115.1_Bgt_genome_v3.16/GCA_900519115.1_Bgt_genome_v3.16_genomic.fna.gz)

### Isolate metadata

[Download the project workbook (Excel)](./41467_2022_31975_MOESM3_ESM.xlsx?raw=true) · [Original publication and supplementary data](https://doi.org/10.1038/s41467-022-31975-0)

The linked workbook is an **adapted copy** of Supplementary Data 1 from Sotiropoulos et al. (2022) [1], published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The publisher's worksheet lists 224 isolates. The project workbook retains 124 of those isolate names, adds sequencing run accessions and includes one additional record, T3-16 (SRR2153104). The analysis covered the 124 matched isolates and excluded T3-16.

The project worksheet has two columns labelled `NCBI ACCESSION #`. Column B identifies the run and column H identifies the project or study. Each analysed run corresponds to one distinct isolate name. The GitHub copy omits private file locations, editing identifiers and device-specific printer settings. Worksheet values and cell formatting are unchanged from the project copy.

## Workflow

<p align="center">
  <img src="pipeline.svg" width="460" alt="Workflow from read quality control and mapping through variant calling, consensus sequences and transferred gene annotations to predicted proteins and haplotype assignment.">
</p>

The analysis used paired-end Illumina reads and the two reference chromosomes carrying the three genes. We assessed alignment quality for each isolate and removed duplicate reads. The filtered variant calls provided the basis for isolate-specific consensus sequences. We used the reference gene annotations to infer the corresponding proteins and compared full-length amino acid sequences for each gene.

## Reproduce the isolate panel

Start in the project directory of a clone. The workbook parser uses Python 3 and openpyxl. The frequency script uses only the Python standard library.

```bash
git clone https://github.com/chongjing/ProjectPotpourri.git
cd ProjectPotpourri/13.Bgt_haplotype
python3 -m venv .venv
source .venv/bin/activate
python -m pip install openpyxl==3.1.5
mkdir -p work
python make_panel.py 41467_2022_31975_MOESM3_ESM.xlsx > work/runs.txt
wc -l work/runs.txt
```

The expected output is **124 runs**. The script reads the worksheet in its original order, checks that SRR2153104 corresponds to T3-16, excludes that record, and verifies the 104/20 study split and the uniqueness of both run and isolate. The run accession is the sample key throughout the analysis. [Panel extraction code](make_panel.py)

## Retrieve and trim paired reads

The following Bash block processes one panel member by default. Install the SRA Toolkit and the Trimmomatic command-line launcher on your `PATH` for this stage. The SRA archive, split FASTQs, trimmed mates and trimming summary occupy a separate directory for each run. Allow disk space for both FASTQ copies and the SRA Toolkit temporary files.

```bash
set -euo pipefail
mkdir -p work/reads
head -n 1 work/runs.txt > work/first-run.txt
# Set RUN_LIST=work/runs.txt to process all 124 isolates.
while IFS= read -r run; do
    reads="work/reads/$run"
    mkdir -p "$reads"
    prefetch --max-size 100000000 --output-directory work/sra "$run"
    fasterq-dump --split-files -e 16 -O "$reads" "work/sra/$run"
    test -s "$reads/${run}_1.fastq"
    test -s "$reads/${run}_2.fastq"
    trimmomatic PE -threads 16 -summary "$reads/trim.summary" \
        "$reads/${run}_1.fastq" "$reads/${run}_2.fastq" \
        "$reads/R1.paired.fastq" "$reads/R1.unpaired.fastq" \
        "$reads/R2.paired.fastq" "$reads/R2.unpaired.fastq" \
        LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:30
done < "${RUN_LIST:-work/first-run.txt}"
```

The original project used the two surviving paired files for mapping. The Trimmomatic summary records how many pairs survived together, how many retained only one mate and how many were dropped. Run the example in a fresh work directory because `fasterq-dump` checks for existing output files.

## From alignments to the protein table

| Stage | Recorded operations | Output used for review or the next stage |
| --- | --- | --- |
| Reference and alignment | SeqKit extracted two reference chromosomes from assembly GCA_900519115.1. BWA-MEM2 indexed that reference and mapped paired reads with a read group per run. SAMtools removed unmapped records. | Mapped alignments identified by SRA run |
| Alignment processing | Picard CleanSam and FixMateInformation processed the alignments. ValidateSamFile and CollectAlignmentSummaryMetrics produced QC reports. SortSam ordered records by coordinate and MarkDuplicates removed duplicates. SAMtools indexed each final BAM. | Indexed per-run BAM, validation report, alignment summary and duplicate metrics |
| Alignment QC | Qualimap bamqc summarised the duplicate-removed alignments for each isolate. | Per-isolate coverage and alignment report |
| Variant calls | GATK HaplotypeCaller produced an initial per-isolate callset. The shell record contains a filtered first-pass callset, base-quality recalibration and a second calling pass. | Two distinct filtered VCFs are named in the record |
| Protein inference | BCFtools applied selected calls to the reference, LiftOn transferred the project annotation, and GffRead translated the transferred coding sequences. | Per-isolate FASTA, then one full-length protein per isolate and locus in the final table |
| Comparison | The analysis exported one FASTA per locus and aligned the sequences with MAFFT for inspection. Haplotype assignment used exact full-length sequence identity. | Per-locus alignments and isolate counts |

To inspect an existing coordinate-sorted, duplicate-removed BAM, supply its path and use an adjacent BAM index. The first two reports below are additional SAMtools checks. The Qualimap command reproduces the recorded QC options.

## 2. Mapping

Briefly, the Burrows-Wheeler alignment (BWA) tool `bwa-mem2` version 2.2.1 was used to index the sequence reads to the reference genome, and the `mem` algorithm with default parameters was used to map filtered paired-end Illumina reads to the indexed reference genome. Detailed procedure was referred to **Xia et al. 2020**.

```bash
conda activate base
module load bwa_mem2/2.2.1
module load samtools/1.11
module load java/oracle_1.8.0_92
module load r/3.2.2

while read sample; do
  cd /scratch/user/chongjing.xia/20241125_180516/07.Blumeria/03.Mapping/
  mkdir ${sample} && cd ${sample}

  echo "running ${sample}"

  bwa-mem2 mem -t 16 -M -a -o 2.sam -R '@RG\tID:'${sample}'\tSM:'${sample}'\tPL:illumina' /scratch/user/chongjing.xia/20241125_180516/07.Blumeria/00.Ref/GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta ../../02.Data/${sample}/1.${sample}.trim_1.fastq ../../02.Data/${sample}/1.${sample}.trim_2.fastq
  /home/chongjing.xia/software/samtools-1.4.1/bin/samtools view -@ 16 -ubhSt -F 4 /scratch/user/chongjing.xia/20241125_180516/07.Blumeria/00.Ref/GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta.fai 2.sam -o 3.bam
  java -Xmx64G -jar /opt/apps/picard/2.21.4/lib/picard.jar CleanSam INPUT=3.bam OUTPUT=4.clean.bam VALIDATION_STRINGENCY=SILENT
  java -Xmx64G -jar /opt/apps/picard/2.21.4/lib/picard.jar FixMateInformation INPUT=4.clean.bam OUTPUT=5.clean.fix.bam VALIDATION_STRINGENCY=SILENT
  java -Xmx64G -jar /opt/apps/picard/2.21.4/lib/picard.jar ValidateSamFile INPUT=5.clean.fix.bam OUTPUT=6.validation VALIDATION_STRINGENCY=LENIENT
  java -Xmx64G -jar /opt/apps/picard/2.21.4/lib/picard.jar CollectAlignmentSummaryMetrics INPUT=5.clean.fix.bam OUTPUT=6.metrics VALIDATION_STRINGENCY=LENIENT
  java -Xmx64G -jar /opt/apps/picard/2.21.4/lib/picard.jar SortSam INPUT=5.clean.fix.bam OUTPUT=7.clean.fix.sorted.bam SORT_ORDER=coordinate VALIDATION_STRINGENCY=LENIENT
  java -Xmx64G -jar /opt/apps/picard/2.21.4/lib/picard.jar MarkDuplicates INPUT=7.clean.fix.sorted.bam OUTPUT=${sample}.bam VALIDATION_STRINGENCY=LENIENT REMOVE_DUPLICATES=TRUE METRICS_FILE=8.DUP_METRICS.OUT MAX_FILE_HANDLES_FOR_READ_ENDS_MAP=800
  /home/chongjing.xia/software/samtools-1.4.1/bin/samtools index ${sample}.bam
  /data/lab/chen/software/qualimap_v2.3/qualimap bamqc -bam ${sample}.bam --java-mem-size=32G -outdir ./qualimap/ -outformat pdf

  if [[ $(find *.bam.bai -type f -size +10) ]]; then
    echo "removing intemediate files"
    rm -rf 2.sam 3.bam 4.clean.bam 5.clean.fix.bam 7.clean.fix.sorted.bam
  else
    echo "mapping was incomplete"
  fi
done < ../01.sample.list
```

```bash
set -euo pipefail
: "${BAM:?Set BAM to an indexed per-isolate BAM}"
qc_dir="work/qc/$(basename "$BAM" .bam)"
mkdir -p "$qc_dir"
samtools flagstat "$BAM" > "$qc_dir/flagstat.txt"
samtools idxstats "$BAM" > "$qc_dir/idxstats.tsv"
qualimap bamqc -bam "$BAM" --java-mem-size=32G \
    -outdir "$qc_dir/qualimap" -outformat pdf
```
## 3. GATK

Next, Genome Analysis Toolkit (GATK) version 4.2.6.1  was used to identify genomic variations. `RealignerTargetCreator` software was used to define interval targets for local realignment, and `IndelRealigner` was used to perform indel realignment.

```bash
## reference genome was first indexed
gatk CreateSequenceDictionary -R GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta

## running gatk and recalibration
module load bwa_mem2/2.2.1
module load java/oracle_1.8.0_92
module load r/3.2.2
module load gatk/4.2.6.1

while read sample; do

  echo "running ${sample}"
  cd /scratch/user/chongjing.xia/20241125_180516/07.Blumeria/04.GATK/
  mkdir ${sample} && cd ${sample}

  gatk --java-options "-Xmx64g" HaplotypeCaller -R /scratch/user/chongjing.xia/20241125_180516/07.Blumeria/00.Ref/GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta/scratch/user/chongjing.xia/20241125_180516/07.Blumeria/00.Ref/GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta -I ../03.Mapping/${sample}/${sample}.bam -O ${sample}.snps.indels.vcf.gz
  /data/lab/chen/software/anaconda3/bin/vcftools --gzvcf ${sample}.snps.indels.vcf.gz --min-alleles 2 --max-alleles 2 --minQ 2000 --recode --recode-INFO-all --out ${sample}.gold.snps.indels
  gatk --java-options "-Xmx64g" IndexFeatureFile -I ${sample}.gold.snps.indels.recode.vcf
  gatk --java-options "-Xmx64g" BaseRecalibrator -R /data/lab/chen/ipp/16.Pst134E/1.ref/GCA_021901695.1_Pst134E36_v1_pri_genomic.fna -I ${sample}.bam --known-sites ${sample}.gold.snps.indels.recode.vcf -O ${sample}.recal_data.table
  gatk --java-options "-Xmx64g" ApplyBQSR -R /data/lab/chen/ipp/16.Pst134E/1.ref/GCA_021901695.1_Pst134E36_v1_pri_genomic.fna -I ${sample}.bam --bqsr-recal-file ${sample}.recal_data.table -O ${sample}.recal.bam
  gatk --java-options "-Xmx64g" HaplotypeCaller -R /scratch/user/chongjing.xia/20241125_180516/07.Blumeria/00.Ref/GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta/scratch/user/chongjing.xia/20241125_180516/07.Blumeria/00.Ref/GCA_900519115.1_Bgt_genome_v3.16_2Chr.fasta --max-mnp-distance 0 -I ${sample}.recal.bam -O ${sample}.snps.indels.F.vcf.gz
  /data/lab/chen/software/anaconda3/bin/vcftools --gzvcf ${sample}.snps.indels.F.vcf.gz --minQ 2000 --recode --recode-INFO-all --out 2.${sample}.gold.snps.indels.F
#  gatk --java-options "-Xmx32g" IndexFeatureFile -I ${sample}.snps.indels.g.vcf.gz


  if [[ $(find *.g.vcf.gz.tbi -type f -size +10) ]]; then
    echo "removing intemediate files"
    rm -rf *.recal.bam
  else
    echo "recalibration was incomplete"
  fi
done < ../01.sample.list
```

## Haplotype definition and frequency

We defined a protein haplotype by its complete amino acid sequence, including the signal peptide and mature protein. Two isolates shared a haplotype at a given gene when their sequences were identical. Synonymous nucleotide differences therefore had no effect on the classification.

For each gene, the percentage of isolates carrying a haplotype was **100 × the number of isolates with that haplotype / 124**. Each isolate contributed once per gene. We pooled isolate counts across the two studies without weighting by country or study. These percentages describe the sampled panel.

### Recalculate frequencies from a protein table

Use a tab-delimited file with `SampleName` first and one column per locus. Each row must represent a different sample from the run list. The counting script checks the complete set of identifiers and requires one nonempty, unaligned sequence of standard amino acids in every cell. For the project table these checks cover **124 isolates × 3 loci = 372 sequences**. [Frequency calculation code](count_haplotypes.py)

With a local copy of the project's `protein.aa.tsv`, run the following from the project directory.

```bash
python count_haplotypes.py work/runs.txt protein.aa.tsv > work/frequencies.tsv
```

The script counts identical strings within each locus, then reports how many haplotypes have each isolate count. For example, if two haplotypes each occur in three isolates, the row has `isolates_per_haplotype=3` and `number_of_haplotypes=2`. The percentage applies to **each** such haplotype. Within a locus, summing the product of those two count columns recovers the panel size. The frequency calculation uses the full sequence before alignment or replacement of conserved positions with dots.

The following four-sample example runs from the clone with Python 3 alone.

```bash
mkdir -p work/example
printf '%s\n' A B C D > work/example/panel.txt
printf 'SampleName\tExample1\tExample2\nA\tMG\tKF\nB\tMG\tKL\nC\tMG\tKF\nD\tMA\tKL\n' \
    > work/example/proteins.tsv
python3 count_haplotypes.py work/example/panel.txt work/example/proteins.tsv
```

Expected output for the example

```text
locus	isolates_per_haplotype	number_of_haplotypes	percent_each
Example1	3	1	75.00
Example1	1	1	25.00
Example2	2	2	50.00
```

## File formatting

The project collected the GffRead FASTAs from per-run directories named `RUN/3.RUN.aa.fasta`. Its FASTA reader joined wrapped sequence lines and used the text after the final hyphen in the record identifier as the column name. Its table writer assumed one record per locus. The original excerpt stopped after reading its two command-line arguments and omitted the call that writes the table.

### Collect existing FASTA records into a table

The example below takes a directory of **already translated** FASTAs and the run list. It keeps the original naming convention, orders rows by the run list and checks for duplicate keys and inconsistent columns before writing. Use an empty output directory or choose a new output filename for each run.

```bash
: "${PROTEIN_DIR:?Set PROTEIN_DIR to the parent of the per-run FASTA directories}"
python3 - "$PROTEIN_DIR" work/runs.txt work/proteins.tsv <<'PY'
import csv
import sys
from pathlib import Path

def read_records(path):
    records = {}
    key = None
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                identifier = line[1:].split(maxsplit=1)
                key = identifier[0].rsplit("-", 1)[-1] if identifier else ""
                if not key or key in records:
                    raise ValueError(f"Empty or duplicate FASTA key in {path}")
                records[key] = []
            elif key is None:
                raise ValueError(f"Sequence before first header in {path}")
            else:
                records[key].append(line)
    if not records or not all(records.values()):
        raise ValueError(f"Missing sequence in {path}")
    return {name: "".join(parts) for name, parts in records.items()}

root, panel, output = map(Path, sys.argv[1:])
samples = panel.read_text().splitlines()
if not samples or len(set(samples)) != len(samples) or not all(samples):
    raise ValueError("Expected one unique sample per panel line")
rows = []
for sample in samples:
    records = read_records(root / sample / f"3.{sample}.aa.fasta")
    if not rows:
        loci = sorted(records)
    elif set(records) != set(loci):
        raise ValueError(f"Different set of loci for {sample}")
    rows.append([sample, *(records[locus] for locus in loci)])
with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["SampleName", *loci])
    writer.writerows(rows)
PY
```

The columns are sorted by label. The counter uses the column names, so column order does not change the counts.

### Export and align one FASTA per locus

After running the four-sample example above, the following block converts its validated table to FASTA and aligns each locus. To use a different validated table, change the input and output paths. Use a fresh output directory for each table. The project used MAFFT's Clustal output for visual comparison.

```bash
set -euo pipefail
python3 - work/example/proteins.tsv work/example/fasta <<'PY'
import csv
import re
import sys
from pathlib import Path

table, output_dir = map(Path, sys.argv[1:])
output_dir.mkdir(parents=True, exist_ok=True)
with table.open(newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    loci = reader.fieldnames[1:]
    rows = list(reader)
for locus in loci:
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", locus):
        raise ValueError(f"Invalid locus filename: {locus}")
    with (output_dir / f"{locus}.fasta").open("w") as fasta:
        for row in rows:
            fasta.write(f">{row['SampleName']}_{locus}\n{row[locus]}\n")
PY
for fasta in work/example/fasta/*.fasta; do
    mafft --amino --clustalout "$fasta" > "${fasta%.fasta}.align"
done
```

## Software and versions

| Software | Recorded version | Role | Reference |
| --- | --- | --- | --- |
| NCBI SRA Toolkit | Unrecorded | Public read retrieval | [3] |
| Trimmomatic | Unrecorded | Read quality trimming | [4] |
| SeqKit | Unrecorded | Reference sequence handling | [6] |
| BWA-MEM2 | 2.2.1 | Read alignment | [7] |
| SAMtools | 1.4.1 in executable paths | Alignment file processing and indexing | [8] |
| Picard | 2.21.4 | Alignment processing and duplicate removal | [9] |
| Qualimap | 2.3 | Alignment quality assessment | [10] |
| GATK HaplotypeCaller | 4.2.6.1 | Variant calling | [11] |
| VCFtools | Unrecorded | Variant filtering | [12] |
| BCFtools | 1.20.0 module label | Consensus sequences | [8] |
| LiftOn | Unrecorded | Gene annotation transfer | [13] |
| GffRead | 0.12.7 | Protein sequence extraction | [14] |
| MAFFT | Unrecorded | Multiple sequence alignment | [15] |

## Reproducibility notes

- The original script loaded the SAMtools 1.11 module but explicitly invoked executables in a 1.4.1 directory. The BCFtools label comes from the recorded module name.
- Where the original records omit a release number, the table marks it as unrecorded.
- The repository includes the adapted workbook. Raw reads are available from the linked studies. The final protein table, intermediate BAMs and VCFs, and transferred annotations are external inputs for the corresponding downstream examples.

## References

[Download the bibliography in BibTeX format](references.bib).

1. Sotiropoulos AG, Arango-Isaza E, Ban T, et al. (2022). [Global genomic analyses of wheat powdery mildew reveal association of pathogen spread with historical human migration and trade](https://doi.org/10.1038/s41467-022-31975-0). *Nature Communications* **13**, 4315.
2. Menardo F, Praz CR, Wyder S, et al. (2016). [Hybridization of powdery mildew strains gives rise to pathogens on novel agricultural crop species](https://doi.org/10.1038/ng.3485). *Nature Genetics* **48**, 201–205.
3. National Center for Biotechnology Information. [Sequence Read Archive Toolkit](https://github.com/ncbi/sra-tools). Software.
4. Bolger AM, Lohse M, Usadel B (2014). [Trimmomatic: a flexible trimmer for Illumina sequence data](https://doi.org/10.1093/bioinformatics/btu170). *Bioinformatics* **30**, 2114–2120.
5. Müller MC, Praz CR, Sotiropoulos AG, et al. (2019). [A chromosome-scale genome assembly reveals a highly dynamic effector repertoire of wheat powdery mildew](https://doi.org/10.1111/nph.15529). *New Phytologist* **221**, 2176–2189.
6. Shen W, Le S, Li Y, Hu F (2016). [SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation](https://doi.org/10.1371/journal.pone.0163962). *PLoS ONE* **11**, e0163962.
7. Vasimuddin M, Misra S, Li H, Aluru S (2019). [Efficient Architecture-Aware Acceleration of BWA-MEM for Multicore Systems](https://doi.org/10.1109/IPDPS.2019.00041). *IEEE International Parallel and Distributed Processing Symposium*, 314–324.
8. Danecek P, Bonfield JK, Liddle J, et al. (2021). [Twelve years of SAMtools and BCFtools](https://doi.org/10.1093/gigascience/giab008). *GigaScience* **10**, giab008.
9. Broad Institute (2019). [Picard Toolkit](https://broadinstitute.github.io/picard/). Software.
10. Okonechnikov K, Conesa A, García-Alcalde F (2016). [Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data](https://doi.org/10.1093/bioinformatics/btv566). *Bioinformatics* **32**, 292–294.
11. Poplin R, Ruano-Rubio V, DePristo MA, et al. (2017). [Scaling accurate genetic variant discovery to tens of thousands of samples](https://doi.org/10.1101/201178). *bioRxiv*, 201178 (preprint).
12. Danecek P, Auton A, Abecasis G, et al. (2011). [The variant call format and VCFtools](https://doi.org/10.1093/bioinformatics/btr330). *Bioinformatics* **27**, 2156–2158.
13. Chao K-H, Heinz JM, Hoh C, et al. (2025). [Combining DNA and protein alignments to improve genome annotation with LiftOn](https://doi.org/10.1101/gr.279620.124). *Genome Research* **35**, 311–325.
14. Pertea G, Pertea M (2020). [GFF Utilities: GffRead and GffCompare](https://doi.org/10.12688/f1000research.23297.2). *F1000Research* **9**, 304.
15. Katoh K, Misawa K, Kuma K, Miyata T (2002). [MAFFT: a novel method for rapid multiple sequence alignment based on fast Fourier transform](https://doi.org/10.1093/nar/gkf436). *Nucleic Acids Research* **30**, 3059–3066.
