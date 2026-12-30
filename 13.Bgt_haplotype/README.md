# Protein haplotypes in wheat powdery mildew

This workflow describes how we compared protein haplotypes at three loci using public whole-genome resequencing data from **124 wheat powdery mildew isolates**. We treated each isolate as one observation and analysed each gene separately.

[Workflow diagram](pipeline.svg) · [Software and versions](#software-and-versions) · [References](#references) · [BibTeX](references.bib)

## Data sources

| Source | Accession | Contribution |
| --- | --- | --- |
| NCBI BioProject [1] | [PRJNA625429](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA625429) | 104 isolates |
| Sequence Read Archive study [2] | [SRP062198](https://www.ncbi.nlm.nih.gov/sra/?term=SRP062198) | 20 isolates |
| Reference genome [5] | [GCA_900519115.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900519115.1/) | *Blumeria graminis* f. sp. *tritici* isolate 96224, assembly Bgt v3.16 |

We matched run accessions to isolate names and countries of origin using [Supplementary Data 1 of Sotiropoulos et al. (2022)](https://doi.org/10.1038/s41467-022-31975-0). The worksheet has two columns labelled `NCBI ACCESSION #`. Column B identifies the run and column H identifies the project or study. The public panel comprised all entries in the worksheet except T3-16 (SRR2153104). Each included run corresponded to a distinct isolate name.

## Workflow

<p align="center">
  <img src="pipeline.svg" width="460" alt="Workflow from read quality control and mapping through variant calling, consensus sequences and transferred gene annotations to predicted proteins and haplotype assignment.">
</p>

The analysis used paired-end Illumina reads and the two reference chromosomes carrying the three genes. We assessed alignment quality for each isolate and removed duplicate reads. The filtered variant calls provided the basis for isolate-specific consensus sequences. We used the reference gene annotations to infer the corresponding proteins and compared full-length amino acid sequences for each gene.

## Haplotype definition and frequency

We defined a protein haplotype by its complete amino acid sequence, including the signal peptide and mature protein. Two isolates shared a haplotype at a given gene when their sequences were identical. Synonymous nucleotide differences therefore had no effect on the classification.

For each gene, the percentage of isolates carrying a haplotype was **100 × the number of isolates with that haplotype / 124**. Each isolate contributed once per gene. We pooled isolate counts across the two studies without weighting by country or study. These percentages describe the sampled panel.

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
- The documentation covers the public data analysis only. A complete reconstruction of the original computing environment is unavailable.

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
