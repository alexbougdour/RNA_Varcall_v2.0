# RNA_Varcall v2.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24980377.svg)](https://doi.org/10.5281/zenodo.24980377)

Variant calling from RNA-seq data of *Toxoplasma gondii* (haploid tachyzoites), used to identify mutations carried by drug-resistant clones relative to their parental line.

The repository contains:

| Path | Content |
|---|---|
| `pipeline/RNA_Varcall_v2.0.sh` | Alignment (STAR), GATK RNA-seq short-variant calling, SnpEff annotation, wide report table, and gene counts (featureCounts/TPM) |
| `pipeline/samplesheet.example.csv` | Input sheet template |
| `environment.yml` | Conda environment |
| `R/01_filter_mutant_specific_variants.R` | Extraction of clone-specific variants (absent from the parental line) |
| `R/02_circos_plot.R` | Circular genome plot of clone-specific variants |
| `data/` | GT1 chromosome sizes and genes of interest used for the plot |
| `docs/output_columns.md` | Description of the columns of the report table |

## 1. Variant calling pipeline

### Workflow

1. **Alignment**: STAR two-pass mode (`--twopassMode Basic`, `--alignIntronMax 5000`) against the ToxoDB GT1 genome; index built with the GT1 annotation (`sjdbOverhang` = read length − 1, `--genomeSAindexNbases 11`).
2. **BAM processing**: `samtools sort/index`, GATK `MarkDuplicates` (duplicates marked, not removed), `SplitNCigarReads`.
3. **Calling**: GATK `HaplotypeCaller` per sample in GVCF mode, `--sample-ploidy 1`, `--dont-use-soft-clipped-bases`; joint genotyping with `CombineGVCFs` + `GenotypeGVCFs`. No base quality score recalibration.
4. **Hard filtering**: `VariantFiltration` with `QD < 1.0 || FS > 60.0 || SOR > 4.0 || ReadPosRankSum < -12.5`; only PASS sites kept (`SelectVariants --exclude-filtered`).
5. **Annotation**: SnpEff (custom database built from the reference FASTA and GTF; `-canon`), extraction with SnpSift `extractFields`.
6. **Report**: `report/combined.wide.tsv`, one row per site with per-sample GT, AD, DP, GQ, protein change and nucleotide change (see `docs/output_columns.md`).
7. **Expression (optional output)**: featureCounts (`-t exon -g gene_id -p -B -C`, strandedness inferred automatically) on the sorted STAR BAMs, and TPM.

### Reference files

Download from ToxoDB release 67 (https://toxodb.org) and place in the working directory:

- `ToxoDB-67_TgondiiGT1_Genome.fasta`
- `ToxoDB-67_TgondiiGT1_gffread.gtf`: GT1 annotation converted from GFF to GTF with gffread, for example
  `gffread ToxoDB-67_TgondiiGT1.gff -T -o ToxoDB-67_TgondiiGT1_gffread.gtf`

### Run

```bash
conda env create -f environment.yml
conda activate rna_varcall
cp pipeline/samplesheet.example.csv samplesheet.csv   # edit paths to FASTQ files
THREADS=80 JOBS=8 bash pipeline/RNA_Varcall_v2.0.sh
```

Options (environment variables): `THREADS` (total threads, default 80), `JOBS` (samples aligned in parallel, default 8), `SAMPLESHEET`, `MEM_GB`, `SORT_MEM`, `SPARK_DUP=1` (MarkDuplicatesSpark), `RESUME_AFTER_STAR=1` (reuse existing alignments).

Outputs are written to `rna_varcall_tgondii/` (`align/`, `gatk/`, `report/`, `counts/`, `logs/`).

## 2. Clone-specific variants (R)

Requires R ≥ 4.1 with `dplyr`, `readr`, `stringr`, `openxlsx` and `circlize`.

```bash
Rscript R/01_filter_mutant_specific_variants.R rna_varcall_tgondii/report/combined.wide.tsv results 5 WT
Rscript R/02_circos_plot.R results data results/circos_plot
```

A variant is assigned to a clone when the clone carries an alternate allele (GT ≥ 1), the parental line (`WT`) is reference or not called (GT = 0 or missing), and read depth is ≥ 5 in both. SnpEff effects are grouped as non-coding (upstream, downstream, intergenic, intronic), splicing (splice donor/acceptor) and stop/frameshift (stop gained, frameshift). The Circos plot shows missense, splicing, stop/frameshift and non-coding variants located on the 14 nuclear chromosomes.

## Citation

If you use this code, please cite the archived release: Bougdour A. RNA_Varcall v2.0: RNA-seq variant calling pipeline for Toxoplasma gondii (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24980377, the associated article [reference to be added], and the tools it relies on: STAR (Dobin et al., 2013), GATK (McKenna et al., 2010), SAMtools/BCFtools (Danecek et al., 2021), SnpEff and SnpSift (Cingolani et al., 2012), featureCounts (Liao et al., 2014), gffread (Pertea and Pertea, 2020), circlize (Gu et al., 2014).

## License

MIT (see `LICENSE`).
