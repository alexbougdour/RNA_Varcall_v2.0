# Columns of `report/combined.wide.tsv`

One row per variant site that passed the hard filters. `<S>` stands for a sample name from the samplesheet.

| Column | Source | Meaning |
|---|---|---|
| `chrom`, `pos`, `ref`, `alt` | VCF | Site coordinates (1-based) and alleles; several ALT alleles are comma-separated |
| `gene`, `effect`, `impact`, `biotype` | SnpEff (`ANN[0]`) | First-ranked annotation of the site (canonical transcripts only) |
| `hgvs_c`, `hgvs_p` | SnpEff (`ANN[0]`) | Variant in HGVS notation at the cDNA and protein level |
| `QUAL` | GATK | Phred-scaled confidence that the site is variant |
| `GT_<S>` | GATK | Haploid genotype: `0` = reference, `1`/`2`/… = alternate allele index, `.` = no call |
| `AD_<S>` | GATK | Read counts supporting each allele, `ref,alt[,alt2…]` |
| `DP_<S>` | GATK | Read depth used for genotyping in that sample |
| `GQ_<S>` | GATK | Phred-scaled genotype quality |
| `AA_<S>` | pipeline | Protein change (HGVS.p) of the allele carried by that sample |
| `nt_<S>` | pipeline | Nucleotide change (`REF>ALT`) of the allele carried by that sample |

Note: open this file in Excel only through *Data > From Text/CSV* with all columns set to *Text*; otherwise comma-separated `AD` values (e.g. `0,100`) are converted to numbers.
