### Prerequisites

- GRCh38 Reference Fasta (.fa, .fai, .dict .sa)
- Recalibrated BAM files (recal.bam) for all samples and their corresponding BAM index files (recal.bai)
- Sites VCF: A Somalier compatible, precomputed informative SNP sites VCF corresponding to GRCh38 (sites.vcf.gz), along with its index file (.tbi)
- Samtools (for samtools idxstats)
- Targeted BED coordinate for WES data
- Somalier

Keep all sample-wise bam and index files together in a dedicated directory and update the input directory paths, reference genome, SNP sites VCF and Targeted BED file paths in the scripts according to your local setup before execution.

For interpreting the results please refer to [genomescript_withadapterseq.sh](genomescript_withadapterseq.sh).

### Output Directory

```
somalier_kinship/
│
├── somalier_results/
│   ├── extracted/
│   ├── kinship.pairs.tsv
│   ├── kinship.samples.tsv
│   └── kinship.groups.tsv
│
└── sex_coverage_results/
    └── sex_coverage_summary.tsv
```
somalier_results/: Contains Somalier extraction and kinship analysis outputs, including the individual .somalier files and summary TSV files.

sex_coverage_results/: Contains the sex chromosome dosage analysis results based on normalized sequencing depth across autosomes and non-PAR regions of chromosomes X and Y.
