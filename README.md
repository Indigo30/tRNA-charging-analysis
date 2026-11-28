# tRNA 3′ charging analysis

Custom scripts for post-processing paired-end tRNA alignments and estimating tRNA 3′ charging from alignment endpoints.

## Python packages and software

| Component | Requirement |
| --- | --- |
| Python | Python 2.7 for sequence restoration and alignment filtering; Python 3 for charging analysis |
| Python packages | pysam and Biopython; pandas and statsmodels for charging analysis |
| Upstream software | cutadapt, Bowtie2 and samtools |

The workflow uses Bowtie2 2.3.4.2 and samtools 1.10.

## Workflow and downstream analysis

`src/hg19_tRNA_aminoacylation.py` creates and submits jobs for adapter trimming, alignment, post-processing, charging estimation and Salmon quantification. Install `sjm_tools` and its job scheduler, and provide the reference and index paths on the command line. Executables are located on `PATH` by default and can be set with command-line options. Its input is a tab-separated sample sheet with three columns: sample name, read 1 FASTQ and read 2 FASTQ. The workflow is configured for a specific computing environment and needs adaptation to run elsewhere.

`analysis/charging_ratio_comparison.ipynb` compares charging ratios using Fisher's exact test and generates plots. Update the input filenames and plot labels for your samples.

Example workflow submission (run from the directory containing the input FASTQ files):

```bash
python3 src/hg19_tRNA_aminoacylation.py samples.tsv \
  --bowtie2-index path/to/bowtie2_index_prefix \
  --reference path/to/trna_reference.fa \
  --salmon-index path/to/salmon_index
```

Run `python3 src/hg19_tRNA_aminoacylation.py -h` for executable options. Paths in the sample sheet are resolved relative to the working directory.

## Usage

1. `src/tRNA_bam_recovery_PE.py` restores sequences from adapter-trimmed paired-end FASTQ files by read name. It reverse-complements matched read 2 sequences.
2. `src/filter_tRNA_alignments.v2.py` filters alignments based on their reference assignments and alignment scores. Input records with the same read name must be consecutive, and the script expects Bowtie2 alignment score tags.
3. `src/pileup_tRNA_bases_PE_charg_ratio_v3.py` counts primary alignment records ending at the final or penultimate reference position and calculates their ratio. It requires a coordinate-sorted, indexed BAM and matching reference FASTA. Interpretation as CCA and CC requires reference sequences with appropriate CCA termini.

By default the charging script excludes duplicates, secondary and supplementary alignments, requires MAPQ ≥ 10, and reports a ratio and 95% Wilson confidence interval for coverage ≥ 10. It counts alignment records and does not inspect the actual terminal read base.

## Command examples

Replace the filenames with your own. The input SAM is expected to be grouped by read name, as in Bowtie2 output.

```bash
python2.7 src/tRNA_bam_recovery_PE.py \
  -i bowtie2.sam -f read1.cutadapt.fastq -r read2.cutadapt.fastq -o restored.bam

python2.7 src/filter_tRNA_alignments.v2.py -i restored.bam -o filtered.bam

samtools sort -o filtered.sorted.bam filtered.bam
samtools index filtered.sorted.bam

python3 src/pileup_tRNA_bases_PE_charg_ratio_v3.py \
  -b filtered.sorted.bam -r trna_reference.fa -o sample
```

The final command writes `sample_charging_ratio.tsv`. Run a script with `-h` to see its options. The reference FASTA, raw data, alignment index, and `sjm_tools` are not included.


## Citation

Manuscript citation and Zenodo version DOI to be added after publication and archival.

