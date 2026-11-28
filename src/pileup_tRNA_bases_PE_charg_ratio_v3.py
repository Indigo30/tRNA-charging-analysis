from __future__ import division
import argparse
import sys
import pysam
import pandas as pd
from Bio import SeqIO
from statsmodels.stats.proportion import proportion_confint

def main():
    # --- Argument Parsing ---
    parser = argparse.ArgumentParser(
        description="Calculates tRNA 3' charging ratio from BAM files by analyzing read ends.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("-r", "--ref", dest="reference", required=True, help="Reference tRNA sequences (FASTA format)")
    parser.add_argument("-b", "--bam", dest="bam", required=True, help="Input BAM file (sorted and indexed)")
    parser.add_argument("-o", "--output", dest="output", required=True, help="Output file prefix")
    parser.add_argument("--min-coverage", dest="min_cov", type=int, default=10,
                        help="Minimum total reads (CC+CCA) to compute ratio [default: 10]")
    parser.add_argument("--min-mapq", dest="min_mapq", type=int, default=10,
                        help="Minimum mapping quality (MAPQ) for a read [default: 10]")
    parser.add_argument("--alpha", dest="alpha", type=float, default=0.05,
                        help="Significance level for confidence intervals [default: 0.05]")
    args = parser.parse_args()

    # --- Data Loading ---
    try:
        ref_seqs = {seq.id: str(seq.seq).upper() for seq in SeqIO.parse(args.reference, "fasta")}
    except FileNotFoundError:
        sys.exit(f"Error: Reference file not found at {args.reference}")

    results = []
    try:
        # Open the sorted and indexed BAM file
        with pysam.AlignmentFile(args.bam, 'rb') as samfile:
            if not samfile.has_index():
                sys.exit(f"Error: BAM file {args.bam} is not indexed. Please run 'samtools index'.")

            # --- Core Logic: Count reads ending at CC or CCA for each tRNA ---
            for name, seq in ref_seqs.items():
                if len(seq) < 3: continue # Skip sequences too short for a CCA tail

                pos_A = len(seq) - 1  # 0-based position of terminal A
                pos_C = len(seq) - 2  # 0-based position of the second C

                cca_reads, cc_reads = 0, 0

                # Fetch all reads aligned to this specific tRNA
                for aln in samfile.fetch(name):
                    # Filter reads by quality and alignment type
                    if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                        continue
                    if aln.mapping_quality < args.min_mapq:
                        continue

                    # Get the 0-based coordinate of the last aligned base
                    last_aligned_pos = aln.reference_end - 1

                    # Count reads based on their 3' end position
                    if last_aligned_pos == pos_A:
                        cca_reads += 1
                    elif last_aligned_pos == pos_C:
                        cc_reads += 1
                
                # --- Statistical Calculation ---
                total = cca_reads + cc_reads
                if total >= args.min_cov:
                    ratio = cca_reads / total if total > 0 else 0
                    low, high = proportion_confint(cca_reads, total, alpha=args.alpha, method='wilson')
                else:
                    ratio, low, high = float('nan'), float('nan'), float('nan')

                results.append({
                    "tRNA": name,
                    "ref_3end": seq[-3:],
                    "CC_reads": cc_reads,
                    "CCA_reads": cca_reads,
                    "total": total,
                    "charging_ratio": ratio,
                    "ci_low": low,
                    "ci_high": high
                })

    except FileNotFoundError:
        sys.exit(f"Error: BAM file not found at {args.bam}")
    except ValueError as e:
        sys.exit(f"Error processing BAM. Are reference names in FASTA and BAM identical? Details: {e}")

    # --- Output ---
    df_out = pd.DataFrame(results)
    output_path = f"{args.output}_charging_ratio.tsv"
    df_out.to_csv(output_path, sep="\t", index=False, float_format="%.4f")
    print(f"Analysis complete. Results saved to {output_path}")

if __name__ == '__main__':
    main()