import argparse
import os
import shutil
import shlex
from sjm_tools import job

parser = argparse.ArgumentParser(description="Submit paired-end tRNA charging analysis jobs.")
parser.add_argument("samples", help="Tab-separated sample name, read 1 and read 2 paths")
parser.add_argument("--bowtie2-index", required=True, help="Bowtie2 index prefix")
parser.add_argument("--reference", required=True, help="tRNA reference FASTA")
parser.add_argument("--salmon-index", required=True, help="Salmon index directory")
for tool, default in [("cutadapt", "cutadapt"), ("bowtie2", "bowtie2"),
                      ("python2", "python2.7"), ("python3", "python3"),
                      ("samtools", "samtools"), ("salmon", "salmon")]:
    parser.add_argument("--" + tool, default=default, help="Executable path or name (default: %(default)s)")
args = parser.parse_args()

def executable(value):
    path = shutil.which(value)
    if path is None:
        parser.error("Executable not found: " + value)
    return shlex.quote(os.path.abspath(path))

cutadapt, bowtie2, python2, python3, samtools, salmon = (
    executable(getattr(args, name)) for name in
    ("cutadapt", "bowtie2", "python2", "python3", "samtools", "salmon")
)
bowtie2_index = shlex.quote(os.path.abspath(args.bowtie2_index))
ref = shlex.quote(os.path.abspath(args.reference))
salmon_index = shlex.quote(os.path.abspath(args.salmon_index))
script_dir = os.path.dirname(os.path.abspath(__file__))

with open(args.samples,'r') as f:
    for line in f.read().splitlines():
        name,read1,read2 = line.strip('\n').split('\t')
        SJM = name + ".sjm"
        PATH = './'
        workpath = PATH + "/" + name + "/"
        
        if os.path.isdir(workpath) == False:
            os.mkdir(workpath)
            
        JOB = job(workpath,SJM)  
        JOB.step_start(step_name='cutadapt')
        JOB.add_process(f'{cutadapt} --max-n 1 -m 18 -e 0.25 --trim-n -q 20 --trimmed-only -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC  -A GATCGTCGGACTGTAGAACTCTGAAC -o read1.cutadapt.fastq -p read2.cutadapt.fastq {shlex.quote(os.path.abspath(read1))} {shlex.quote(os.path.abspath(read2))}')
        JOB.step_end()
        

        JOB.step_start(step_name='bowtie2')
        JOB.add_process(f'{bowtie2} -x {bowtie2_index} --end-to-end --no-mixed --norc --no-unal -k 50 -p 8 -S bowtie2.sam -1 read1.cutadapt.fastq -2 read2.cutadapt.fastq')
        JOB.step_end()

        JOB.step_start(step_name='call', memory="100G")
        JOB.add_process(f'{python2} {shlex.quote(os.path.join(script_dir, "tRNA_bam_recovery_PE.py"))} -i bowtie2.sam -o bowtie2.bam -f read1.cutadapt.fastq -r read2.cutadapt.fastq')
        JOB.add_process(f'{python2} {shlex.quote(os.path.join(script_dir, "filter_tRNA_alignments.v2.py"))} -i bowtie2.bam -o tRNA.filtered.bam')
        JOB.add_process(f'{samtools} sort -o tRNA.filtered.sorted.bam tRNA.filtered.bam')
        JOB.add_process(f'{samtools} index tRNA.filtered.sorted.bam')
        JOB.add_process(f'{python3} {shlex.quote(os.path.join(script_dir, "pileup_tRNA_bases_PE_charg_ratio_v3.py"))} -b tRNA.filtered.sorted.bam -r {ref} -o {shlex.quote(name + ".pileup.res.txt")}')
        JOB.step_end()

        JOB.step_start(step_name="salmon_expr",memory="100G")
        JOB.add_process("{salmon} quant -i {salmon_index} -l A -1 read1.cutadapt.fastq -2 read2.cutadapt.fastq -p 12 -o salmon_expr".format(name=name,salmon=salmon,salmon_index=salmon_index))
        JOB.step_end()

        JOB.job_finish()
        JOB.submit()
