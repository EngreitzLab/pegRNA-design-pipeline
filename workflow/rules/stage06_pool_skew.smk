###############################################################################
## Stage 06 - pool skew QC (runs after cloning and sequencing)
##
## Checks how evenly the pegRNAs are represented in the cloned library.
##
##     skew ratio = 90th percentile count / 10th percentile count
##
## Inputs: the demultiplexed FASTQ files for each sample, and the pegRNA
## design (a FASTA of the full oligos to align against, plus the design table
## naming each oligo and its subpool).
##
##     fastq -> [trim] -> [align] -> [count] -> skew
##
## Later entry points are available if you already have BAMs or count files;
## set skew.bams or skew.counts instead of skew.fastq_dir.
###############################################################################

import os
import re

OUT6 = os.path.join(RESULTS, "06_PoolSkew")
_skew = config.get("skew", {})

_BAMS = _skew.get("bams") or []
_COUNTS = _skew.get("counts") or []
_FASTQ_DIR = _skew.get("fastq_dir")
_TRIM = _skew.get("trim", {}) or {}


def _sample_name(path, suffixes):
    base = os.path.basename(path)
    for s in suffixes:
        if base.endswith(s):
            return base[: -len(s)]
    return base


BAM_SAMPLES = {_sample_name(p, (".bam",)): p for p in _BAMS}


## --------------------------------------------------------------- FASTQ entry
## Sample name is the part of the R1 filename before Illumina's `_S<n>_`
## suffix, so `P153_S14_L001_R1_001.fastq.gz` is sample `P153`. If the files
## were not named by bcl2fastq, the name is everything before the R1 tag.
_R1_TAG = _skew.get("r1_tag", "_R1_")
_R2_TAG = _skew.get("r2_tag", "_R2_")


def _fastq_sample_name(filename):
    base = os.path.basename(filename)
    m = re.match(r"(.+?)_S\d+_", base)
    if m:
        return m.group(1)
    return base.split(_R1_TAG)[0]


def _discover_fastqs(directory):
    """Map sample -> (R1, R2) for every R1 file in `directory`."""
    import glob as _glob
    pattern = _skew.get("fastq_glob", "*{}*.fastq.gz".format(_R1_TAG))
    out = {}
    for r1 in sorted(_glob.glob(os.path.join(directory, pattern))):
        r2 = r1.replace(_R1_TAG, _R2_TAG)
        if not os.path.exists(r2):
            raise WorkflowError(
                "Stage 06: found R1 {} but no matching R2 at {}.\n"
                "Single-end data is not supported; set skew.r1_tag/r2_tag if "
                "your files use a different naming convention.".format(r1, r2))
        name = _fastq_sample_name(r1)
        if name in out:
            raise WorkflowError(
                "Stage 06: two R1 files map to sample {!r}:\n  {}\n  {}\n"
                "Samples must be demultiplexed to one file pair each."
                .format(name, out[name][0], r1))
        out[name] = (r1, r2)
    if not out:
        raise WorkflowError(
            "Stage 06: no FASTQ files matched {!r} in skew.fastq_dir {}"
            .format(pattern, directory))
    return out


FASTQ_SAMPLES = _discover_fastqs(_FASTQ_DIR) if _FASTQ_DIR else {}

## FASTA of the full oligos to align against. Stage 05 writes one; a pool that
## was ordered before this pipeline existed can point at its own.
MAPPING_FA = _skew.get("mapping_fasta")
if FASTQ_SAMPLES and not MAPPING_FA:
    raise WorkflowError(
        "Stage 06: skew.fastq_dir is set, so reads must be aligned to the "
        "pegRNA design -- set skew.mapping_fasta to the FASTA of the ordered "
        "oligos (stage 05 writes <pool>.mapping.fa).")

_BT2_INDEX = os.path.join(OUT6, "index", "oligos")
_BT2_SUFFIXES = (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")


rule skew_bowtie2_index:
    ## Index the designed oligos. This is the alignment reference: reads are
    ## assigned to the oligo they came from, not to the genome.
    input:
        fasta=lambda w: MAPPING_FA,
    output:
        expand(_BT2_INDEX + "{suffix}", suffix=_BT2_SUFFIXES),
    params:
        prefix=_BT2_INDEX,
    log:
        os.path.join("logs", "skew_bowtie2_index.log"),
    shell:
        "mkdir -p $(dirname {params.prefix}) && "
        "bowtie2-build {input.fasta} {params.prefix} > {log} 2>&1"


rule skew_trim_reads:
    ## Trim to the informative part of each read before aligning. Read 1 is cut
    ## to the spacer, read 2 to at most the extension; untrimmed reads run past
    ## the variable region into constant vector sequence, which lets bowtie2
    ## soft-clip its way onto the wrong oligo.
    input:
        r1=lambda w: FASTQ_SAMPLES[w.sample][0],
        r2=lambda w: FASTQ_SAMPLES[w.sample][1],
    output:
        r1=temp(os.path.join(OUT6, "trimmed", "{sample}_R1.fastq.gz")),
        r2=temp(os.path.join(OUT6, "trimmed", "{sample}_R2.fastq.gz")),
        html=os.path.join(OUT6, "trimmed", "{sample}.fastp.html"),
        json=os.path.join(OUT6, "trimmed", "{sample}.fastp.json"),
    params:
        max_len1=_TRIM.get("max_len1", 30),
        max_len2=_TRIM.get("max_len2", 80),
        avg_qual=_TRIM.get("average_qual", 28),
    log:
        os.path.join("logs", "skew_trim_reads.{sample}.log"),
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
              --out1 {output.r1} --out2 {output.r2} \
              --max_len1 {params.max_len1} \
              --max_len2 {params.max_len2} \
              --average_qual {params.avg_qual} \
              --html {output.html} --json {output.json} \
              > {log} 2>&1
        """


rule skew_align_reads:
    input:
        r1=os.path.join(OUT6, "trimmed", "{sample}_R1.fastq.gz"),
        r2=os.path.join(OUT6, "trimmed", "{sample}_R2.fastq.gz"),
        index=expand(_BT2_INDEX + "{suffix}", suffix=_BT2_SUFFIXES),
    output:
        bam=os.path.join(OUT6, "aligned", "{sample}.bam"),
        bai=os.path.join(OUT6, "aligned", "{sample}.bam.bai"),
        unaligned=os.path.join(OUT6, "aligned", "{sample}_unaligned.fastq.gz"),
    params:
        prefix=_BT2_INDEX,
        preset=_skew.get("bowtie2_preset", "--very-sensitive-local"),
    threads: 4
    log:
        os.path.join("logs", "skew_align_reads.{sample}.log"),
    shell:
        """
        bowtie2 -x {params.prefix} -p {threads} \
                -1 {input.r1} -2 {input.r2} \
                --un-gz {output.unaligned} \
                {params.preset} 2> {log} \
          | samtools sort -T {output.bam}.tmp -O bam -o {output.bam} -
        samtools index {output.bam}
        """


rule bam_to_counts:
    ## Tally the reference name of each aligned read. Unaligned reads land
    ## under "*" and are reported separately by the skew script.
    input:
        bam=lambda w: (BAM_SAMPLES[w.sample] if w.sample in BAM_SAMPLES
                       else os.path.join(OUT6, "aligned", w.sample + ".bam")),
    output:
        counts=os.path.join(OUT6, "counts", "{sample}.count.txt"),
    shell:
        "samtools view {input.bam} | cut -f3 | sort | uniq -c "
        "| tr -s ' ' '\\t' | cut -f2-3 | sort -nr > {output.counts}"


def _skew_inputs(wildcards):
    samples = sorted(set(BAM_SAMPLES) | set(FASTQ_SAMPLES))
    derived = expand(os.path.join(OUT6, "counts", "{sample}.count.txt"),
                     sample=samples)
    return list(_COUNTS) + derived


rule pool_skew:
    input:
        counts=_skew_inputs,
        design=lambda w: ([_skew["design"]] if _skew.get("design") else []),
    output:
        summary=os.path.join(OUT6, "pool.skew.tsv"),
        matrix=os.path.join(OUT6, "pool.counts.tsv"),
    params:
        script=os.path.join(SCRIPTS, "CalculatePoolSkew.py"),
        outbase=os.path.join(OUT6, "pool"),
        design=lambda w: ("--design {}".format(_skew["design"])
                          if _skew.get("design") else ""),
        id_col=_skew.get("id_column", "OligoID"),
        subpool=lambda w: ("--subpool-column {}".format(_skew["subpool_column"])
                           if _skew.get("subpool_column") else ""),
        low=_skew.get("low_count_threshold", 10),
    log:
        os.path.join("logs", "pool_skew.log"),
    shell:
        """
        python {params.script} \
          --counts {input.counts} \
          {params.design} \
          --id-column {params.id_col} \
          {params.subpool} \
          --low-count-threshold {params.low} \
          --out {params.outbase} \
          > {log} 2>&1
        cat {log}
        """
