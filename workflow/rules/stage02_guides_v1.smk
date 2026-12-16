###############################################################################
## Stage 02 (v1) - design and score gRNA spacers with CRISPRDesigner.jar
##
## Adapted from EngreitzLab/CRISPRDesigner @ 6254eaa, restructured to read the
## nested config used here and to resolve the jar relative to the workflow
## rather than the current working directory.
##
## Scoring: MIT specificity score (0-100) from the off-target bitfile.
###############################################################################

import os
import subprocess

OUT2 = os.path.join(RESULTS, "02_GuideDesign")

_refs = config["references"]
_s2 = config.get("stage02", {})
_predesigned = _refs.get("predesigned_guides") or {}

JAR = os.path.join(SCRIPTS, "CRISPRDesigner.jar")


rule v1_combine_predesigned_regions:
    input:
        regions=[e["regions"] for e in _predesigned.values()],
        genome_sizes=_refs["genome_sizes"],
    output:
        temp(os.path.join(OUT2, "predesignedGuideRegions.bed")),
    shell:
        ## `cat` with no arguments would hang waiting on stdin, so guard on the
        ## empty case (no pre-designed guide sets configured).
        """
        if [ -n "{input.regions}" ]; then
            cat {input.regions} | bedtools sort -i stdin -faidx {input.genome_sizes} > {output}
        else
            : > {output}
        fi
        """


rule v1_get_predesigned_guides:
    input:
        guides=[e["guides"] for e in _predesigned.values()],
        regions=config["regions"],
        genome_sizes=_refs["genome_sizes"],
    output:
        temp(os.path.join(OUT2, "filteredGuides.predesigned.bed")),
    shell:
        """
        if [ -n "{input.guides}" ]; then
            cat {input.guides} \
              | awk -v OFS=$'\\t' '{{ $14="FILLER"; print $0 }}' \
              | bedtools sort -i stdin -faidx {input.genome_sizes} \
              | uniq \
              | bedtools intersect -a stdin -b {input.regions} -wa -wb \
              | cut -f 1-13,18 > {output}
        else
            : > {output}
        fi
        """


rule v1_subtract_predesigned_regions:
    ## Shrink already-designed regions by 22 bp (a spacer+PAM) before subtracting,
    ## so spacers straddling the boundary are still designed.
    input:
        predesigned=os.path.join(OUT2, "predesignedGuideRegions.bed"),
        regions=config["regions"],
        genome_sizes=_refs["genome_sizes"],
    output:
        temp(os.path.join(OUT2, "newRegions.bed")),
    shell:
        "bedtools slop -i {input.predesigned} -b -22 -g {input.genome_sizes} | "
        "bedtools sort -i stdin -faidx {input.genome_sizes} | "
        "bedtools subtract -a {input.regions} -b stdin -g {input.genome_sizes} | "
        "bedtools sort -i stdin -faidx {input.genome_sizes} | "
        "bedtools merge -i stdin > {output}"


rule v1_find_all_guides:
    ## Enumerate every NGG-PAM spacer in the target regions (no scoring yet).
    input:
        regions=os.path.join(OUT2, "newRegions.bed"),
        genome_fasta=_refs["genome_fasta"],
        off_target_bits=_refs["off_target_bits"],
    output:
        os.path.join(OUT2, "allGuides.bed"),
    params:
        mem=_s2.get("java_memory", "14g"),
        outdir=OUT2,
        jar=JAR,
    log:
        os.path.join("logs", "v1_find_all_guides.log"),
    run:
        command = (
            "java -Xmx{mem} -jar {jar} TARGETS={regions} OUTPUT_DIR={outdir}/ "
            "GENOME_FASTA={fasta} LENIENT=false OFF_TARGETS={bits} "
            "SKIP_PAIRING=true DIVIDE_AND_CONQUER=false SKIP_SCORING=true"
        ).format(mem=params.mem, jar=params.jar, regions=input.regions,
                 outdir=params.outdir, fasta=input.genome_fasta,
                 bits=input.off_target_bits)
        try:
            out = subprocess.check_output(command, shell=True, stderr=subprocess.STDOUT)
        except subprocess.CalledProcessError as exc:
            ## Known upstream quirk: with SKIP_SCORING=true the Java tool always
            ## throws while trying to write filteredGuides.bed, after allGuides.bed
            ## has been written correctly. Only that failure is tolerated.
            out = exc.output or b""
            if b"filteredGuides.bed" not in out:
                raise
        with open(log[0], "wb") as fh:
            fh.write(out)
        if not os.path.exists(output[0]):
            raise WorkflowError(
                "CRISPRDesigner.jar did not produce {}. See {}".format(output[0], log[0]))


checkpoint v1_scatter_guides:
    ## Off-target scoring is the slow step; split it so it can run in parallel.
    input:
        guides=os.path.join(OUT2, "allGuides.bed"),
    output:
        scatterdir=directory(os.path.join(OUT2, "scatter")),
    params:
        n=_s2.get("split_guides", 50),
    shell:
        """
        mkdir -p {output.scatterdir}
        split --lines={params.n} -d {input.guides} {output.scatterdir}/guides.
        for file in {output.scatterdir}/guides.*; do
            mkdir -p {output.scatterdir}/dir-$(basename $file)
            mv $file {output.scatterdir}/dir-$(basename $file)/allGuides.bed
            mv {output.scatterdir}/dir-$(basename $file) $file
        done
        """


rule v1_score_guides:
    input:
        chunk=os.path.join(OUT2, "scatter", "guides.{i}"),
        regions=config["regions"],
        genome_fasta=_refs["genome_fasta"],
        off_target_bits=_refs["off_target_bits"],
    output:
        os.path.join(OUT2, "scatter", "guides.{i}", "filteredGuides.bed"),
    params:
        mem=_s2.get("java_memory", "14g"),
        jar=JAR,
    shell:
        ## SKIP_GENERATION=true reads the spacers from <chunk>/allGuides.bed;
        ## SKIP_SCORING=false runs the off-target calculation.
        """
        java -Xmx{params.mem} -jar {params.jar} \
          TARGETS=$(realpath {input.regions}) \
          OUTPUT_DIR=$(realpath {input.chunk}) \
          GENOME_FASTA=$(realpath {input.genome_fasta}) \
          LENIENT=false \
          OFF_TARGETS=$(realpath {input.off_target_bits}) \
          SKIP_PAIRING=true \
          DIVIDE_AND_CONQUER=false \
          SKIP_SCORING=false \
          SKIP_GENERATION=true
        """


def _gather_scored(wildcards):
    scatterdir = checkpoints.v1_scatter_guides.get(**wildcards).output.scatterdir
    ivals = glob_wildcards(
        os.path.join(scatterdir, "guides.{i}", "allGuides.bed")).i
    return expand(os.path.join(scatterdir, "guides.{i}", "filteredGuides.bed"), i=ivals)


rule v1_gather_guide_scores:
    input:
        _gather_scored,
    output:
        temp(os.path.join(OUT2, "filteredGuides.new.bed")),
    params:
        genome_sizes=_refs["genome_sizes"],
        regions=config["regions"],
    shell:
        """
        cat {input} \
          | awk -v OFS=$'\\t' '{{ $14="FILLER"; print $0 }}' \
          | bedtools sort -i stdin -faidx {params.genome_sizes} \
          | uniq \
          | bedtools intersect -a stdin -b {params.regions} -wa -wb \
          | cut -f 1-13,18 > {output}
        """


rule v1_combine_guides:
    input:
        new=os.path.join(OUT2, "filteredGuides.new.bed"),
        predesigned=os.path.join(OUT2, "filteredGuides.predesigned.bed"),
        genome_sizes=_refs["genome_sizes"],
    output:
        os.path.join(OUT2, "filteredGuides.bed"),
    shell:
        "cat {input.new} {input.predesigned} "
        "| bedtools sort -i stdin -faidx {input.genome_sizes} | uniq > {output}"


rule v1_lenient_guides:
    ## The "lenient" guide set: every candidate spacer, with NO specificity
    ## cutoff and NO polyT filter, scores zeroed.
    ##
    ## The published PPIF design used this as the last resort in its selection
    ## cascade, to reach edits that no well-specific spacer can serve. In the
    ## 2021 run it held 1583 spacers against 987 strict ones, and it is where
    ## the 82 TTTT-containing spacers come from. Spacers taken from here have
    ## unknown off-target behaviour by construction -- fallback only.
    ## Transcribed from the 2021 driver, log.sh lines 144-145:
    ##   echo -e "chr\tstart\t...\tSSC" > designGuides.lenient.bed
    ##   cat allGuides.bed | awk '{ print $1 "\t" ... $13 "\t" $14 "\t0" }' \
    ##     >> designGuides.lenient.bed
    ## Kept as a plain pass over allGuides.bed -- no sorting, no region
    ## intersect, no filtering -- because that is what the original did.
    input:
        guides=os.path.join(OUT2, "allGuides.bed"),
    output:
        table=os.path.join(OUT2, "designGuides.lenient.txt"),
    shell:
        """
        printf 'chr\\tstart\\tend\\tlocus\\tscore\\tstrand\\tGuideSequenceWithPAM\\tguideSet\\tSSC\\n' > {output.table}
        awk -F'\\t' -v OFS=$'\\t' \
          '{{ print $1, $2, $3, $4, $5, $6, $13, $14, 0 }}' {input.guides} \
          >> {output.table}
        """


rule v1_filter_guides:
    ## Keep guides above the MIT specificity cutoff and (optionally) drop TTTT
    ## Pol III terminators, then emit the column layout stage 03 expects.
    input:
        guides=os.path.join(OUT2, "filteredGuides.bed"),
    output:
        table=os.path.join(OUT2, "designGuides.txt"),
        bed=os.path.join(OUT2, "designGuides.bed"),
    params:
        min_score=_s2.get("min_specificity_score", 50),
        polyt=_s2.get("exclude_polyT", True),
    shell:
        """
        printf 'chr\\tstart\\tend\\tlocus\\tscore\\tstrand\\tGuideSequenceWithPAM\\tguideSet\\tSSC\\n' > {output.table}
        if [ "{params.polyt}" = "True" ]; then
            # grep -v exits 1 when it filters everything out; that is not an error here.
            grep -v TTTT {input.guides} || true
        else
            cat {input.guides}
        fi \
          | awk -v min={params.min_score} \
                '{{ if ($5 > min) print $1 "\\t" $2 "\\t" $3 "\\t" $4 "\\t" $5 "\\t" $6 "\\t" $13 "\\t" $14 "\\t0" }}' \
          >> {output.table}
        sed 1d {output.table} | cut -f 1-6 | uniq > {output.bed}
        """
