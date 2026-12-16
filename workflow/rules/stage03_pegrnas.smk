###############################################################################
## Stage 03 - design pegRNAs for every edit in the edits table.
##
## Every design parameter is passed explicitly on the command line. None are
## left to the script defaults: the defaults have changed between copies of
## this code in the past, and a silent change
## there would silently change the designed pegRNAs.
###############################################################################

import os
import re

OUT3 = os.path.join(RESULTS, "03_DesignPrimeEditor")

## Ordered list of (name, params). One entry unless `pegrna: designs:` is set;
## the published PPIF pool used three (RT30, RT50, RT50-Lenient) -- see
## pegrna_designs() in common.smk.
PEG_DESIGNS = pegrna_designs(config)
PEG_PARAMS = dict(PEG_DESIGNS)
PEG_NAMES = [n for n, _ in PEG_DESIGNS]


def _p(name, key, default=None):
    """Parameter `key` for design `name`, required unless a default is given."""
    params = PEG_PARAMS[name]
    if key in params:
        return params[key]
    if default is None:
        raise WorkflowError(
            "pegrna design {!r} is missing required parameter {!r}".format(
                name, key))
    return default


## Each design draws from either the strict guide set (specificity-filtered,
## the default) or the lenient one (all candidates, unscored).
_GUIDE_TABLES = {
    "strict": os.path.join(RESULTS, "02_GuideDesign", "designGuides.txt"),
    "lenient": os.path.join(RESULTS, "02_GuideDesign", "designGuides.lenient.txt"),
}


def _guides_for(name):
    which = str(PEG_PARAMS[name].get("guides", "strict"))
    if which not in _GUIDE_TABLES:
        raise WorkflowError(
            "pegrna design {!r}: guides must be 'strict' or 'lenient', "
            "got {!r}".format(name, which))
    return _GUIDE_TABLES[which]


wildcard_constraints:
    design="|".join(re.escape(n) for n in PEG_NAMES),


rule design_pegrnas:
    input:
        edits=config["edits"],
        guides=lambda w: _guides_for(w.design),
        fasta=config["references"]["genome_fasta"],
        vectors=lambda w: _p(w.design, "vector_designs"),
    output:
        full=os.path.join(OUT3, "{design}.full.tsv"),
        bed=os.path.join(OUT3, "{design}.full.bed"),
    params:
        script=os.path.join(SCRIPTS, "DesignPrimeEditor.py"),
        outbase=lambda w: os.path.join(OUT3, w.design),
        vector=lambda w: _p(w.design, "vector"),
        minPbs=lambda w: _p(w.design, "minPbsLength"),
        maxPbs=lambda w: _p(w.design, "maxPbsLength"),
        minRTPast=lambda w: _p(w.design, "minRTPastEdit"),
        maxRTPast=lambda w: _p(w.design, "maxRTPastEdit"),
        maxRT=lambda w: _p(w.design, "maxRTTemplateLength"),
        minPbsGC=lambda w: _p(w.design, "minPbsGcContent"),
        minRTGC=lambda w: _p(w.design, "minRTGcContent"),
        maxUU=lambda w: _p(w.design, "maxUUcount"),
        minPE3=lambda w: _p(w.design, "minPE3NickDistance", 50),
        maxPE3=lambda w: _p(w.design, "maxPE3NickDistance", 0),
        split=lambda w: flag(PEG_PARAMS[w.design], "splitOutputByRegion",
                             "--splitOutputByRegion"),
        ignore=lambda w: flag(PEG_PARAMS[w.design], "ignoreRegions",
                              "--ignoreRegions"),
    log:
        os.path.join("logs", "design_pegrnas.{design}.log"),
    shell:
        """
        python {params.script} \
          --edits {input.edits} \
          --guides {input.guides} \
          --fasta {input.fasta} \
          --outfile {params.outbase} \
          --vectorDesigns {input.vectors} \
          --vector {params.vector} \
          --minPbsLength={params.minPbs} --maxPbsLength={params.maxPbs} \
          --minRTPastEdit={params.minRTPast} --maxRTPastEdit={params.maxRTPast} \
          --maxRTTemplateLength {params.maxRT} \
          --minPbsGcContent {params.minPbsGC} --minRTGcContent {params.minRTGC} \
          --maxUUcount {params.maxUU} \
          --minPE3NickDistance {params.minPE3} --maxPE3NickDistance {params.maxPE3} \
          {params.split} {params.ignore} \
          > {log} 2>&1
        """


rule design_pegrnas_core:
    ## Readable projection of <design>.full.tsv. Additive: the full table is
    ## untouched, because it is the record the regression test compares.
    input:
        full=os.path.join(OUT3, "{design}.full.tsv"),
    output:
        core=os.path.join(OUT3, "{design}.core.tsv"),
    params:
        script=os.path.join(SCRIPTS, "CoreColumns.py"),
    log:
        os.path.join("logs", "design_pegrnas_core.{design}.log"),
    shell:
        "python {params.script} --in {input.full} --out {output.core} > {log} 2>&1"
