###############################################################################
## Stage 04 - select the final pegRNA(s) for each variant.
###############################################################################

import os

OUT4 = os.path.join(RESULTS, "04_SelectPegRNAs")
_sel = config.get("select", {})


## Stage 03 may produce several designs (e.g. RT30 / RT50 / RT50-Lenient).
## They are passed as repeated -i in config order, which IS the priority
## order: the selector prefers pegRNAs from earlier files and falls back to
## later ones only for variants the earlier designs could not satisfy.
_DESIGN_FILES = [
    os.path.join(RESULTS, "03_DesignPrimeEditor", "{}.full.tsv".format(name))
    for name in PEG_NAMES
]


rule select_pegrnas:
    input:
        designs=_DESIGN_FILES,
        edits=config["edits"],
    output:
        full=os.path.join(OUT4, "Variants.full.tsv"),
    params:
        script=os.path.join(SCRIPTS, "SelectPrimeEditorGuides.py"),
        outbase=os.path.join(OUT4, "Variants"),
        ## Order matters, so build the -i list from PEG_NAMES rather than from
        ## the (sorted) input list.
        inputs=lambda w, input: " ".join("-i {}".format(f) for f in _DESIGN_FILES),
        n=_sel.get("guidesPerVariant", 1),
        choice=_sel.get("spacerChoice", "closest"),
        split=lambda w: flag(_sel, "splitOutputByRegion", "--splitOutputByRegion"),
        strict=lambda w: (
            "--strictPegRegions {}".format(_sel["strictPegRegions"])
            if _sel.get("strictPegRegions") else ""
        ),
    log:
        os.path.join("logs", "select_pegrnas.log"),
    shell:
        """
        python {params.script} \
          {params.inputs} \
          --edits {input.edits} \
          -o {params.outbase} \
          --guidesPerVariant {params.n} \
          --spacerChoice {params.choice} \
          {params.strict} {params.split} \
          > {log} 2>&1
        """


rule select_pegrnas_core:
    ## Readable projection of Variants.full.tsv. Additive: the full table is
    ## untouched, because it is the record the regression test compares.
    input:
        full=os.path.join(OUT4, "Variants.full.tsv"),
    output:
        core=os.path.join(OUT4, "Variants.core.tsv"),
    params:
        script=os.path.join(SCRIPTS, "CoreColumns.py"),
    log:
        os.path.join("logs", "select_pegrnas_core.log"),
    shell:
        "python {params.script} --in {input.full} --out {output.core} > {log} 2>&1"
