###############################################################################
## Stage 05 - combine subpools into a single oligo order.
##
## The pools config table lists one row per subpool:
##   subpool / pool / DesignFile / Multiply / FwdPrimer / RevPrimer
## DesignFile normally points at a stage-04 output.
###############################################################################

import os

OUT5 = os.path.join(RESULTS, "05_CombinePools")
_pools = config.get("pools", {})


rule normalize_pools_config:
    ## These tables are routinely edited in Excel on a Mac and arrive with CR
    ## line endings, which silently break the parser. Normalize a copy rather
    ## than mutating the user's file in place (the old pipeline ran `dos2unix`
    ## directly on the input).
    input:
        _pools.get("config", "config/CombinePoolsConfig.txt"),
    output:
        temp(os.path.join(OUT5, "CombinePoolsConfig.normalized.txt")),
    shell:
        "mkdir -p $(dirname {output}) && tr '\\r' '\\n' < {input} | awk 'NF' > {output}"


rule combine_pools:
    input:
        config=os.path.join(OUT5, "CombinePoolsConfig.normalized.txt"),
    output:
        ## The file you actually send to the synthesis vendor:
        order=os.path.join(OUT5, "pool.SequencesToOrder.txt"),
        full=os.path.join(OUT5, "pool.full.txt"),
        design=os.path.join(OUT5, "pool.design.txt"),
        primers=os.path.join(OUT5, "pool.primersToOrder.txt"),
        subpools=os.path.join(OUT5, "pool.subpools.txt"),
        fasta=os.path.join(OUT5, "pool.fa"),
    params:
        script=os.path.join(SCRIPTS, "CombineGuidePools.py"),
        outbase=os.path.join(OUT5, "pool"),
        fill=_pools.get("fill_to_oligo_pool_size", -1),
        rc=lambda w: flag(_pools, "include_reverse_complements",
                          "--includeReverseComplements"),
    log:
        os.path.join("logs", "combine_pools.log"),
    shell:
        """
        python {params.script} \
          --config {input.config} \
          --outbase {params.outbase} \
          --fillToOligoPoolSize {params.fill} \
          {params.rc} \
          > {log} 2>&1
        """
