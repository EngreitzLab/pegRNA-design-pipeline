# in config/my_project.yaml:
#
#   regions: PPIF.guideRegions.bed
#   edits:   PPIF.tile5.edits.txt
#
#   pegrna:
#     vector: pegRNAsgOptiGibsonOrigScaffold
#     vector_designs: resources/CloningDesigns.txt
#     minPbsLength: 11            # primer binding site
#     maxPbsLength: 11
#     minPbsGcContent: 30
#     minRTPastEdit: 10           # reverse transcriptase template
#     maxRTPastEdit: 10
#     maxRTTemplateLength: 30
#     minRTGcContent: 30
#     maxUUcount: 4               # Pol III termination risk
#     ignoreRegions: true

# dry run first: prints the jobs without running them
snakemake --configfile config/my_project.yaml -n

# design and score the spacers, then build the pegRNAs
snakemake --configfile config/my_project.yaml --cores 8 pegrnas
