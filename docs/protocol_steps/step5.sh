# in config/my_project.yaml:
#
#   pools:
#     enabled: true
#     config: config/CombinePoolsConfig.txt
#     fill_to_oligo_pool_size: 7500     # smallest Agilent pool

snakemake --configfile config/my_project.yaml --cores 8 pools

# what you send to the synthesis vendor:
head results/05_CombinePools/pool.SequencesToOrder.txt
