# in config/my_skew.yaml:
#
#   skew:
#     enabled: true
#     only: true
#     fastq_dir: data/fastq
#     mapping_fasta: results/05_CombinePools/pool.fa
#     design: results/05_CombinePools/pool.design.txt
#     subpool_column: subpool

snakemake --configfile config/my_skew.yaml --cores 4 skew

# skew ratio = 90th percentile count / 10th percentile count,
# one row per subpool. Below ~10 is the usual rule of thumb.
cat results/06_PoolSkew/pool.skew.tsv
