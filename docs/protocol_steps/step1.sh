# clone repository, build and activate env
git clone https://github.com/EngreitzLab/pegRNA-design-pipeline.git
cd pegRNA-design-pipeline
# on Apple Silicon, prefix the next line with CONDA_SUBDIR=osx-64
conda env create -f workflow/envs/pegrna-design.yml
conda activate pegrna-design

# fetch the genome. --test-chr10 gets chr10 only (41 MB), which is all the
# PPIF example needs; drop it to fetch the whole of hg19 (900 MB).
./scripts/download_references.sh hg19 --test-chr10

# the off-target index is too large to script: download hg19.CRISPR.bit
# from https://drive.google.com/file/d/1F9PSUzf2DRqZTeJGTpMKV17kOWkczW-3/view?usp=drive_link
# and put it under reference/hg19
ls reference/hg19/hg19.CRISPR.bit

# check the install: redesigns the PPIF pegRNAs and compares them to the
# published output
./tests/run_regression.sh reference/hg19/chr10.fa

# start a config for this project
cp config/config.yaml config/my_project.yaml
