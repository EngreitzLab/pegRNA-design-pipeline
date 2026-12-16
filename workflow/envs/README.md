# Environments

## `pegrna-design.yml`

The environment for the whole pipeline (stages 02–06).

```bash
conda env create -f workflow/envs/pegrna-design.yml
conda activate pegrna-design
```

### Regenerating the lockfile

`pegrna-design.lock.txt` pins exact builds so an install can be reproduced
precisely. Regenerate it after any change to the `.yml`:

```bash
conda activate pegrna-design
conda list --explicit > workflow/envs/pegrna-design.lock.txt
```

Install from it with:

```bash
conda create --name pegrna-design --file workflow/envs/pegrna-design.lock.txt
```

Note that `conda list --explicit` lockfiles are **platform-specific**
(`linux-64` here). For a cross-platform lock use
[conda-lock](https://github.com/conda/conda-lock):

```bash
conda-lock lock -f workflow/envs/pegrna-design.yml -p linux-64 -p osx-64
```

### After changing any pin, re-run the regression test

```bash
./tests/run_regression.sh
```

This is not a formality. Three of the pins exist because the design scripts
call APIs that were removed in later releases, and one of them
(`biopython<1.80`) guards against a change that would alter results **silently**
rather than crashing — `Bio.SeqUtils.GC` returned a percentage, its replacement
`gc_fraction` returns a fraction, so a naive migration makes every GC filter
pass.
