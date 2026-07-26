# Pairwise relatedness analysis

Computes pairwise relatedness among genotyped individuals with the
[`related`](https://github.com/timothyfrasier/related) package (Wang's
COANCESTRY estimators) and runs a simulation to compare how the seven
estimators perform on this dataset.

- Input: `old_and_new_loci_genotype.csv`
- Script: `script.R`
- Output: `simulation_boxplots.png`, `density_plot.png`, and the in-memory
  `rel_est` table of per-dyad estimates.

## Requirements

R with `tidyverse`, `ggplot2`, and `related`. `related` is not on CRAN
anymore and its stock source has a crashing bug (see below), so install the
patched build bundled here:

```r
# tidyverse + ggplot2 from CRAN (or the system package manager)
install.packages(c("tidyverse", "ggplot2"))

# patched related (needs a C and Fortran toolchain: gcc + gfortran)
R CMD INSTALL related_1.0_patched.tar.gz
```

Then just run `script.R` from RStudio or `Rscript script.R`. It sets its
working directory to its own location, so the CSV is found regardless of
where R is launched from.

## The "crashes above ~45 samples" bug

The symptom was a data-size-dependent failure, but it was **not** a limit of
the compiled backend (that handles 112+ individuals without issue) and not a
library-compatibility problem.

The original script built allele frequencies from one sub-population (wild-born
tole adults) and then computed relatedness for a different focal set.
`coancestry()` requires every allele present in the focal genotypes to have a
frequency in that reference table. Focal individuals carrying a **private
allele** absent from the reference make it abort with:

```
allele.freqs must have a frequency for each allele in data
```

This is probabilistic, not a hard cap: the more individuals you analyze, the
near-certain it becomes that one carries an allele the reference never sampled
— hence the apparent "~45 sample" threshold.

### Fix

Allele frequencies are now derived from the set actually being analyzed
(`study_bats$freqs`), so every allele has a frequency by construction, for any
sample size. This also matches the study's goal — comparing relatedness
estimators on a given dataset — rather than modelling a specific reference
population.

To analyze a different set of individuals, change the `filter(...)` that
defines `study_bats`.

A separate syntax bug was also fixed: the simulation's `coancestry(...)` call
had a trailing comma, which is a hard error in R.

## The `related` package crash at small simulation counts

The `familysim()` C code (`src/family_sim.c`) has a heap buffer overflow. Its
output-matrix column-pointer array is allocated with `new_ninds2` (= 8 × the
simulated count) entries but indexed up to `2 * nloci`, so it writes out of
bounds whenever `8 * count < 2 * nloci` — i.e. whenever the simulation count is
small relative to the number of loci. With this dataset (35 loci) any count
below 9 corrupts the heap and segfaults R (`malloc(): corrupted top size`).

The default count of 100 is safe, but lowering it for a quick trial run would
crash. `related_1.0_patched.tar.gz` fixes the one line:

```c
// src/family_sim.c, in family_sim()
- sim_cols = (int**) R_alloc(new_ninds2, sizeof(int*));
+ sim_cols = (int**) R_alloc(2*nloci, sizeof(int*));
```

## Runtime

The estimator-comparison simulation uses the two maximum-likelihood estimators
(`trioml`, `dyadml`), which are slow. At the default of 100 simulated
individuals it can take a few hours. Lower the `100` values in the simulation
block for a quick trial run.
