# Use in forensic laboratories

This page lists the methods relevant to casework, the references they are
tested against, and the measured coverage of their intervals.

## Scope

crimlab reads measurement files, computes statistics, and seals the files of a
case with a digital signature. Custody of physical items, case management and
the interpretation of results are outside its scope.

ISO/IEC 17025 applies to laboratories, not to software. A laboratory validates
the methods it uses under its own procedures. No laboratory validation of
crimlab has been published.

## Files and seals

`ingcsv()`, `ingjdx()` and `odtab()` record the SHA-256 of the bytes they read.
`custseal()` signs a list of every file in a folder, and `custchk()` reports any
file that was changed, added or removed.

Signatures use ML-DSA-65 (FIPS 204), through the package noqtis or, where it is
not installed, rmoriebricklayer.

- The secret key is kept outside the folder.
- The public key is given to the verifier separately from the folder.
- A seal carries no proof of time. Both packages support timestamps from an
  external authority.
- A sealed folder is not modified. Later work goes into a new folder that names
  the earlier one in `inputs`.

## Methods

| function | tested against | not suitable for |
|---|---|---|
| `dtamet()` | lme4; numerical integration of the likelihood; *Handbook of Forensic Statistics*, eq. 21.12-21.15 | a single study; studies that are not independent |
| `pmeta()` | metafor | effects on different scales |
| `rcalib()` | `glm()` and `isoreg()` | scores outside the fitted range; a population with another prevalence |
| `svypci()` | survey | samples without a known design |
| `smlci()` | the published formulas | dependent or clustered counts |
| `ingjdx()` | readJDX, 127 files | peak assignments; two-dimensional data |

The tests are in `tests/testthat/`. `dev/jdxref.R` runs the comparison with
readJDX.

## Coverage of nominal 95% intervals

| function | setting | coverage |
|---|---|---|
| `smlci()`, Clopper-Pearson | n = 10, all proportions, exact | mean 0.984, minimum 0.961 |
| `smlci()`, Wilson | n = 10, all proportions, exact | mean 0.954, minimum 0.860 |
| `svypci()`, beta | 25 clusters of 8, proportion 0.03 | 0.952 |
| `svypci()`, Wald | 25 clusters of 8, proportion 0.03 | 0.898 |
| `pmeta()`, fixed effect | 5 studies, between-study sd 0.1 | 0.688 |
| `pmeta()`, DerSimonian-Laird | 5 studies, between-study sd 0.1 | 0.880 |
| `pmeta()`, DerSimonian-Laird | 20 studies, between-study sd 0.1 | 0.930 |
| `dtamet()`, `"ml"`, LR+ | 5 studies; 10 studies | 0.934; 0.933 |
| `dtamet()`, `"ml"`, LR- | 5 studies; 10 studies | 0.886; 0.913 |
| `dtamet()`, `"np"`, LR+ | 5 studies; 10 studies | 0.860; 0.883 |

For `dtamet()` the logits of sensitivity and specificity vary between studies
with standard deviation 0.4. The values are computed by `dev/ercov.R` and
`dev/dtcov.R`.

The fixed-effect interval of `pmeta()` assumes that the studies share one
effect. With five studies, no interval in the table that allows for variation
between studies reaches its nominal level.
