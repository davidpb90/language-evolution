# Zipf's coefficient and the kernel lexicon: a 2026 re-run in R

This folder re-implements the analysis of the 2015 report
*The evolution of Zipf's coefficient and the kernel lexicon in six European
languages* (`../Report/SummaryProject.pdf`) as a modern R project, and runs it
on two releases of the Google Books 1-grams:

- **2012 release** (`20120701`, years 1800-2008): the data the report used.
  This is a replication, compared with the report and with the 2015 result
  files in `../FinalData/`.
- **2020 release** (`20200217`, years 1800-2019): an extension.

The 2015 scripts (`../Analysis/`, `../OriginalData/Scripts/`) are kept as
they were. The method here follows the **report**; where the 2015 scripts did
something else, that is listed under
[Differences from the 2015 scripts](#differences-from-the-2015-scripts), and
the stage-1 filter is run in both forms so the effect can be measured.

## Results

**Status.** Both releases are complete. Numbers below are for the 2012
release, `report` filter, unless stated otherwise; the 2020 release has
[its own section](#the-2020-release-an-extension). Figures are in
`results/figures/` (`*_{2012,2020}_{light,dark}.png`, with SVGs except for
the two dense point plots `bootstrap_alpha` and `alpha_minus`); every
number comes from a CSV in `results/`.

### What replicates

- **The 2015 data preparation is reproduced exactly.** With the
  `code2015` filter, the token total per year equals the one stored in
  `FinalData/coefPow*.Rda` in every year for German, Spanish, French and
  Italian, and in 199 of 208 years for English (the rest differ by under
  1e-7). Russian does not match: the 2015 totals are about 60% of the re-run's,
  and no subset of the `a`-`z` files reproduces them
  (`results/compare_2015_tokens.csv`). The 2015 Russian table was evidently
  built from different input; the cause is unknown.
- **The fits match the 2015 files closely.** Year by year, the `code2015`
  alpha+ correlates with the stored 2015 value at r = 0.96-0.99 for Spanish
  and Italian (`results/compare_2015_agreement.csv`). English 2000 gets the
  same kink as in 2015 (count 686,789).
- **The report's correlation table is reproduced exactly** from the 2015
  files, but only after dropping outlying German, Russian and Italian years
  (difference 18 below).
- **alpha+ rises.** Change in alpha+ from the first to the last 20 years
  (linear trend per century in brackets): English 2.03 to 2.15 (+0.063),
  Russian 2.09 to 2.18 (+0.066), Italian 1.99 to 2.07 (+0.039), Spanish 2.06
  to 2.12 (+0.036), French 2.04 to 2.06 (+0.022; it peaks around 1940 and
  falls back, the late reversal the report describes). English and Russian
  are flat until about 1900-1920 and then rise, as in the report. German is
  ill-behaved: between about 1880 and 1985 many years jump to alpha+ about 1.78
  with a much lower kink, so its overall trend is negative (-0.11 per
  century). The report removed these years.
- **The size-controlled bootstrap keeps the trends.** Median alpha+ of 100
  samples of 10^6 tokens (top 2000 words) rises in every language: English
  2.04 to 2.14, Russian 2.09 to 2.19, Italian 2.01 to 2.08, Spanish 2.07 to
  2.12, French 2.04 to 2.08, and German 2.01 to 2.09. The German jumps
  disappear, as the report says. Box widths (interquartile range) are about
  0.01.
- **The kink sits at relative frequency 3-6e-5** (median per language:
  English 5.1e-5, Spanish 5.8e-5, French 4.8e-5, German 3.9e-5, Italian
  3.9e-5, Russian 3.0e-5): the order of 1e-5 that the report gives, below
  the 1e-4 of Petersen et al. (2012).
- **The kernel has a roughly constant size of about 2000-4000 types**
  (median: Spanish 1717, English 2096, French 2132, German 2640, Italian
  2694, Russian 4070). Means are pulled up by the German jump years.
- **The kernel's share of tokens falls**, roughly linearly: English 0.81 to
  0.68, Russian 0.97 to 0.57, Italian 0.86 to 0.69, Spanish 0.80 to 0.70,
  French 0.79 to 0.74. German is again the exception (0.82 to 0.81).

### Size effects: correlation of alpha+ with types, tokens and the kink

`results/correlations.csv`, years 1800-2007, all years kept:

| Language | Report: size, r(types, tokens, kink) | 2015 files (all years) | Re-run, `code2015` | Re-run, `report` |
|---|---|---|---|---|
| English | 1958; .850 .745 .767 | .850 .745 .767 | 2109; .712 .632 .703 | 2104; .718 .633 .705 |
| German | 2230; .612 .605 .753 | -.505 -.534 .572 | 8079; -.407 -.415 .549 | 17919; -.450 -.420 .572 |
| Russian | 2528; .762 .706 .711 | .289 .282 .327 | 3975; .785 .755 .744 | 4532; .889 .874 .866 |
| Spanish | 1695; .490 .377 .537 | .490 .377 .537 | 1752; .489 .382 .516 | 1881; .468 .382 .530 |
| French | 2218; .225 .112 .260 | .225 .112 .260 | 2251; .232 .117 .296 | 2146; .288 .108 .292 |
| Italian | 2685; .708 .648 .724 | .678 .606 .668 | 2750; .694 .622 .676 | 2906; .662 .588 .679 |

(Size = mean kernel types. The 2015-files column uses the `code2015`
re-run's type counts, since the files hold none.) The pattern of the report
holds: strong correlations for English, Russian and Italian, about 0.5 for
Spanish, weak for French. German correlates negatively unless the jump
years are removed.

### Goodness of fit

KS bootstrap p-values (50 simulations, every 10th year;
`results/kernel_ks_pvalues.csv`): the kernel power law is plausible
(p >= 0.1) in 21 of 22 tested years for Russian, 19 for Italian, 17 for
Spanish, 16 for French, 11 for German and 7 for English. English, with the
most data, is rejected in most years, which is common for power laws on
very large samples. The 2015 p-values were not of this kind (difference 8).

### The xmin floor (a deviation from the report)

The report's method lets the KS distance choose xmin anywhere. With the
`report` filter, the words below the kernel (the unlimited lexicon, counts
from 50 up) are themselves close to a power law (alpha about 1.6), and there
are hundreds of thousands of them, so their KS distance can be smaller than
the kernel's. The free search then puts xmin at the bottom of the data and
calls the whole vocabulary the kernel. The re-run therefore searches the
kernel's xmin only above relative frequency 1e-6, an order of magnitude
below the kink the report found. The free fit is kept in the `*_free`
columns of `results/kernel_fits.csv`. Years in which the free search fell
below the floor (`results/kernel_floor_years_affected.csv`), 2012 release,
out of 209:

| Language | `report` filter | `code2015` filter |
|---|---|---|
| English | 77 | 32 |
| German | 118 | 10 |
| French | 5 | 0 |
| Spanish | 1 | 0 |
| Italian | 0 | 0 |
| Russian | 0 | 0 |

**Does `code2015` also jump to the bottom?** No: with the `code2015` filter
(more than 50 *books*, which removes many rare words) the free search never
reaches the bottom of the data (count 60 or less) in any language, while
with the `report` filter it does in 77 English, 30 German, 22 Russian, 5
French and 1 Spanish years (the Russian ones are early years with so few
tokens that the floor itself lies below 50, so they are not affected). That
largely explains why the 2015 fits needed no floor. Not entirely: the
`code2015` re-run still lands inside the body, below the floor, in 32
English and 10 German years, and the 2015 files have no such years, so
plfit's search of the time must also have behaved differently (for example
in which candidate xmin values it tried); this cannot be checked without
that igraph version.

**Robustness to the floor value** (`results/kernel_floor_sensitivity.csv`,
stage 3b; alpha+ of the first and last 20 years and the linear trend per
century):

| Language | floor 1e-6 | floor 3e-6 | floor 1e-5 |
|---|---|---|---|
| English | 2.03 to 2.15, +0.063 | 2.03 to 2.15, +0.067 | 2.03 to 2.15, +0.067 |
| Russian | 2.09 to 2.18, +0.067 | 2.09 to 2.18, +0.066 | 2.09 to 2.18, +0.066 |
| Italian | 1.99 to 2.07, +0.039 | 1.99 to 2.07, +0.039 | 1.99 to 2.07, +0.039 |
| Spanish | 2.06 to 2.12, +0.036 | 2.06 to 2.12, +0.035 | 2.06 to 2.12, +0.036 |
| French | 2.04 to 2.06, +0.022 | 2.04 to 2.06, +0.022 | 2.04 to 2.06, +0.022 |
| German | 2.01 to 1.93, -0.106 (39 years at the floor) | 2.01 to 2.08, +0.014 (7) | 2.01 to 2.08, +0.026 (0) |

For five languages the floor value makes no difference. For German it does:
the "jump years" with alpha+ about 1.78 are fits sitting on a 1e-6 floor,
and with a floor of 1e-5 German rises like the others (+0.026 per century),
in line with the report and with the bootstrap. The main tables keep the
1e-6 floor, so the German row in them should be read with this in mind.

### The unlimited lexicon

Stage 6 (`results/unlimited_powerlaw.csv`, `results/unlimited_segmented.csv`,
`results/summary_unlimited.csv`), 2012 release:

- **Neither power-law attempt is plausible.** Fitting a discrete power law
  to the words below the kernel, or to the words with relative frequency
  below 1e-5, gives KS bootstrap p < 0.1 in every tested year and language
  (every 20th year, 20 simulations). In 95-100% of years xmin goes to the
  bottom of the data, and alpha- varies widely between years for German,
  Russian, Italian and Spanish (10-90% range up to 1.7-3.2 for Russian).
  Median alpha-: below the kernel, English 1.59, French 1.65, Spanish 1.72,
  Italian 1.80, German 1.92, Russian 1.97; below 1e-5, about the same for
  German and 0.05-0.18 higher for the others.
  This matches the report's conclusion that the unlimited lexicon is not a
  clean power law.
- **Segmented regression** on a log-binned density gives a stable alpha-
  (median: English 1.52, French 1.56, Spanish 1.58, Italian 1.65, German
  1.72, Russian 1.75), below the 2 of the "two regimes" picture, and an
  upper slope near 2 (1.95-2.08).
- **The number of breaks matters, as the report says, but mostly for the
  upper slope.** Across 10 to 100 bins the median per-year spread of alpha-
  is 0.01-0.05 (Russian 0.09), while the spread of the upper
  slope is 0.04-0.08 for English, French, German and Italian and about 0.7-1.0
  for Spanish and Russian. The share of years where some choice of bins
  moves a slope by more than 0.1 is 0% (French), 6% (English), 26-29%
  (Italian, German), 64% (Spanish) and 69% (Russian).

### The 2020 release (an extension)

The same pipeline on the 2020 release (1800-2019, `report` filter unless
stated otherwise; all CSVs have a `corpus` column). The 2020 release is a
larger, re-scanned corpus with different book selection, so its values are
not expected to equal the 2012 ones year by year; `compare_alpha_plus`
plots 2012, 2020 and the 2015 files together.

- **alpha+ rises in five languages, as in 2012.** First to last 20 years
  (trend per century): English 2.03 to 2.13 (+0.089), Italian 1.99 to 2.06
  (+0.042), Spanish 2.05 to 2.10 (+0.040), Russian 2.12 to 2.14 (+0.034),
  French 2.03 to 2.04 (+0.016). German again falls at the 1e-6 floor (2.00
  to 1.89, -0.090, 38 years sitting on the floor) but rises with a floor of
  3e-6 or 1e-5 (+0.008, +0.014). For the other five languages the floor
  value changes the trend by at most 0.002.
- **The size-controlled bootstrap rises in all six languages:** English 2.03
  to 2.13, Italian 2.00 to 2.07, Spanish 2.05 to 2.10, Russian 2.12 to 2.15,
  French 2.04 to 2.06, German 2.02 to 2.03.
- **The kink and kernel size are close to 2012:** median kink 3-7e-5
  (English 6.7e-5, Spanish 5.3e-5, French 4.1e-5, Italian 3.7e-5, Russian
  3.6e-5, German 3.1e-5); median kernel 1661 (English) to 3229 (Russian)
  types.
- **The kernel's token share falls** in five languages: English 0.79 to
  0.69, Russian 0.96 to 0.61, Italian 0.79 to 0.70, Spanish 0.77 to 0.70,
  French 0.78 to 0.75. German rises (0.77 to 0.83), again with the floor
  caveat.
- **The power law fits the kernel more often than in 2012:** p >= 0.1 in 23
  of 23 tested years for Italian, 21 for French and Russian, 19 for English,
  18 for Spanish and 14 for German (English: 7 of 22 in 2012).
- **The free xmin search falls to the bottom of the data more often**
  (`kernel_floor_years_affected.csv`, out of 220 years, `report` filter):
  English 137, French 131, Spanish 20, German 9, Russian 25 (early years,
  not affected), Italian 0. The floor matters more for this release.
- **Correlations with corpus size are weaker than in 2012**: r(alpha+,
  types) is 0.77 for English, 0.58 Italian, 0.56 Russian, 0.56 Spanish, 0.11
  French and -0.32 German, and French correlates negatively with tokens
  (-0.22). So in the 2020 release the rise of alpha+ is even less a simple
  function of corpus growth.
- **The unlimited lexicon is again not a power law** (p < 0.1 in every
  tested year). Segmented regression gives alpha- 1.54 (English) to 1.74
  (Russian), within 0.05 of 2012, with the same sensitivity of the upper
  slope to the number of bins for Russian.

## Layout

```
r/
  R/                 functions (filters, power-law fitting, bootstrap, analysis, plots)
  scripts/           stages, numbered in the order they run
  tests/testthat/    unit tests
  results/           tidy CSVs, run.json and figures (PNG + SVG, light + dark)
  renv.lock          package versions
```

| Stage | Script | What it does |
|---|---|---|
| 1 | `scripts/01_stream_ngrams.sh` (+ `ngram_histogram.pl`) | Streams each source file (`curl \| gzip -dc \| perl`) and keeps only per-year count histograms, for both filter variants. Resumable, at most 3 streams. |
| 2 | `scripts/02_histograms.R` | Sums the per-file histograms; types and tokens per year. |
| 3 | `scripts/03_kernel.R` | Power-law fit with xmin selection per year: alpha+, the kink, kernel size and token share. |
| 3b | `scripts/03b_floor_sensitivity.R` | Refits the kernel with xmin floors of 1e-6, 3e-6 and 1e-5 of the tokens. |
| 4 | `scripts/04_ks_pvalues.R` | Clauset et al. KS bootstrap p-values for the kernel fit (every 10th year). |
| 5 | `scripts/05_bootstrap.R` | 100 samples of 10^6 tokens per year, fit on the top 2000 words. |
| 6 | `scripts/06_unlimited.R` | The three unlimited-lexicon approaches, and the segmented fit's sensitivity to the number of breaks. |
| 7 | `scripts/07_compare_2015.R` | Reads `../FinalData/*.Rda`, the report's table, and compares. |
| 8 | `scripts/08_figures.R` | All figures. |

## Running it

R 4.4 with [renv](https://rstudio.github.io/renv/):

```sh
cd r
Rscript -e 'renv::restore()'
scripts/01_stream_ngrams.sh 2012 eng ger rus spa fre ita   # hours; network bound
scripts/01_stream_ngrams.sh 2020 eng ger rus spa fre ita
for s in 02_histograms 03_kernel 03b_floor_sensitivity 04_ks_pvalues 05_bootstrap 06_unlimited 07_compare_2015 08_figures; do
  Rscript scripts/$s.R
done
Rscript tests/testthat.R
```

Aggregated data go to `$LANGEVO_DATA` (default `~/data/language-evolution`),
outside the repository. No raw n-gram file is ever written to disk. Parallel
stages use `$LANGEVO_CORES` workers (default 10). Every random step has a fixed
seed; versions and parameters are recorded in `results/run.json`.

## Method

**Filter** (two variants, computed in the same pass):

- `report`: as the report describes it. A word may contain only Unicode
  letters and combining marks (`\p{L}\p{M}`: accents, Cyrillic and so on); a
  (word, year) entry counts when it occurs at least 50 times that year. Case is
  kept ("The" and "the" are separate types), as in 2015.
- `code2015`: what `ZipfScript.sh` did: drop words matching `[0-9!_.]`, keep an
  entry when it appears in more than 50 *books* (volume count), use the match
  count, and read only the source files `a`-`z`.

Part-of-speech-tagged entries (`word_NOUN`) are removed by both variants.

**Kernel fit.** For each year, a discrete power law
P(f) proportional to f^-alpha for f >= xmin is fitted by maximum likelihood,
with xmin chosen to minimise the Kolmogorov-Smirnov distance (Clauset,
Shalizi & Newman 2009). alpha is alpha+, xmin is the kink, and the kernel
lexicon is every word with count >= xmin. The fit works on the count
histogram (value, multiplicity) instead of one entry per word, which makes it
fast enough for every year; the Hurwitz zeta normalisation uses
Euler-Maclaurin summation. xmin is searched on a log-spaced grid of 300
distinct counts, then exhaustively between the grid neighbours of the best
point. The tests check this against `poweRlaw::displ` and against an
exhaustive search.

**Goodness of fit.** The semi-parametric KS bootstrap of Clauset et al.
(section 4.1), repeating the full xmin search on each synthetic data set.
It is expensive, so it is bounded to finish in under 2 hours per corpus: it
runs on every 10th year (plus the last) with 50 simulations (p to the
nearest 0.02), split into chunks of 10 simulations run in parallel, and the
xmin search inside each simulation uses a grid of 100 counts, a zooming
local search of at most 50 points and the same 1e-6 floor. The settings are
recorded in `results/run.json`.

**Size effects.** Pearson correlation of alpha+ with types, tokens and xmin
(in tokens) over the years, per language. Then the bootstrap: per year, 100
samples of 1,000,000 tokens drawn with replacement in proportion to word
counts (Walker alias sampling via `sample.int`), and the power-law fit on the
2000 most frequent words of each sample.

**Unlimited lexicon.** (1) power-law fit to the words below the kernel; (2)
power-law fit to the words with relative frequency below 1e-5; (3) segmented
regression (Muggeo 2003, package `segmented`, one break) of the log density
on log count, from a histogram with equal-width bins in log count, repeated for
10, 15, 20, 30, 50 and 100 bins. Stage 6 is bounded to about an hour per
corpus: the two power-law fits use a grid of 100 xmin candidates with a
zooming local search of 50 and a 120-second limit per fit; their KS p-values
use 20 simulations on every 20th year, run as separate parallel jobs with a
900-second limit each. A fit or p-value that hits its limit is recorded as
`NA` with `timed_out` / `p_timed_out` set (none did for 2012).

## Differences from the 2015 scripts

Each item was checked against the 2015 source. Line numbers refer to the
files as committed in 2016.

**Data preparation (`OriginalData/Scripts/ZipfScript.sh`)**

1. *Threshold on books, not occurrences* (line 11). `awk ... if($4>50)` tests
   the fourth column of the 2012 format `ngram year match_count
   volume_count`, which is the number of **books** the word appears in that
   year. The report says a word is dropped for a year when its **count** is
   below 50. The match count (`$3`) is what goes into the table. The test is
   also `> 50` rather than `>= 50`.
2. *Narrow symbol filter* (line 11). The regular expression `[0-9\!_\.]` only
   removes words containing a digit, `!`, `_` or `.`. Apostrophes, hyphens,
   commas, `%`, quotes and other symbols stay, although the report says
   words with "symbols different from letters and accents" are removed.
   Part-of-speech-tagged entries (`word_NOUN`) do go, because of the `_`.
   Nothing is lower-cased, so "The" and "the" are separate types (the re-run
   keeps this in both variants).
3. *Only the files a-z* (line 11). The loop reads
   `googlebooks-<lang>-all-1gram-20120701-<letter>` for `a`...`z` only. The
   release also has `0`-`9`, `other`, `pos` and `punctuation`. Accented initials
   (é, ü, Cyrillic) are filed under a Latin letter, so they were read, but
   `other` (for example French words starting with œ, such as *œuvre*, *œil*)
   and `punctuation` were not. The `code2015` variant of the re-run
   reproduces this by summing only the `a`-`z` histograms.
4. *File names do not match* (lines 11 and 17). The first step writes
   `ALLger_<letter>`, the second reads `ALL_*`; the files must have been renamed
   by hand between the steps (the script was edited per language; it says
   so in line 5).
5. *Header and rows have different lengths* (line 17). The header lists the
   years 1800-2011 (`y<2012`), the rows 1800-2009 (`y<2010`), so the header has
   two more fields. `read.csv` (`Analysis/Main.R` lines 21-26) then pads every
   row: columns `X1800`...`X2009` are right, `X2010` holds the word's total,
   and `X2011` and `total` are `NA`. The analysis only used columns `2:209`
   (1800-2007), so the fits are not affected, but 2008 and 2009 were never
   analysed and the `total` column is unusable.
6. *The word is used as a printf format* (line 17: `printf w","`). A word
   containing `%` (kept by the filter, item 2) is misprinted or makes awk
   stop with an error.

**Fitting (`Analysis/Main.R`, `Analysis/SegmentedAndPowerLaw.R`, `Analysis/ZipfYears.R`)**

7. *The most frequent word is left out, in the scripts* (`Main.R` line 539
   and `ZipfYears.R` lines 359-385: `calculateCoefPow(..., init = 2, ...)`).
   `calculateCoefPow` ranks the words and keeps ranks `init` to `end`, so as
   written the top word ("the", "de", ...) is dropped from the fit and from
   the token total. The stored `coefPow*.Rda` were not made that way: their
   token row equals the re-run's `code2015` token total exactly, year by
   year (see `results/compare_2015_tokens.csv`), so they include every word.
   Neither the sign convention (`Main.R` returns `-alpha`, the files store
   `+alpha`) nor the number of rows (five, against six in
   `SegmentedAndPowerLaw.R`) matches a committed function, so the files come
   from a version of `calculateCoefPow` that is not in the repository.
8. *igraph's `power.law.fit(implementation = "plfit")`* (`Main.R` lines 65,
   107; `SegmentedAndPowerLaw.R` line 58). Word counts are integers, so plfit
   fitted a **discrete** power law, with xmin chosen by the KS distance, as the
   report says. `test` and `test2` are `KS.stat` and `KS.p`. The `KS.p` of
   that igraph version was not the Clauset et al. bootstrap p-value: igraph
   0.10.0 (2022) stopped computing it automatically because the estimate did
   not follow the 2009 paper, and R igraph 2.0.0 dropped `KS.p`. The p-values
   stored in `coefPow*.Rda` (median 0.63-0.96 per language; below 0.1 in no
   year except 17% of German years) should not be read as goodness of fit. `SegmentedAndPowerLaw.R`
   line 60 also fits the normalised frequencies (`m1`), which plfit treats as
   continuous; that value is not used in the report.
9. *Labels in `Main.R` can be shuffled* (`Main.R` lines 28-29 vs 539-548). The
   data list is ordered eng, ger, rus, spa, fre, ita, but the results are
   named ger, spa, fre, ita, eng, rus, as in `SegmentedAndPowerLaw.R` line 81.
   Run top to bottom, `coefs$eng` would hold German. The `.Rda` files are
   saved per language, so they were made another way.
10. *`total` is the KS statistic* (`Main.R` line 541). `calculateCoefPow`
    returns `c(-alpha, total, KS.stat, KS.p, xmin)`, and `total` takes row 3.
11. *Kernel size* (`Main.R` lines 730-762). `findKerLim` counts words with
    `count > xmin` (strictly greater; the fitted tail starts at `>= xmin`) and
    its first output is the share of **types** in the kernel, not of tokens.
    `kerRus` is computed from `dataSpa` (line 748), which is defined three
    lines later, so the Russian kernel size is not Russian.
12. *Cleaning before plotting* (`Main.R` lines 246-256, 556, 792, 858-863).
    The report says some "pathological data were removed". In the code this
    is: Russian 1800-1824 set to `NA` (`coefs$rus[1:25]`), and fixed
    clipping bounds per language on the segmented and bootstrap results,
    German kernel sizes above 5000 dropped.
13. *Bootstrap: top 5000 words and a regression, not top 2000 and MLE*
    (`BootstrapKernel.R` lines 54-104, `Main.R` lines 303-357). The committed
    code keeps the 5000 most frequent words and fits a line to a 30-bin
    histogram of log frequencies; it sorts the bin counts and the bin
    midpoints **separately** (lines 71-72) before regressing log midpoint on
    log count, so the slope estimates 1/(alpha - 1) (Zipf's zeta, about 1),
    not alpha+. The report describes an MLE fit to the top 2000 words, and the
    stored `Boots*.Rda` agree with the report: each sample has nine values
    (alpha 1.91-2.41, KS statistic, KS p, xmin of 48-483 tokens, four
    `NA`, sample size 10^6), which is what an igraph fit returns, not the
    regression. The code that produced the `.Rda` files is not in the
    repository.
14. *Bootstrap sampler off by one* (`bootstrapData`, `Main.R` lines 184-209).
    `findInterval(floor(runif(n, 1, total)), cumsum(counts), all.inside =
    TRUE)` gives word i the probability of word i + 1; the first word gets
    the first two words' share and the last word is never drawn. Because only
    the multiset of counts matters for the fit and the table is in awk hash
    order, the effect is negligible. The re-run draws with `sample.int(...,
    prob = counts)`.
15. *Missing early years.* The Italian bootstrap starts in 1802
    (`BootstrapKernel.R` line 120: `data_ita[4:209]`; `Main.R` lines 832-840
    drop a few more early Italian years) and `Main.R` lines 824-829 pad Russian
    1800-1817 with `NA`. In the stored files, `BootsRusian.Rda` starts in
    1830, `BootsItalian.Rda` in 1802, and `coefPowRus.Rda` has no fit for 15
    of the years 1800-1816 (too little data).
16. *Segmented regression* (`SegmentedAndPowerLaw.R` lines 85-131, `Main.R`
    lines 135-180). Two versions: `hist(log(freq), breaks = 20)` with the same
    separate sorting as item 13 and the axes swapped (log frequency regressed
    on log count), dropping the last two points, start value `psi = 7`; and
    `hist(counts, breaks = 1e6)` (linear bins) restricted to counts above
    1000, `psi = 15`. The report's remark that the result depends on the
    number of breaks is reproduced in `results/unlimited_segmented.csv`, with
log-spaced bins instead: alpha- is stable, the upper slope is not (see
[The unlimited lexicon](#the-unlimited-lexicon)).
17. *Years.* Every fit uses columns `2:209`, the years 1800-2007; the 2012
    release goes to 2008. The re-run uses 1800-2008 for 2012 and 1800-2019 for
    2020, and restricts correlations to 1800-2007 when comparing with 2015.
18. *The correlation table was computed on cleaned series.* The report's
    Table 1 correlations (tokens and kink) are reproduced to three decimals from
    `coefPow*.Rda` with `ccf(..., lag 0)` as in `ZipfYears.R` lines 415-427,
    over 1800-2007, but only after dropping outlying years for three languages:
    German alpha+ < 1.84 (34 of 208 years), Russian outside 1.91-2.20, Italian
    < 1.94 (5 years). English, Spanish and French use every year. The cut-offs
    were found by search; they are not in the committed code. With every year
    kept, German r(alpha+, tokens) is -0.53 instead of 0.605 and Russian 0.28
    instead of 0.706 (`results/correlations.csv`). The type correlations need
    type counts, which the files do not hold; with the type counts of the
    `code2015` re-run they also match the report (Spanish 0.490, Italian 0.708).


