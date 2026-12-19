# Cost-effectiveness of cascade testing for hereditary breast and ovarian cancer in Sweden

A decision tree and Markov model in R comparing three cascade-testing strategies
for female first-degree relatives of women with a pathogenic variant linked to
hereditary breast and ovarian cancer (HBOC):

- **No testing**
- **BRCA-only** testing (BRCA1, BRCA2)
- **12-gene panel** (BRCA1, BRCA2, PALB2, TP53, CDH1, PTEN, ATM, CHEK2, RAD51C, RAD51D, BRIP1, BARD1)

The model was developed for my MSc thesis in Health Economics, Policy and
Management at Karolinska Institutet (2026) and rebuilt here in R from the
original Excel model.

## Model

**Decision tree.** Relatives come from families with one of 12 genes (prevalence
from the Swedish SWEA study) and carry the family variant with probability 0.5.
Tested carriers choose risk-reducing mastectomy (RRM), risk-reducing
salpingo-oophorectomy (RRSO), both, or enhanced surveillance (MRI and/or
mammography). Untested relatives and relatives who test negative follow routine
care.

**Markov model.** Health states: well; breast cancer years 1–5 and 6+; ovarian
cancer years 1–5 and 6+; dead (other causes, breast cancer, ovarian cancer).

- Cohort: women aged 40, followed to age 100 in 1-year cycles
- Annual cancer risks by age and gene, derived from published cumulative risks
- Mortality: Swedish life tables and age-specific relative survival
- Utilities: Swedish EQ-5D population norms with cancer and surgery decrements
- Costs in SEK (2025), discounted at 3% per year
- Healthcare and societal perspectives

The code follows the coding conventions of the [DARTH](https://darthworkgroup.com) workgroup
(transition probability array `a_P`, cohort trace `m_M`, parameter list
`l_params_all`).

## Results

Per person, discounted, healthcare perspective:

| | No testing | BRCA-only | 12-gene panel |
|---|---|---|---|
| Costs (SEK) | 149,248 | 161,208 | 169,437 |
| Life years | 24.481 | 24.562 | 24.569 |
| QALYs | 19.600 | 19.723 | 19.734 |

Incremental cost-effectiveness ratios (SEK per QALY gained):

| Comparison | Healthcare | Societal |
|---|---|---|
| BRCA-only vs no testing | 97,192 | dominant |
| 12-gene panel vs BRCA-only | 771,685 | 547,144 |

## Repository structure

```
├── 01_base_case.R                     base-case results  <- run this
├── 02_model_checks.R                  cohort traces, key numbers, comparison with Excel
├── R/
│   ├── 01_model_inputs_functions.R    load inputs; annual cancer risks, mortality, utilities
│   └── 02_decision_model_functions.R  decision tree, transition array, cohort trace,
│                                      costs and QALYs, ICERs
├── data/                              model inputs (CSV)
├── output/                            results (CSV)
└── hboc-cascade-cea.Rproj
```

Parameter values, ranges, distributions and sources are listed in
`data/parameters.csv`. Numbers in square brackets refer to the thesis reference list.

## How to run

1. Clone or download the repository.
2. Open `hboc-cascade-cea.Rproj` (or `01_base_case.R`) in RStudio.
3. Run `01_base_case.R`.

The model uses base R only. The optional full incremental analysis uses the
`dampack` package (`install.packages("dampack")`).

## Validation

`02_model_checks.R` checks that every cohort trace sums to 1, reports
key numbers per 10,000 relatives (carriers identified, surgeries, cancers,
cancer deaths), and compares all results with the original Excel model. The R
model reproduces the Excel results exactly.

## Planned

- One-way and probabilistic sensitivity analyses
- Scenario analyses (age at testing, gene panel composition)
- Extension with polygenic risk scores

## Author

Soe Wai Yan — MSc Health Economics, Policy and Management, Karolinska Institutet

## Licence

MIT
