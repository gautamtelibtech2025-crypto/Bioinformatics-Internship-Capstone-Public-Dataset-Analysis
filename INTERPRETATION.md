# Interpretation of GSE19804

## Question

Which probe-level expression signals differ between lung tumor and paired adjacent-normal tissue in the 60 patient pairs of [GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804)? The study describes a cohort of non-smoking women in Taiwan. The GEO sample titles provide matched `T` and `N` IDs; the analysis checks all 60 pairs before testing.

## What the analysis found

The saved run tested **54,675 probes**. After Benjamini–Hochberg correction across all probes, **28,467** had q < 0.05. Of these, **1,960** also had an absolute mean paired log2 difference of at least 1: **591 higher** and **1,369 lower** in tumor. These are counts of **probes, not unique genes or independent discoveries**. The size threshold is a descriptive screen; the multiple-testing decision uses q < 0.05.

Examples from the ranked output (negative means lower tumor signal):

| Probe ID | GPL570 gene symbol | Mean paired log2 difference | BH q-value | Reading |
| --- | --- | ---: | ---: | --- |
| `215918_s_at` | SPTBN1 | −2.509 | 1.38 × 10⁻²³ | Lower tumor signal |
| `217046_s_at` | AGER | −3.463 | 1.72 × 10⁻²³ | Lower tumor signal |
| `206209_s_at` | CA4 | −3.869 | 7.49 × 10⁻²³ | Lower tumor signal |
| `217771_at` | GOLM1 | +2.069 | 7.27 × 10⁻²² | Higher tumor signal |

These rows come from `results/top_20_probes.csv`. The table describes measured array signals and the saved [GPL570 annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570). Other probes can map to the same gene. A second probe in the table maps to CA4 and also has a negative difference, but it is not an independent patient cohort or an independent validation.

## How much confidence to place in it

The paired comparison is useful for finding **within-cohort associations**. Tumor and adjacent-normal samples come from the same patient, so stable patient traits are held together by the design. The small adjusted q-values support differences in processed array signal under the test assumptions. They do not establish that any gene causes cancer or that a probe is a clinically useful biomarker.

The main limitations and possible confounders are:

- **Tissue mixture:** bulk tumor and adjacent lung contain different proportions of cancer, epithelial, immune, stromal, and other cells. A signal change may reflect cell composition rather than a change within the same cell type.
- **Adjacent tissue is not a healthy population control:** local disease effects can influence it. The result is specific to tumor versus adjacent-normal tissue in this study.
- **Cohort and stage:** the study focuses on non-smoking women from Taiwan, and tumor stages vary in the sample metadata. Results should not be generalized to other populations, smoking histories, or stages without new data. The matrix does not provide detailed per-sample smoking verification or all clinical covariates for adjustment.
- **Technical factors:** this reanalysis uses the deposited log2 RMA data and cannot independently assess CEL-file quality, batch effects, or normalization choices from the matrix alone.
- **Probe annotation:** GPL570 contains multiple probes per gene, and the supplied gene mapping is an August 2016 snapshot. In this run, **11,771 probes** had no single unambiguous gene symbol. The tests and FDR correction are at the probe level, not at the gene level.
- **Statistical assumptions:** the paired t-test assumes that patient-level differences for each probe are reasonably modeled for a mean test. The probes are correlated, and BH controls expected false-discovery proportion under its assumptions; q < 0.05 is not a 5% probability that each individual finding is false. No independent replication cohort was analyzed here.

**Next step for a biological claim:** check raw-array quality and batch metadata, validate probe-to-gene mappings, and test selected genes in an independent cohort or with another assay. This repository presents an exploratory analysis and its complete per-probe results.
