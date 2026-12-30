# Capstone: paired lung tumor expression analysis

## Biological question

**In the public GSE19804 study, which microarray probes differ in expression between a patient's lung tumor and their paired adjacent-normal lung sample?**

This is an exploratory, probe-level reanalysis of 60 pairs from women in the study described as non-smoking. It compares tissues within the same patient and controls the false discovery rate across all tested probes. Read [INTERPRETATION.md](INTERPRETATION.md) for the actual findings and their limits.

## Dataset and provenance

- [NCBI GEO GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804): 120 expression-array samples, with paired tumor and adjacent-normal tissues. The study title and design identify the cohort and pairing.
- [NCBI GEO GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570): Affymetrix Human Genome U133 Plus 2.0 platform. Its downloaded probe annotation is dated **9 August 2016**.
- A [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM494556) describes the supplied values as **log2 RMA signal intensity** and the preprocessing as RMA, median polish, and quantile normalization. This project analyzes those processed values; it does not reprocess the CEL files.

The two original compressed GEO files are committed in `data/` so the analysis runs without network access:

| File | Official download | SHA-256 |
| --- | --- | --- |
| `GSE19804_series_matrix.txt.gz` | [GEO series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19804/matrix/GSE19804_series_matrix.txt.gz) | `E96B0974243ACD941824AEAE9DB13CBFC30663B45CBD9342BB14DAD0D1372E91` |
| `GPL570.annot.gz` | [GEO platform annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz) | `D7CD44352127B1E34F3A720EBEA86093EF255A38F1612A85A2962B71BDE8F394` |

## Install and run

Install Python 3.10 or later. From a clean checkout, run:

```sh
python -m pip install -r requirements.txt
python analyze.py
python -m unittest discover -s tests -v
```

The first command installs NumPy, pandas, SciPy, and Matplotlib. The second runs the complete analysis and rewrites `results/`. The third checks the BH correction, patient pairing logic, and real sample metadata. The committed run used Python 3.14.2, NumPy 2.4.3, pandas 3.0.3, SciPy 1.18.0, and Matplotlib 3.10.8.

## Analysis method

`analyze.py` keeps its paths and thresholds at the top. It performs the following steps:

1. Read sample accessions, titles, and characteristics from the compressed GEO matrix. Derive patient IDs from matching `T` and `N` titles and require exactly one tumor and one adjacent-normal sample per patient. Check tissue labels, sex, age agreement within each pair, and expression-column order.
2. Read all **54,675** processed probe rows and reject missing or non-finite expression values. Join probe IDs to the saved GPL570 gene annotation without collapsing multiple probes per gene.
3. For each probe, calculate 60 **tumor minus adjacent-normal** differences on the log2 scale. Apply a two-sided, one-sample **paired t-test** to those differences against zero. Assign p = 1 to an untestable probe; this run had none.
4. Apply the **Benjamini–Hochberg (BH) procedure** to all 54,675 p-values. Call probes statistically significant when adjusted **q < 0.05**. Separately flag probes with absolute mean paired log2 difference **≥ 1** as a descriptive effect-size screen. This screen does not replace the adjusted p-value.
5. Save the full table, the 20 lowest-q probes, summary counts, and a volcano plot. The plot's red points pass both the q-value and descriptive effect thresholds.

The paired design accounts for stable differences between patients, including age and genetics. The statistical unit is the **patient pair**, not the array or probe. The mean paired log2 difference summarizes this processed array signal; it is not a direct measurement of protein abundance.

## Files

| File | Purpose |
| --- | --- |
| `analyze.py` | Complete reproducible analysis |
| `requirements.txt` | Python dependencies |
| `data/*.gz` | Unmodified public GEO matrix and platform annotation |
| `results/sample_manifest.csv` | Pair IDs, accessions, group labels, and sample metadata |
| `results/all_probe_results.csv` | All probe effects, raw p-values, BH q-values, and annotations |
| `results/top_20_probes.csv` | Twenty best-ranked probe rows for review |
| `results/summary.json` | Counts and thresholds from the actual run |
| `results/volcano.png` | Probe effect versus adjusted significance |
| `INTERPRETATION.md` | Biological reading, limitations, and confounders |
| `tests/test_analysis.py` | Targeted statistical and pairing tests |

The raw and processed data are supplied for review. Running `python analyze.py` from a fresh clone regenerates the result files.

![Volcano plot of paired probe differences and BH-adjusted significance](results/volcano.png)
