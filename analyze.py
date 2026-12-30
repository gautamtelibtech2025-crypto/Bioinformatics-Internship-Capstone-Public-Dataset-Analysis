"""Paired differential-expression analysis of public GEO series GSE19804."""

import csv
import gzip
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


# Analysis parameters and paths are collected here.
PROJECT_DIR = Path(__file__).resolve().parent
SERIES_MATRIX = PROJECT_DIR / "data" / "GSE19804_series_matrix.txt.gz"
PLATFORM_ANNOTATION = PROJECT_DIR / "data" / "GPL570.annot.gz"
OUTPUT_DIR = PROJECT_DIR / "results"
EXPECTED_PAIRS = 60
FDR_ALPHA = 0.05
DESCRIPTIVE_LOG2_DIFFERENCE = 1.0
TOP_HITS = 20


def bh_adjust(p_values):
    """Benjamini-Hochberg adjusted p-values across all tested probes."""
    p_values = np.asarray(p_values, dtype=float)
    if p_values.ndim != 1 or not np.all(np.isfinite(p_values)):
        raise ValueError("p-values must be a finite one-dimensional array")
    if np.any((p_values < 0) | (p_values > 1)):
        raise ValueError("p-values must lie between 0 and 1")
    if len(p_values) == 0:
        return p_values.copy()
    order = np.argsort(p_values, kind="stable")
    ranks = np.arange(1, len(p_values) + 1)
    adjusted = p_values[order] * len(p_values) / ranks
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def metadata_rows(matrix_path):
    """Read sample metadata from GEO's compressed series matrix header."""
    wanted = {"!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1"}
    fields = {key: [] for key in wanted}
    with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            row = next(csv.reader([line], delimiter="\t"))
            if row and row[0] in wanted:
                fields[row[0]].append(row[1:])
        else:
            raise ValueError("GEO matrix has no expression table")
    if len(fields["!Sample_title"]) != 1 or len(fields["!Sample_geo_accession"]) != 1:
        raise ValueError("Expected one title and accession row in GEO metadata")
    titles = fields["!Sample_title"][0]
    accessions = fields["!Sample_geo_accession"][0]
    if len(titles) != len(accessions) or len(titles) != 2 * EXPECTED_PAIRS:
        raise ValueError("Unexpected sample count in GEO metadata")

    characteristics = [{} for _ in titles]
    for values in fields["!Sample_characteristics_ch1"]:
        if len(values) != len(titles):
            raise ValueError("Misaligned GEO sample characteristics")
        for index, value in enumerate(values):
            key, separator, item = value.partition(":")
            if separator:
                characteristics[index][key.strip().lower()] = item.strip()

    rows = []
    for index, (title, accession) in enumerate(zip(titles, accessions)):
        match = re.fullmatch(r"Lung (Cancer|Normal) (\d+)([TN])", title)
        if not match:
            raise ValueError(f"Unexpected sample title: {title}")
        group, pair_id, suffix = match.groups()
        condition = "tumor" if group == "Cancer" else "adjacent_normal"
        if (condition == "tumor" and suffix != "T") or (condition == "adjacent_normal" and suffix != "N"):
            raise ValueError(f"Title and condition disagree: {title}")
        record = characteristics[index]
        expected_tissue = "lung cancer" if condition == "tumor" else "paired normal adjacent"
        if record.get("tissue") != expected_tissue or record.get("gender") != "female":
            raise ValueError(f"Unexpected tissue or gender metadata for {accession}")
        rows.append({
            "pair_id": pair_id,
            "condition": condition,
            "gsm_accession": accession,
            "sample_title": title,
            "age": record.get("age", ""),
            "gender": record.get("gender", ""),
            "stage": record.get("stage", ""),
        })
    manifest = pd.DataFrame(rows)
    if manifest["gsm_accession"].duplicated().any():
        raise ValueError("Duplicate GSM accession")
    paired = manifest.groupby(["pair_id", "condition"]).size().unstack(fill_value=0)
    if len(paired) != EXPECTED_PAIRS or not (paired == 1).all().all():
        raise ValueError("Each patient must have one tumor and one adjacent-normal sample")
    for _, group in manifest.groupby("pair_id"):
        if group["age"].nunique() != 1:
            raise ValueError(f"Age differs within pair {group.iloc[0]['pair_id']}")
    return manifest


def read_expression(matrix_path, manifest):
    """Load GEO's log2 RMA probe matrix and verify sample alignment."""
    with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        else:
            raise ValueError("GEO matrix has no expression table")
        expression = pd.read_csv(handle, sep="\t", comment="!", index_col=0)
    if expression.columns.tolist() != manifest["gsm_accession"].tolist():
        raise ValueError("Expression columns do not match sample metadata")
    if expression.index.has_duplicates or expression.empty:
        raise ValueError("Duplicate or missing probe IDs")
    values = expression.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Expression matrix contains missing or non-finite values")
    return expression


def read_annotation(path):
    """Read the accompanying GPL570 probe-to-gene annotation snapshot."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                break
        else:
            raise ValueError("GPL570 annotation has no platform table")
        annotation = pd.read_csv(
            handle, sep="\t", comment="!", usecols=["ID", "Gene symbol", "Gene title"],
            dtype=str, low_memory=False,
        )
    if annotation["ID"].duplicated().any():
        raise ValueError("Duplicate probe IDs in platform annotation")
    return annotation.set_index("ID")


def analyze(expression, manifest, annotation):
    """Run a paired t-test per probe, then correct all p-values with BH."""
    tumor = manifest.loc[manifest["condition"] == "tumor"].set_index("pair_id")
    normal = manifest.loc[manifest["condition"] == "adjacent_normal"].set_index("pair_id")
    pair_ids = sorted(tumor.index, key=int)
    tumor_values = expression[tumor.loc[pair_ids, "gsm_accession"].tolist()].to_numpy()
    normal_values = expression[normal.loc[pair_ids, "gsm_accession"].tolist()].to_numpy()
    differences = tumor_values - normal_values
    test = stats.ttest_1samp(differences, popmean=0, axis=1)
    p_values = np.asarray(test.pvalue)
    invalid_count = int((~np.isfinite(p_values)).sum())
    # A constant or otherwise untestable probe cannot be called significant.
    p_values = np.where(np.isfinite(p_values), p_values, 1.0)
    q_values = bh_adjust(p_values)
    results = pd.DataFrame({
        "probe_id": expression.index.astype(str),
        "mean_paired_log2_difference": differences.mean(axis=1),
        "p_value": p_values,
        "bh_q_value": q_values,
    })
    results = results.join(annotation, on="probe_id")
    results = results.rename(columns={"Gene symbol": "gene_symbol", "Gene title": "gene_title"})
    results["gene_symbol"] = results["gene_symbol"].fillna("")
    results["gene_title"] = results["gene_title"].fillna("")
    results["fdr_significant"] = results["bh_q_value"] < FDR_ALPHA
    results["large_descriptive_change"] = results["mean_paired_log2_difference"].abs() >= DESCRIPTIVE_LOG2_DIFFERENCE
    results = results.sort_values(
        ["bh_q_value", "p_value", "probe_id"], kind="stable"
    ).reset_index(drop=True)
    return results, invalid_count


def save_plot(results, destination):
    x = results["mean_paired_log2_difference"].to_numpy()
    q = results["bh_q_value"].to_numpy()
    y = -np.log10(np.maximum(q, np.finfo(float).tiny))
    selected = (q < FDR_ALPHA) & (np.abs(x) >= DESCRIPTIVE_LOG2_DIFFERENCE)
    fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
    ax.scatter(x[~selected], y[~selected], s=4, alpha=0.28, color="#7d8994",
               label="Other probes", rasterized=True)
    ax.scatter(x[selected], y[selected], s=5, alpha=0.45, color="#a84845",
               label="q < 0.05 and |difference| ≥ 1", rasterized=True)
    ax.axhline(-np.log10(FDR_ALPHA), color="black", linestyle="--", linewidth=0.8)
    ax.axvline(-DESCRIPTIVE_LOG2_DIFFERENCE, color="black", linestyle=":", linewidth=0.8)
    ax.axvline(DESCRIPTIVE_LOG2_DIFFERENCE, color="black", linestyle=":", linewidth=0.8)
    ax.set(xlabel="Mean paired log2 difference (tumor − adjacent normal)",
           ylabel="−log10(BH adjusted p-value)",
           title="GSE19804: paired probe-level comparison")
    ax.legend(loc="upper right", frameon=False, markerscale=2)
    fig.savefig(destination, dpi=180)
    plt.close(fig)


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = metadata_rows(SERIES_MATRIX)
    expression = read_expression(SERIES_MATRIX, manifest)
    annotation = read_annotation(PLATFORM_ANNOTATION)
    manifest.to_csv(OUTPUT_DIR / "sample_manifest.csv", index=False)
    results, invalid_count = analyze(expression, manifest, annotation)
    results.to_csv(OUTPUT_DIR / "all_probe_results.csv", index=False, float_format="%.10g")
    results.head(TOP_HITS).to_csv(OUTPUT_DIR / "top_20_probes.csv", index=False, float_format="%.10g")
    save_plot(results, OUTPUT_DIR / "volcano.png")
    significant = results["fdr_significant"]
    large = significant & results["large_descriptive_change"]
    summary = {
        "dataset": "GSE19804",
        "platform": "GPL570",
        "pairs": int(manifest["pair_id"].nunique()),
        "samples": int(len(manifest)),
        "probes_tested": int(len(results)),
        "untestable_probes_assigned_p_1": invalid_count,
        "fdr_alpha": FDR_ALPHA,
        "descriptive_abs_log2_difference": DESCRIPTIVE_LOG2_DIFFERENCE,
        "fdr_significant_probes": int(significant.sum()),
        "fdr_significant_with_large_difference": int(large.sum()),
        "higher_in_tumor_with_large_difference": int((large & (results["mean_paired_log2_difference"] > 0)).sum()),
        "lower_in_tumor_with_large_difference": int((large & (results["mean_paired_log2_difference"] < 0)).sum()),
        "probes_without_single_gene_symbol": int((results["gene_symbol"].eq("") | results["gene_symbol"].str.contains("///", regex=False)).sum()),
    }
    (OUTPUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
