#!/usr/bin/env python3
import argparse
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam
import yaml


DEFAULT_CONFIG: Dict = {
    "project_name": "VCF SNP Distance & Quality Analysis",
    "percentiles": [1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90],
    "grid_n_cols": 4,
    "min_qual": None,
    "min_dp": None,
    "stream_mode": False,
}


def load_config(config_path: Optional[Path]) -> Dict:
    """Lädt optionale Parameter aus einer YAML-Datei und ergänzt Defaults."""
    cfg = DEFAULT_CONFIG.copy()
    if config_path and config_path.exists():
        with open(config_path, "r", encoding="utf-8") as f:
            loaded = yaml.safe_load(f) or {}
        if "configurables_parameters" in loaded:
            params = loaded["configurables_parameters"]
            if "percentiles_config" in params and "default_value" in params["percentiles_config"]:
                cfg["percentiles"] = params["percentiles_config"]["default_value"]
            if "grid_layout_n_cols" in params and "default_value" in params["grid_layout_n_cols"]:
                cfg["grid_n_cols"] = params["grid_layout_n_cols"]["default_value"]
        if "project_name" in loaded:
            cfg["project_name"] = loaded["project_name"]
        cfg.update({k: v for k, v in loaded.items() if k in cfg})
    return cfg


def is_true_snp(record: pysam.VariantRecord) -> bool:
    """Prüft, ob ein VariantRecord ein reiner SNP ist (REF und alle ALTs Länge 1)."""
    if not record.ref or len(record.ref) != 1:
        return False
    if not record.alts:
        return False
    return all(alt is not None and len(alt) == 1 for alt in record.alts)


def passes_optional_filters(
    record: pysam.VariantRecord, min_qual: Optional[float], min_dp: Optional[int]
) -> bool:
    """Wendet optionale Qualitäts- (QUAL) und Tiefenfilter (DP) an."""
    if min_qual is not None:
        if record.qual is None or float(record.qual) < min_qual:
            return False
    if min_dp is not None:
        dp = record.info.get("DP")
        if dp is None or int(dp) < min_dp:
            return False
    return True


def get_active_samples_for_snp(record: pysam.VariantRecord, header_samples: List[str]) -> List[str]:
    """
    Ermittelt die Sample_IDs für einen SNP:
    - Falls keine Samples im Header stehen -> ['UNKNOWN']
    - Falls GT im FORMAT vorhanden ist -> Samples mit mindestens einem alternativen Allel (> 0)
    - Sonst -> alle Samples aus dem Header
    """
    if not header_samples:
        return ["UNKNOWN"]

    active: List[str] = []
    has_gt = False

    for sample_name in header_samples:
        sample_data = record.samples.get(sample_name)
        if sample_data is not None and "GT" in sample_data:
            has_gt = True
            gt = sample_data["GT"]
            if gt and any(allele is not None and allele > 0 for allele in gt):
                active.append(sample_name)

    if not has_gt:
        return list(header_samples)

    return active


def extract_snp_records(
    vcf_path: Path,
    min_qual: Optional[float] = None,
    min_dp: Optional[int] = None,
    stream_mode: bool = False,
) -> pd.DataFrame:
    """Liest die VCF-Datei mit pysam und extrahiert SNP-Einträge pro Sample und Chromosom."""
    rows: List[Dict] = []

    with pysam.VariantFile(str(vcf_path)) as vcf:
        header_samples = list(vcf.header.samples) if vcf.header.samples else []

        for record in vcf:
            if not is_true_snp(record):
                continue
            if not passes_optional_filters(record, min_qual=min_qual, min_dp=min_dp):
                continue

            chrom = str(record.chrom)
            pos = int(record.pos)
            qual = float(record.qual) if record.qual is not None else np.nan
            samples = get_active_samples_for_snp(record, header_samples)

            for sample_id in samples:
                rows.append(
                    {
                        "Sample_ID": sample_id,
                        "CHROM": chrom,
                        "POS": pos,
                        "QUAL": qual,
                    }
                )

    return pd.DataFrame(rows, columns=["Sample_ID", "CHROM", "POS", "QUAL"])


def compute_distance_metrics(positions: np.ndarray) -> Dict[str, float]:
    """Berechnet Distanz-Kennzahlen zwischen aufeinanderfolgenden SNP-Positionen."""
    sorted_pos = np.sort(positions.astype(np.int64))
    if len(sorted_pos) < 2:
        return {
            "Count_SNP_Dist": 0,
            "Mean_Abstand": np.nan,
            "Median_Abstand": np.nan,
            "Q1_Abstand": np.nan,
            "Q3_Abstand": np.nan,
            "IQR_Abstand": np.nan,
            "STD_Abstand": np.nan,
            "Min_Abstand": np.nan,
            "Max_Abstand": np.nan,
        }

    diffs = np.diff(sorted_pos).astype(np.float64)
    q1 = float(np.percentile(diffs, 25))
    q3 = float(np.percentile(diffs, 75))
    std = float(np.std(diffs, ddof=1)) if len(diffs) > 1 else 0.0

    return {
        "Count_SNP_Dist": int(len(diffs)),
        "Mean_Abstand": float(np.mean(diffs)),
        "Median_Abstand": float(np.median(diffs)),
        "Q1_Abstand": q1,
        "Q3_Abstand": q3,
        "IQR_Abstand": float(q3 - q1),
        "STD_Abstand": std,
        "Min_Abstand": float(np.min(diffs)),
        "Max_Abstand": float(np.max(diffs)),
    }


def compute_quality_metrics(qualities: np.ndarray) -> Dict[str, float]:
    """Berechnet Qualitäts-Kennzahlen für die ausgewählten Top-N% SNPs."""
    valid_q = qualities[~np.isnan(qualities)].astype(np.float64)
    if len(valid_q) == 0:
        return {
            "Mean_QUAL_TopN": np.nan,
            "Median_QUAL": np.nan,
            "Q1_QUAL": np.nan,
            "Q3_QUAL": np.nan,
            "IQR_QUAL": np.nan,
            "STD_QUAL": np.nan,
            "Min_QUAL": np.nan,
            "Max_QUAL": np.nan,
        }

    q1 = float(np.percentile(valid_q, 25))
    q3 = float(np.percentile(valid_q, 75))
    std = float(np.std(valid_q, ddof=1)) if len(valid_q) > 1 else 0.0

    return {
        "Mean_QUAL_TopN": float(np.mean(valid_q)),
        "Median_QUAL": float(np.median(valid_q)),
        "Q1_QUAL": q1,
        "Q3_QUAL": q3,
        "IQR_QUAL": float(q3 - q1),
        "STD_QUAL": std,
        "Min_QUAL": float(np.min(valid_q)),
        "Max_QUAL": float(np.max(valid_q)),
    }


def analyze_snps(snp_df: pd.DataFrame, percentiles: List[int]) -> pd.DataFrame:
    """Iteriert über Sample_ID/CHROM-Gruppen und Perzentil-Schwellenwerte."""
    output_columns = [
        "Sample_ID",
        "CHROM",
        "Percentile_Threshold",
        "SNP_Count",
        "Count_SNP_Dist",
        "Mean_Abstand",
        "Median_Abstand",
        "Q1_Abstand",
        "Q3_Abstand",
        "IQR_Abstand",
        "STD_Abstand",
        "Min_Abstand",
        "Max_Abstand",
        "Mean_QUAL_TopN",
        "Median_QUAL",
        "Q1_QUAL",
        "Q3_QUAL",
        "IQR_QUAL",
        "STD_QUAL",
        "Min_QUAL",
        "Max_QUAL",
    ]

    if snp_df.empty:
        return pd.DataFrame(columns=output_columns)

    results: List[Dict] = []
    sorted_percentiles = sorted(percentiles)

    for (sample_id, chrom), group_df in snp_df.groupby(["Sample_ID", "CHROM"], sort=True):
        ranked = group_df.sort_values(by=["QUAL", "POS"], ascending=[False, True], na_position="last")
        total_snps = len(ranked)

        for pct in sorted_percentiles:
            top_k = max(1, int(math.ceil(total_snps * (pct / 100.0))))
            subset = ranked.iloc[:top_k]

            dist_metrics = compute_distance_metrics(subset["POS"].to_numpy())
            qual_metrics = compute_quality_metrics(subset["QUAL"].to_numpy())

            row = {
                "Sample_ID": sample_id,
                "CHROM": chrom,
                "Percentile_Threshold": pct,
                "SNP_Count": int(len(subset)),
                **dist_metrics,
                **qual_metrics,
            }
            results.append(row)

    return pd.DataFrame(results, columns=output_columns)


def plot_single_overview(results_df: pd.DataFrame, output_path: Path) -> None:
    """Erstellt den Übersichtsplot über alle Gruppen aggregiert gegen Percentile_Threshold."""
    if results_df.empty:
        return

    agg = (
        results_df.groupby("Percentile_Threshold", as_index=False)
        .agg(
            Mean_Abstand=("Mean_Abstand", "mean"),
            Median_Abstand=("Median_Abstand", "median"),
            Q1_Abstand=("Q1_Abstand", "mean"),
            Q3_Abstand=("Q3_Abstand", "mean"),
            STD_Abstand=("STD_Abstand", "mean"),
            Mean_QUAL_TopN=("Mean_QUAL_TopN", "mean"),
        )
        .sort_values("Percentile_Threshold")
    )

    x = agg["Percentile_Threshold"].to_numpy()
    mean_d = agg["Mean_Abstand"].to_numpy()
    med_d = agg["Median_Abstand"].to_numpy()
    q1_d = agg["Q1_Abstand"].to_numpy()
    q3_d = agg["Q3_Abstand"].to_numpy()
    std_d = agg["STD_Abstand"].fillna(0.0).to_numpy()

    fig, ax1 = plt.subplots(figsize=(10, 6))

    ax1.fill_between(x, q1_d, q3_d, color="green", alpha=0.2, label="Q1–Q3 Abstand")
    ax1.fill_between(
        x,
        np.maximum(0, mean_d - std_d),
        mean_d + std_d,
        color="blue",
        alpha=0.1,
        label="Mean ± STD Abstand",
    )
    ax1.plot(x, mean_d, color="blue", linestyle="-", marker="o", label="Mean_Abstand")
    ax1.plot(x, med_d, color="red", linestyle="--", marker="s", label="Median_Abstand")

    ax1.set_xlabel("Percentile_Threshold (%)")
    ax1.set_ylabel("SNP-Distanz (bp)")
    ax1.grid(True, linestyle=":", alpha=0.6)

    ax2 = ax1.twinx()
    ax2.plot(
        x,
        agg["Mean_QUAL_TopN"].to_numpy(),
        color="purple",
        linestyle="-.",
        marker="^",
        label="Mean_QUAL_TopN",
    )
    ax2.set_ylabel("QUAL_SCORES")

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="best")

    plt.title("SNP-Distanz und Qualität nach Top-N% Perzentil")
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)


def plot_multi_grid(results_df: pd.DataFrame, n_cols: int, output_path: Path) -> None:
    """Erstellt ein Grid aus Einzelplots für jede Sample_ID/CHROM-Gruppe."""
    if results_df.empty:
        return

    groups: List[Tuple[Tuple[str, str], pd.DataFrame]] = [
        ((str(s), str(c)), g.sort_values("Percentile_Threshold"))
        for (s, c), g in results_df.groupby(["Sample_ID", "CHROM"], sort=True)
    ]

    n_groups = len(groups)
    n_cols = max(1, int(n_cols))
    n_rows = math.ceil(n_groups / n_cols)

    figsize = (n_cols * 3.5, n_rows * 2.8)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize, squeeze=False)
    axes_flat = axes.flatten()

    for idx, ((sample_id, chrom), g) in enumerate(groups):
        ax = axes_flat[idx]
        x = g["Percentile_Threshold"].to_numpy()
        mean_d = g["Mean_Abstand"].to_numpy()
        med_d = g["Median_Abstand"].to_numpy()
        q1_d = g["Q1_Abstand"].to_numpy()
        q3_d = g["Q3_Abstand"].to_numpy()
        std_d = g["STD_Abstand"].fillna(0.0).to_numpy()

        ax.fill_between(x, q1_d, q3_d, color="green", alpha=0.2, label="Q1-Q3")
        ax.fill_between(
            x,
            np.maximum(0, mean_d - std_d),
            mean_d + std_d,
            color="blue",
            alpha=0.12,
            label="±STD",
        )
        ax.plot(x, mean_d, color="blue", linestyle="-", linewidth=1.3, label="Mean")
        ax.plot(x, med_d, color="red", linestyle="--", linewidth=1.3, label="Median")

        ax.set_title(f"{sample_id} / {chrom}", fontsize=9)
        ax.set_xlabel("Perzentil (%)", fontsize=8)
        ax.set_ylabel("Distanz (bp)", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(True, linestyle=":", alpha=0.5)
        if idx == 0:
            ax.legend(fontsize=6.5, loc="best")

    for ax in axes_flat[n_groups:]:
        ax.set_visible(False)

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)


def plot_chrom_metric_facets(results_df: pd.DataFrame, output_path: Path) -> None:
    """
    Erstellt ein Facetten-Grid:
    - Zeilen: Chromosomen (CHROM)
    - Spalten: Mean Quality, SNP-Count, Mean Distance
    - x-Achse: Percentile_Threshold (%)
    - Farbe: Sample_ID (z. B. die 4 Proben)
    """
    if results_df.empty:
        return

    chroms = sorted(results_df["CHROM"].astype(str).unique())
    samples = sorted(results_df["Sample_ID"].astype(str).unique())

    metrics = [
        ("Mean_QUAL_TopN", "Mean Quality"),
        ("SNP_Count", "SNP-Count"),
        ("Mean_Abstand", "Mean Distance (bp)"),
    ]

    cmap = plt.get_cmap("tab10")
    sample_colors = {sample: cmap(i % 10) for i, sample in enumerate(samples)}

    n_rows = len(chroms)
    n_cols = len(metrics)
    fig, axes = plt.subplots(
        n_rows,
        n_cols,
        figsize=(n_cols * 4.5, max(3.2, n_rows * 2.8)),
        sharex=True,
        squeeze=False,
    )

    for row_idx, chrom in enumerate(chroms):
        chrom_df = results_df[results_df["CHROM"].astype(str) == chrom]

        for col_idx, (col_name, col_label) in enumerate(metrics):
            ax = axes[row_idx][col_idx]

            for sample in samples:
                s_df = (
                    chrom_df[chrom_df["Sample_ID"].astype(str) == sample]
                    .sort_values("Percentile_Threshold")
                )
                if s_df.empty:
                    continue

                ax.plot(
                    s_df["Percentile_Threshold"].to_numpy(),
                    s_df[col_name].to_numpy(),
                    marker="o",
                    markersize=3.5,
                    linewidth=1.5,
                    color=sample_colors[sample],
                    label=sample,
                )

            if row_idx == 0:
                ax.set_title(col_label, fontsize=10, fontweight="bold")
            if col_idx == 0:
                ax.set_ylabel(f"{chrom}\n{col_label}", fontsize=9)
            else:
                ax.set_ylabel(col_label, fontsize=8.5)
            if row_idx == n_rows - 1:
                ax.set_xlabel("Percentile_Threshold (%)", fontsize=9)

            ax.tick_params(labelsize=8)
            ax.grid(True, linestyle=":", alpha=0.6)

    handles, labels = axes[0][0].get_legend_handles_labels()
    if handles:
        fig.legend(
            handles,
            labels,
            title="Sample_ID",
            loc="upper center",
            ncol=min(len(samples), 4),
            bbox_to_anchor=(0.5, 1.02),
            frameon=True,
        )

    plt.suptitle("Metriken nach Perzentil, Chromosom und Probe", y=1.06, fontsize=12)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="VCF SNP Distance & Quality Analysis")
    parser.add_argument("vcf_file", type=Path, help="Pfad zur Eingabe-VCF (.vcf oder .vcf.gz)")
    parser.add_argument("-c", "--config", type=Path, default=None, help="Optionale YAML-Konfigurationsdatei")
    parser.add_argument("-o", "--output-dir", type=Path, default=None, help="Ausgabeverzeichnis")
    parser.add_argument("--csv-out", type=Path, default=None, help="Expliziter Pfad für die CSV-Ausgabe")
    parser.add_argument("--summary-out", type=Path, default=None, help="Expliziter Pfad für den Summary-Plot")
    parser.add_argument("--grid-out", type=Path, default=None, help="Expliziter Pfad für den Grid-Plot")
    parser.add_argument(
        "--facets-out",
        type=Path,
        default=None,
        help="Expliziter Pfad für den Chromosom-Facetten-Plot",
    )
    parser.add_argument("--min-qual", type=float, default=None, help="Optionaler minimaler QUAL-Filter")
    parser.add_argument("--min-dp", type=int, default=None, help="Optionaler minimaler DP-Filter")
    parser.add_argument("--stream", action="store_true", help="Stream-Modus für große VCF-Dateien")
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    cfg = load_config(args.config)
    project_prefix = str(cfg["project_name"]).replace(" ", "_")
    out_dir = args.output_dir if args.output_dir is not None else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)

    min_qual = args.min_qual if args.min_qual is not None else cfg.get("min_qual")
    min_dp = args.min_dp if args.min_dp is not None else cfg.get("min_dp")
    stream_mode = args.stream or bool(cfg.get("stream_mode", False))

    snp_df = extract_snp_records(
        vcf_path=args.vcf_file,
        min_qual=min_qual,
        min_dp=min_dp,
        stream_mode=stream_mode,
    )

    results_df = analyze_snps(snp_df, percentiles=cfg["percentiles"])

    csv_path = args.csv_out or (out_dir / f"{project_prefix}_analysis.csv")
    summary_png = args.summary_out or (out_dir / f"{project_prefix}_summary_plot.png")
    grid_png = args.grid_out or (out_dir / f"{project_prefix}_grid_plots.png")
    facets_png = args.facets_out or (out_dir / f"{project_prefix}_chrom_facets.png")

    for target in (csv_path, summary_png, grid_png, facets_png):
        target.parent.mkdir(parents=True, exist_ok=True)

    results_df.to_csv(csv_path, index=False)
    plot_single_overview(results_df, summary_png)
    plot_multi_grid(results_df, n_cols=int(cfg["grid_n_cols"]), output_path=grid_png)
    plot_chrom_metric_facets(results_df, output_path=facets_png)

    print(f"CSV gespeichert: {csv_path}")
    print(f"Übersichtsplot gespeichert: {summary_png}")
    print(f"Grid-Plot gespeichert: {grid_png}")
    print(f"Facetten-Plot gespeichert: {facets_png}")


if __name__ == "__main__":
    main()