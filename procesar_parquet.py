"""Integrate variant coverage, annotation info, and haplotype Parquet files."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

DEFAULT_CONFIG_PATH = Path("config.json")

BASE_INFO_COLUMNS = [
    "ID Variante",
    "Coordenada (GRCh38)",
    "Gen",
    "Transcrito Ensembl",
    "MANE Select",
    "Canónico",
    "RefSeq IDs",
    "Exón",
    "Intrón",
    "HGVS Codificante (c.)",
    "HGVS Proteína (p.)",
    "Consecuencia",
    "Impacto",
    "dbSNP / IDs",
    "ClinVar Clasificación",
    "ClinVar Enfermedad",
    "ClinVar Revisión",
    "gnomAD Joint AF",
    "gnomAD Exomas AF",
    "gnomAD Genomas AF",
    "CADD PHRED",
    "REVEL",
    "SpliceAI (máx)",
    "SpliceAI DS_AG",
    "SpliceAI DS_AL",
    "SpliceAI DS_DG",
    "SpliceAI DS_DL",
    "AlphaMissense",
    "BayesDel (noAF)",
    "LOEUF (Restricción)",
    "Nº Heterocigotos",
    "Nº Homocigotos Alt",
    "Muestras Heterocigotas",
    "Muestras Homocigotas Alt",
]


def load_config(config_path: Path) -> dict[str, Any]:
    """Load the 'parquet_pipeline' section from a JSON configuration file."""
    if not config_path.is_file():
        raise FileNotFoundError(
            f"Configuration file not found: {config_path}. "
            "Copy 'config.example.json' to 'config.json' and customize it for your environment."
        )
    data = json.loads(config_path.read_text(encoding="utf-8"))
    if "parquet_pipeline" not in data:
        raise KeyError(f"Missing 'parquet_pipeline' section in {config_path}.")
    return data["parquet_pipeline"]


def select_info_columns(
    df_info: pd.DataFrame,
    base_columns: list[str],
    extra_columns: list[str],
    merge_key: str,
) -> pd.DataFrame:
    """Filter annotation columns while keeping the merge key and any present extra columns."""
    requested = list(dict.fromkeys([*base_columns, *extra_columns]))
    if merge_key in df_info.columns and merge_key not in requested:
        requested.insert(0, merge_key)
    selected = [col for col in requested if col in df_info.columns]
    return df_info[selected]


def summarize_haplotypes(df_haplotype: pd.DataFrame, merge_key: str) -> pd.DataFrame:
    """Summarize heterozygous and homozygous carrier counts and sample IDs per variant."""
    sample_cols = [col for col in df_haplotype.columns if col != merge_key]
    mat = df_haplotype[sample_cols].to_numpy()
    samples_arr = np.array([str(col).strip() for col in sample_cols])

    key_series = (
        df_haplotype[merge_key]
        if merge_key in df_haplotype.columns
        else df_haplotype.index
    )
    return pd.DataFrame(
        {
            merge_key: key_series,
            "hap_n_het": (mat == 1).sum(axis=1),
            "hap_n_hom": (mat == 2).sum(axis=1),
            "hap_muestras_het": [samples_arr[mat[i, :] == 1].tolist() for i in range(len(mat))],
            "hap_muestras_hom": [samples_arr[mat[i, :] == 2].tolist() for i in range(len(mat))],
        }
    )


def run_pipeline(cfg: dict[str, Any]) -> None:
    """Merge coverage, variant metadata, and haplotype summaries into Parquet and CSV outputs."""
    input_dir = Path(cfg["input_dir"])
    merge_key = cfg.get("merge_key", "variant")
    extra_cols = list(cfg.get("extra_info_columns", []))

    df_coverage = pd.read_parquet(input_dir / cfg["coverage_file"])
    df_haplotype = pd.read_parquet(input_dir / cfg["haplotype_file"])
    df_info = pd.read_parquet(input_dir / cfg["info_file"])

    df_info_filtered = select_info_columns(
        df_info=df_info,
        base_columns=BASE_INFO_COLUMNS,
        extra_columns=extra_cols,
        merge_key=merge_key,
    )

    coverage_info = pd.merge(df_coverage, df_info_filtered, on=merge_key, how="left")
    merged_info_path = input_dir / cfg["output_merged_info"]
    coverage_info.to_parquet(merged_info_path)

    hap_summary = summarize_haplotypes(df_haplotype, merge_key=merge_key)
    df_final = pd.merge(coverage_info, hap_summary, on=merge_key, how="left")

    final_parquet_path = input_dir / cfg["output_final_parquet"]
    final_csv_path = input_dir / cfg["output_final_csv"]
    df_final.to_parquet(final_parquet_path)
    df_final.to_csv(final_csv_path, index=False)

    print(
        f"[parquet] Merged {len(df_final)} variants -> "
        f"{final_parquet_path} and {final_csv_path}."
    )


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the Parquet variant integration pipeline."""
    parser = argparse.ArgumentParser(
        description="Merge coverage, annotation info, and haplotype Parquet files."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=DEFAULT_CONFIG_PATH,
        help="Path to JSON configuration file (default: config.json).",
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=None,
        help="Optional override for the directory containing input/output Parquet files.",
    )
    parser.add_argument(
        "--extra-col",
        action="append",
        default=[],
        help="Additional info column name to retain (can be specified multiple times).",
    )
    return parser.parse_args()


def main() -> None:
    """Entry point for CLI execution."""
    args = parse_args()
    cfg = load_config(args.config)
    if args.input_dir is not None:
        cfg["input_dir"] = str(args.input_dir)
    if args.extra_col:
        existing = list(cfg.get("extra_info_columns", []))
        cfg["extra_info_columns"] = list(dict.fromkeys([*existing, *args.extra_col]))
    run_pipeline(cfg)


if __name__ == "__main__":
    main()
