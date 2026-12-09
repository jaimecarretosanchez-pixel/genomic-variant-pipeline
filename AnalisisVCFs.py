"""VCF filtering, GeneBe annotation, AlphaGenome scoring, and genotype integration pipeline."""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

DEFAULT_CONFIG_PATH = Path("config.json")

HIGH_SO = {
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
}

MOD_SO = {
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
}

LOW_SO = {
    "splice_donor_5th_base_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "incomplete_terminal_codon_variant",
    "start_retained_variant",
    "stop_retained_variant",
    "synonymous_variant",
}


def load_dotenv_if_present(dotenv_path: Path = Path(".env")) -> None:
    """Load key=value pairs from a .env file into os.environ without overwriting."""
    if not dotenv_path.is_file():
        return
    for raw_line in dotenv_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip().strip('"').strip("'")
        if key:
            os.environ.setdefault(key, value)


def load_config(config_path: Path) -> dict[str, Any]:
    """Load the 'vcf_pipeline' section from a JSON configuration file."""
    if not config_path.is_file():
        raise FileNotFoundError(
            f"Configuration file not found: {config_path}. "
            "Copy 'config.example.json' to 'config.json' and customize it for your environment."
        )
    data = json.loads(config_path.read_text(encoding="utf-8"))
    if "vcf_pipeline" not in data:
        raise KeyError(f"Missing 'vcf_pipeline' section in {config_path}.")
    return data["vcf_pipeline"]


def get_genebe_auth() -> dict[str, Any]:
    """Build GeneBe authentication kwargs from environment variables or .netrc fallback."""
    username = os.environ.get("GENEBE_USERNAME", "").strip()
    api_key = os.environ.get("GENEBE_API_KEY", "").strip()
    if username and api_key:
        return {"username": username, "api_key": api_key, "use_netrc": False}
    return {"use_netrc": True}


def get_alphagenome_api_key() -> str:
    """Retrieve the AlphaGenome API key from environment variables."""
    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError(
            "Missing ALPHAGENOME_API_KEY environment variable. "
            "Set it in '.env' or export it in your shell."
        )
    return api_key


def pick_csq(csqs: Any) -> dict[str, Any]:
    """Select the most representative transcript consequence (MANE Select -> canonical -> first)."""
    if not isinstance(csqs, list) or not csqs:
        return {}
    for csq in csqs:
        if csq.get("mane_select"):
            return csq
    for csq in csqs:
        if csq.get("canonical"):
            return csq
    return csqs[0]


def map_impact(effect_str: Any) -> str:
    """Classify functional impact (HIGH, MODERATE, LOW, MODIFIER) from SO consequence terms."""
    if not isinstance(effect_str, str):
        return "MODIFIER"
    terms = set(effect_str.split(","))
    if terms & HIGH_SO:
        return "HIGH"
    if terms & MOD_SO:
        return "MODERATE"
    if terms & LOW_SO:
        return "LOW"
    return "MODIFIER"


def _filter_single_vcf(
    input_path: Path,
    output_path: Path,
    regions: dict[str, list[list[int]]],
) -> int:
    """Filter a VCF by genomic intervals, matching chromosomes with or without 'chr' prefix."""
    import cyvcf2 as cy

    if not input_path.is_file():
        raise FileNotFoundError(f"Input VCF not found: {input_path}")

    normalized_regions = {
        str(chrom).removeprefix("chr"): [(int(start), int(end)) for start, end in intervals]
        for chrom, intervals in regions.items()
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    reader = cy.VCF(str(input_path))
    writer = cy.Writer(str(output_path), reader, mode="w")
    written = 0
    try:
        for record in reader:
            chrom_key = str(record.CHROM).removeprefix("chr")
            intervals = normalized_regions.get(chrom_key)
            if not intervals:
                continue
            if any(start <= record.POS <= end for start, end in intervals):
                writer.write_record(record)
                written += 1
    finally:
        writer.close()
        reader.close()
    return written


def filter_vcfs_by_regions(cfg: dict[str, Any]) -> None:
    """Filter raw SNP and INDEL VCFs against target genomic regions."""
    vcf_out_dir = Path(cfg["vcf_output_dir"])
    regions = cfg["target_regions"]

    snp_count = _filter_single_vcf(
        Path(cfg["snp_vcf"]),
        vcf_out_dir / "genes_filtrados_SNP.vcf",
        regions,
    )
    indel_count = _filter_single_vcf(
        Path(cfg["indel_vcf"]),
        vcf_out_dir / "genes_filtrados_INDELS.vcf",
        regions,
    )
    print(f"[filter-vcf] Wrote {snp_count} SNP records and {indel_count} INDEL records.")


def annotate_with_genebe(cfg: dict[str, Any], clean_vcf: Path | None = None) -> None:
    """Annotate normalized unique variants via GeneBe and filter out common polymorphisms."""
    import genebe as gnb

    vcf_out_dir = Path(cfg["vcf_output_dir"])
    csv_out_dir = Path(cfg["csv_output_dir"])
    csv_out_dir.mkdir(parents=True, exist_ok=True)

    vcf_path = clean_vcf or (vcf_out_dir / "variantes_unicas_limpias.vcf")
    if not vcf_path.is_file():
        raise FileNotFoundError(
            f"Normalized VCF not found: {vcf_path}. "
            "Run bcftools normalization first or pass --clean-vcf."
        )

    rows: list[tuple[str, int, str, str, str]] = []
    with vcf_path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, vid, ref, alt = line.split("\t", 5)[:5]
            rows.append((chrom, int(pos), vid, ref, alt))

    vcf_df = pd.DataFrame(rows, columns=["chr", "pos", "id", "ref", "alt"])
    auth_kwargs = get_genebe_auth()

    raw_ann = gnb.annotate(
        vcf_df,
        genome=cfg.get("genome", "hg38"),
        use_ensembl=True,
        use_refseq=True,
        flatten_consequences=False,
        batch_size=int(cfg.get("genebe_batch_size", 1000)),
        **auth_kwargs,
    )

    records: list[dict[str, Any]] = []
    for v in raw_ann.to_dict(orient="records"):
        csq = pick_csq(v.get("consequences"))
        eff = v.get("effect")
        csq_eff = csq.get("consequences")
        effect = (
            eff
            if isinstance(eff, str) and eff
            else ",".join(csq_eff if isinstance(csq_eff, list) else [])
        )
        records.append(
            {
                "chr": str(v.get("chr")).removeprefix("chr"),
                "pos": v.get("pos"),
                "ref": v.get("ref"),
                "alt": v.get("alt"),
                "dbsnp": v.get("dbsnp"),
                "gene": csq.get("gene_symbol") or v.get("gene_symbol"),
                "transcript": csq.get("transcript") or v.get("transcript"),
                "mane_select": csq.get("mane_select"),
                "hgvs_c": csq.get("hgvs_c"),
                "hgvs_p": csq.get("hgvs_p"),
                "consequence": effect,
                "impact": map_impact(effect),
                "af_ref_pop": v.get("frequency_reference_population"),
                "gnomad_exomes_af": v.get("gnomad_exomes_af"),
                "gnomad_genomes_af": v.get("gnomad_genomes_af"),
                "clinvar_class": v.get("clinvar_classification"),
                "clinvar_disease": v.get("clinvar_disease"),
                "clinvar_review": v.get("clinvar_review_status"),
                "acmg_class": v.get("acmg_classification"),
                "acmg_criteria": v.get("acmg_criteria"),
                "revel_score": v.get("revel_score"),
                "spliceai_max_score": v.get("spliceai_max_score"),
                "phylop100way_score": v.get("phylop100way_score"),
                "alphamissense_score": v.get("alphamissense_score"),
            }
        )

    ann_df = pd.DataFrame(records)
    ann_df.to_csv(csv_out_dir / "RawAnn.csv", index=False)

    max_af = float(cfg.get("max_af", 0.05))
    no_polimorfs = ann_df[ann_df["af_ref_pop"].fillna(0) < max_af].copy()
    no_polimorfs["variant"] = (
        no_polimorfs["chr"].astype(str)
        + "-"
        + no_polimorfs["pos"].astype(str)
        + "-"
        + no_polimorfs["ref"].astype(str)
        + "-"
        + no_polimorfs["alt"].astype(str)
    )
    no_polimorfs.to_csv(csv_out_dir / "Variantes_sin_polimorfismos.csv", index=False)
    print(
        f"[annotate] Annotated {len(ann_df)} variants; "
        f"kept {len(no_polimorfs)} with AF < {max_af}."
    )


def score_with_alphagenome(cfg: dict[str, Any]) -> None:
    """Score rare variants using the AlphaGenome API with gRPC retry backoff."""
    import grpc
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    csv_out_dir = Path(cfg["csv_output_dir"])
    rare_csv = csv_out_dir / "Variantes_sin_polimorfismos.csv"
    if not rare_csv.is_file():
        raise FileNotFoundError(f"Rare variants CSV not found: {rare_csv}. Run 'annotate' first.")

    no_polimorfs = pd.read_csv(rare_csv)
    dna_model = dna_client.create(get_alphagenome_api_key())

    seq_len_name = f"SEQUENCE_LENGTH_{cfg.get('alphagenome_sequence_length', '500KB')}"
    seq_length = getattr(dna_client, seq_len_name, dna_client.SEQUENCE_LENGTH_500KB)
    condition = cfg.get("alphagenome_condition", "UBERON:0000948")
    batch_size = int(cfg.get("alphagenome_batch_size", 20))

    variants = [
        genome.Variant(
            chromosome="chr" + str(row.chr).removeprefix("chr"),
            position=int(row.pos),
            reference_bases=str(row.ref),
            alternate_bases=str(row.alt),
        )
        for row in no_polimorfs.itertuples(index=False)
    ]
    intervals = [v.reference_interval.resize(seq_length) for v in variants]

    alphagenome_scores: list[Any] = []
    for i in range(0, len(variants), batch_size):
        v_batch = variants[i : i + batch_size]
        i_batch = intervals[i : i + batch_size]
        c_batch = [condition] * len(v_batch)
        for attempt in range(5):
            try:
                res = dna_model.score_variants(
                    intervals=i_batch,
                    variants=v_batch,
                    conditions=c_batch,
                    max_workers=2,
                    progress_bar=True,
                )
                alphagenome_scores.extend(res)
                time.sleep(2)
                break
            except grpc.RpcError as exc:
                if exc.code() == grpc.StatusCode.RESOURCE_EXHAUSTED and attempt < 4:
                    time.sleep(60)
                elif (
                    exc.code()
                    in (grpc.StatusCode.DEADLINE_EXCEEDED, grpc.StatusCode.UNAVAILABLE)
                    and attempt < 4
                ):
                    time.sleep(10)
                else:
                    raise

    ag_tidy = variant_scorers.tidy_scores(alphagenome_scores)
    out_path = csv_out_dir / "alphagenome_scores_tidy.csv"
    ag_tidy.to_csv(out_path, index=False)
    print(f"[alphagenome] Saved {len(ag_tidy)} score rows to {out_path}.")


def merge_scores_and_genotypes(cfg: dict[str, Any], samples_vcf: Path | None = None) -> None:
    """Aggregate max |AlphaGenome| score per variant and merge sample carrier genotypes."""
    import cyvcf2 as cy

    vcf_out_dir = Path(cfg["vcf_output_dir"])
    csv_out_dir = Path(cfg["csv_output_dir"])

    rare_csv = csv_out_dir / "Variantes_sin_polimorfismos.csv"
    tidy_csv = csv_out_dir / "alphagenome_scores_tidy.csv"
    if not rare_csv.is_file() or not tidy_csv.is_file():
        raise FileNotFoundError(
            "Both 'Variantes_sin_polimorfismos.csv' and 'alphagenome_scores_tidy.csv' are required."
        )

    no_polimorfs = pd.read_csv(rare_csv)
    if "variant" not in no_polimorfs.columns:
        no_polimorfs["variant"] = (
            no_polimorfs["chr"].astype(str).str.removeprefix("chr")
            + "-"
            + no_polimorfs["pos"].astype(str)
            + "-"
            + no_polimorfs["ref"].astype(str)
            + "-"
            + no_polimorfs["alt"].astype(str)
        )

    chunks_top: list[pd.DataFrame] = []
    for chunk in pd.read_csv(
        tidy_csv,
        usecols=["variant_id", "variant_scorer", "raw_score"],
        chunksize=500_000,
    ):
        sub = chunk[~chunk["variant_scorer"].str.contains("Active|ACTIVE_SUM", na=False)].copy()
        if sub.empty:
            continue
        sub["abs_score"] = sub["raw_score"].abs()
        idx = sub.groupby("variant_id")["abs_score"].idxmax()
        chunks_top.append(sub.loc[idx, ["variant_id", "raw_score", "abs_score"]])

    if chunks_top:
        top = pd.concat(chunks_top, ignore_index=True)
        ag_score = (
            top.loc[top.groupby("variant_id")["abs_score"].idxmax(), ["variant_id", "raw_score"]]
            .rename(columns={"raw_score": "alphagenome_score"})
            .reset_index(drop=True)
        )
        col_id = "variant_id" if "variant_id" in ag_score.columns else "variant"
        ag_score["variant"] = (
            ag_score[col_id]
            .astype(str)
            .str.removeprefix("chr")
            .str.replace(":", "-", regex=False)
            .str.replace(">", "-", regex=False)
        )
        ag_score = ag_score[["variant", "alphagenome_score"]]
    else:
        ag_score = pd.DataFrame(columns=["variant", "alphagenome_score"])

    df_final = pd.merge(no_polimorfs, ag_score, on="variant", how="left")
    df_final.to_csv(rare_csv, index=False)

    if samples_vcf is not None:
        vcf_path = samples_vcf
    else:
        gz_path = vcf_out_dir / "variantes_con_muestras_norm.vcf.gz"
        plain_path = vcf_out_dir / "variantes_con_muestras_norm.vcf"
        vcf_path = gz_path if gz_path.is_file() else plain_path

    if not vcf_path.is_file():
        raise FileNotFoundError(
            f"Sample genotype VCF not found: {vcf_path}. "
            "Run bcftools normalization or pass --samples-vcf."
        )

    homo_het = cy.VCF(str(vcf_path), "r")
    samples = np.array(homo_het.samples)
    gt_rows: list[dict[str, Any]] = []
    try:
        for v in homo_het:
            gt = v.gt_types
            het_mask = gt == homo_het.HET
            hom_mask = gt == homo_het.HOM_ALT
            gt_rows.append(
                {
                    "chr": str(v.CHROM).removeprefix("chr"),
                    "pos": int(v.POS),
                    "ref": v.REF,
                    "alt": v.ALT[0],
                    "n_het": int(het_mask.sum()),
                    "n_hom_alt": int(hom_mask.sum()),
                    "n_portadores": int(het_mask.sum() + hom_mask.sum()),
                    "muestras_het": ";".join(samples[het_mask]),
                    "muestras_hom_alt": ";".join(samples[hom_mask]),
                }
            )
    finally:
        homo_het.close()

    gt_df = pd.DataFrame(gt_rows)
    df_final["chr"] = df_final["chr"].astype(str).str.removeprefix("chr")
    df_final["pos"] = df_final["pos"].astype(int)
    gt_df["chr"] = gt_df["chr"].astype(str).str.removeprefix("chr")
    gt_df["pos"] = gt_df["pos"].astype(int)

    df_final = df_final.merge(gt_df, on=["chr", "pos", "ref", "alt"], how="left")
    df_final.drop(columns=["Unnamed: 0"], errors="ignore", inplace=True)

    out_path = csv_out_dir / "Variantes_RnaSeq.csv"
    df_final.to_csv(out_path, index=False)
    print(f"[merge-genotypes] Saved {len(df_final)} variants to {out_path}.")


def reannotate_target_transcripts(cfg: dict[str, Any]) -> None:
    """Re-annotate selected genes against specific Ensembl/RefSeq target transcripts."""
    import genebe as gnb

    csv_out_dir = Path(cfg["csv_output_dir"])
    rna_csv = csv_out_dir / "Variantes_RnaSeq.csv"
    if not rna_csv.is_file():
        raise FileNotFoundError(f"RNA-seq variants CSV not found: {rna_csv}.")

    target_tx: dict[str, tuple[str, ...]] = {
        gene: tuple(tx_list)
        for gene, tx_list in cfg.get("target_transcripts", {}).items()
    }
    if not target_tx:
        print("[reannotate-tx] No 'target_transcripts' configured; skipping.")
        return

    rna = pd.read_csv(rna_csv, low_memory=False)
    sub = rna[rna["gene"].isin(target_tx)].copy()
    if sub.empty:
        print("[reannotate-tx] No variants matched target_transcripts genes.")
        return

    raw = gnb.annotate(
        sub["variant"].tolist(),
        genome=cfg.get("genome", "hg38"),
        use_ensembl=True,
        use_refseq=True,
        flatten_consequences=False,
        batch_size=int(cfg.get("genebe_batch_size", 1000)),
        output_format="list",
        **get_genebe_auth(),
    )

    rows: list[dict[str, Any]] = []
    for base_row, ann in zip(sub.to_dict("records"), raw, strict=False):
        wanted = target_tx[base_row["gene"]]
        for csq in ann.get("consequences") or []:
            tx = str(csq.get("transcript") or "")
            if tx.startswith(wanted):
                eff = ",".join(csq.get("consequences") or [])
                rows.append(
                    {
                        **base_row,
                        "transcript": tx,
                        "hgvs_c": csq.get("hgvs_c"),
                        "hgvs_p": csq.get("hgvs_p"),
                        "consequence": eff,
                        "impact": map_impact(eff),
                    }
                )

    rna_nuevos_tx = pd.DataFrame(rows, columns=rna.columns if not rows else None)
    rna_nuevos_tx.to_csv(csv_out_dir / "RNA_nuevos_tx.csv", index=False)

    rna_completo = (
        pd.concat([rna, rna_nuevos_tx], ignore_index=True)
        .drop_duplicates(subset=["variant", "transcript"], keep="first")
        .sort_values(["chr", "pos", "ref", "alt", "transcript"])
        .reset_index(drop=True)
    )
    out_path = csv_out_dir / "RNA_completo.csv"
    rna_completo.to_csv(out_path, index=False)
    print(
        f"[reannotate-tx] Added {len(rna_nuevos_tx)} transcript rows; "
        f"saved {len(rna_completo)} total rows to {out_path}."
    )


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the VCF variant analysis pipeline."""
    parser = argparse.ArgumentParser(
        description="Filter, annotate, score, and summarize genomic variants from VCF files."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=DEFAULT_CONFIG_PATH,
        help="Path to JSON configuration file (default: config.json).",
    )
    parser.add_argument(
        "--step",
        required=True,
        choices=[
            "filter-vcf",
            "annotate",
            "alphagenome",
            "merge-genotypes",
            "reannotate-tx",
            "all",
        ],
        help="Pipeline stage to execute.",
    )
    parser.add_argument(
        "--clean-vcf",
        type=Path,
        default=None,
        help="Optional override for the normalized site-only VCF input to 'annotate'.",
    )
    parser.add_argument(
        "--samples-vcf",
        type=Path,
        default=None,
        help="Optional override for the normalized sample-level VCF input to 'merge-genotypes'.",
    )
    return parser.parse_args()


def main() -> None:
    """Entry point for CLI execution."""
    load_dotenv_if_present()
    args = parse_args()
    cfg = load_config(args.config)

    if args.step in ("filter-vcf", "all"):
        filter_vcfs_by_regions(cfg)
    if args.step in ("annotate", "all"):
        annotate_with_genebe(cfg, clean_vcf=args.clean_vcf)
    if args.step in ("alphagenome", "all"):
        score_with_alphagenome(cfg)
    if args.step in ("merge-genotypes", "all"):
        merge_scores_and_genotypes(cfg, samples_vcf=args.samples_vcf)
    if args.step in ("reannotate-tx", "all"):
        reannotate_target_transcripts(cfg)


if __name__ == "__main__":
    main()
