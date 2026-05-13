#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd


def parse_star_log(fp):
    out = {}
    if not fp.exists():
        return out

    for line in fp.read_text().splitlines():
        if "|" not in line:
            continue
        k, v = [x.strip() for x in line.split("|", 1)]

        if k == "Number of input reads":
            out["star_input_reads_new"] = v.replace(",", "")
        elif k == "Uniquely mapped reads %":
            out["star_unique_pct_new"] = v.rstrip("%")
        elif k == "% of reads mapped to multiple loci":
            out["star_multilocus_pct_new"] = v.rstrip("%")
        elif k == "% of reads mapped to too many loci":
            out["star_toomany_pct_new"] = v.rstrip("%")

    return out


def parse_fc_summary(fp):
    out = {}
    if not fp.exists():
        return out

    df = pd.read_csv(fp, sep="\t", comment="#", header=0)
    if df.shape[1] < 2:
        return out

    category_col = df.columns[0]
    count_col = df.columns[1]
    cats = set(df[category_col])

    total = df[count_col].sum()

    def get_sum(name):
        return df.loc[df[category_col] == name, count_col].sum() if name in cats else None

    assigned = get_sum("Assigned")
    nofeatures = get_sum("Unassigned_NoFeatures")
    ambiguity = get_sum("Unassigned_Ambiguity")
    multimap = get_sum("Unassigned_MultiMapping")

    out["fc_total_new"] = total
    out["fc_assigned_new"] = assigned
    out["fc_assigned_pct_new"] = (assigned / total * 100) if assigned is not None and total else None
    out["fc_nofeatures_new"] = nofeatures
    out["fc_nofeatures_pct_new"] = (nofeatures / total * 100) if nofeatures is not None and total else None
    out["fc_multimap_new"] = multimap
    out["fc_multimap_pct_new"] = (multimap / total * 100) if multimap is not None and total else None
    out["fc_ambiguity_new"] = ambiguity
    out["fc_ambiguity_pct_new"] = (ambiguity / total * 100) if ambiguity is not None and total else None

    return out


def parse_flagstat_tsv(fp):
    out = {}
    if not fp.exists():
        return out

    df = pd.read_csv(
        fp,
        sep="\t",
        header=None,
        names=["pass_qc", "fail_qc", "metric"],
        dtype={"pass_qc": "string", "fail_qc": "string", "metric": "string"},
    )

    df["pass_qc"] = pd.to_numeric(df["pass_qc"], errors="coerce").fillna(0)
    df["fail_qc"] = pd.to_numeric(df["fail_qc"], errors="coerce").fillna(0)
    df["metric"] = (
        df["metric"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
        .str.replace(" ", "_", regex=False)
    )

    for _, row in df.iterrows():
        metric = row["metric"]
        total = int(row["pass_qc"] + row["fail_qc"])

        if metric == "mapped":
            out["bam_flagstat_mapped_total_new"] = total
        elif metric == "primary":
            out["bam_flagstat_primary_total_new"] = total
        elif metric == "duplicates":
            out["bam_flagstat_duplicates_total_new"] = total
        elif metric == "properly_paired":
            out["bam_flagstat_properly_paired_total_new"] = total
        elif metric == "paired_in_sequencing":
            out["bam_flagstat_paired_total_new"] = total

    return out


def parse_idxstats(fp):
    out = {}
    if not fp.exists():
        return out

    df = pd.read_csv(fp, sep="\t", header=None, names=["contig", "length", "mapped", "unmapped"])
    df = df[df["contig"] != "*"].copy()

    if df.empty:
        return out

    total = df["mapped"].sum()
    top = df.sort_values("mapped", ascending=False).iloc[0]

    out["bam_top_contig_new"] = top["contig"]
    out["bam_top_contig_records_new"] = int(top["mapped"])
    out["bam_top_contig_pct_new"] = (top["mapped"] / total * 100) if total else None

    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--qc-master", required=True)
    ap.add_argument("--samplesheet", required=True)
    args = ap.parse_args()

    results_dir = Path(args.results_dir)
    qc_master = Path(args.qc_master)
    samples = pd.read_csv(args.samplesheet, sep="\t")

    rows = []
    for _, r in samples.iterrows():
        sid = str(r["sample_id"])
        sdir = results_dir / "per_sample" / sid

        rec = {"sample": sid}
        rec.update(parse_star_log(sdir / "star" / f"{sid}.Log.final.out"))
        rec.update(parse_fc_summary(sdir / "featurecounts" / f"{sid}.featureCounts.summary"))
        rec.update(parse_flagstat_tsv(sdir / "samtools" / "flagstat.tsv"))
        rec.update(parse_idxstats(sdir / "samtools" / "idxstats.txt"))
        rows.append(rec)

    df_new = pd.DataFrame(rows)

    if qc_master.exists():
        df_master = pd.read_csv(qc_master, sep="\t")
        df_out = df_master.merge(df_new, on="sample", how="left")
    else:
        df_out = df_new

    results_dir.mkdir(parents=True, exist_ok=True)
    out_path = results_dir / "qc_all_metrics.tsv"
    df_out.to_csv(out_path, sep="\t", index=False)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
