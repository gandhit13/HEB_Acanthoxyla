#!/usr/bin/env python3
"""
Compile STAR / Picard / samtools flagstat mapping statistics into one Excel sheet,
restricted to a defined set of samples.

Run ON NeSI from the bam/ directory (or point BAM_DIR at it):

    module load Python/3.11.6-foss-2023a
    python compile_mapping_stats.py

Expects, per sample, in BAM_DIR:
    {file_id}{STAR_SUFFIX}Log.final.out      e.g. V350293866_L02_128_AXI-PG-L-3_to_cli_Log.final.out
    {file_id}.raw.flagstat.txt
    {file_id}.final.flagstat.txt
    {file_id}.dup_metrics.txt

Output: mapping_stat_summary.xlsx
    sheet 'mapping_stats'     one row per sample
    sheet 'summary_by_group'  medians per lineage/population

NOTE: samtools flagstat on a STAR BAM always reports 100% mapped, because STAR
writes only aligned reads unless --outSAMunmapped Within is set. Mapping rates
below therefore come from STAR's Log.final.out, not from flagstat.
"""

import glob
import os
import re
import sys

try:
    import pandas as pd
except ImportError:
    sys.exit("pandas not found - load/pip install pandas (and openpyxl) first.")

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
BAM_DIR     = "."
OUT_XLSX    = os.path.join(BAM_DIR, "mapping_stat_summary.xlsx")
STAR_SUFFIX = "_to_cli_"          # between file_id and "Log.final.out"; use "_to_axxA1_" for the AXX A1 run

# Only these samples are written. Set to None to keep every sample found.
SAMPLES_OF_INTEREST = [
    "AXG-AB-L-1", "AXG-AB-L-2", "AXG-AB-L-3", "AXG-AB-L-4", "AXG-AB-L-5",
    "AXI-PG-L-1", "AXI-PG-L-2", "AXI-PG-L-3", "AXI-PG-L-4", "AXI-PG-L-5",
    "AXI-WB-L-1", "AXI-WB-L-2", "AXI-WB-L-3", "AXI-WB-L-4",
    "AXP-MK-L-1", "AXP-MK-L-2", "AXP-MK-L-3", "AXP-MK-L-4",
    "AXP-WB-L-1", "AXP-WB-L-2", "AXP-WB-L-3", "AXP-WB-L-4", "AXP-WB-L-5",
    "AXX-AB-L-1", "AXX-AB-L-2", "AXX-AB-L-3", "AXX-AB-L-4", "AXX-AB-L-5",
    "AXX-TA-L-1", "AXX-TA-L-2", "AXX-TA-L-3", "AXX-TA-L-4", "AXX-TA-L-5",
    "AXX-WB-L-1", "AXX-WB-L-2", "AXX-WB-L-3", "AXX-WB-L-4", "AXX-WB-L-5",
    "CLF-TP-L-1", "CLF-TP-L-2", "CLF-TP-L-3", "CLF-TP-L-4", "CLF-TP-L-5",
]

# ---------------------------------------------------------------------------
# Sample name parsing
# ---------------------------------------------------------------------------
# Handles:  V350293713_L01_100-CLF-OV-O-3   -> CLF-OV-O-3
#           V350293866_L02_128_AXI-PG-L-3   -> AXI-PG-L-3
#           V350293713_L02_19.2-AXX-TA-O-5  -> AXX-TA-O-5   (non-integer well index)
#           AXP-WB-L                        -> AXP-WB-L     (no lane prefix)
SAMPLE_PREFIX_RE = re.compile(r'^V\d+_L\d+_[\d.]+[-_](.+)$')


def parse_sample_id(file_id):
    m = SAMPLE_PREFIX_RE.match(file_id)
    return m.group(1) if m else file_id


def split_sample_fields(sample):
    parts = sample.split('-')
    parts += [''] * (4 - len(parts))
    return parts[:4]


# ---------------------------------------------------------------------------
# STAR Log.final.out parsing
# ---------------------------------------------------------------------------
STAR_KEYS = {
    "Number of input reads":                          "Input_Read_Pairs",
    "Average input read length":                      "Avg_Input_Read_Length",
    "Uniquely mapped reads number":                   "Uniq_Mapped_Reads",
    "Uniquely mapped reads %":                        "Uniq_Mapped_Pct",
    "Number of reads mapped to multiple loci":        "Multi_Mapped_Reads",
    "% of reads mapped to multiple loci":             "Multi_Mapped_Pct",
    "Number of reads mapped to too many loci":        "TooMany_Loci_Reads",
    "% of reads mapped to too many loci":             "TooMany_Loci_Pct",
    "Number of reads unmapped: too many mismatches":  "Unmapped_Mismatch_Reads",
    "Number of reads unmapped: too short":            "Unmapped_TooShort_Reads",
    "Number of reads unmapped: other":                "Unmapped_Other_Reads",
    "% of reads unmapped: too many mismatches":       "Unmapped_Mismatch_Pct",
    "% of reads unmapped: too short":                 "Unmapped_TooShort_Pct",
    "% of reads unmapped: other":                     "Unmapped_Other_Pct",
    "Mismatch rate per base, %":                      "Mismatch_Rate_Pct",
}


def parse_star_log(path):
    """Parse STAR Log.final.out. For paired-end data 'input reads' are read PAIRS."""
    if not os.path.isfile(path):
        return {}

    stats = {}
    with open(path) as f:
        for line in f:
            if "|" not in line:
                continue
            key, val = [x.strip() for x in line.split("|", 1)]
            if key not in STAR_KEYS or val == "":
                continue
            name = STAR_KEYS[key]
            if val.endswith("%"):
                stats[name] = float(val.rstrip("%"))
            else:
                try:
                    stats[name] = int(val)
                except ValueError:
                    try:
                        stats[name] = float(val)
                    except ValueError:
                        pass

    # total unmapped = too short + too many mismatches + other
    # (reads mapped to too many loci are reported separately by STAR)
    n_parts = [stats.get("Unmapped_TooShort_Reads"),
               stats.get("Unmapped_Mismatch_Reads"),
               stats.get("Unmapped_Other_Reads")]
    p_parts = [stats.get("Unmapped_TooShort_Pct"),
               stats.get("Unmapped_Mismatch_Pct"),
               stats.get("Unmapped_Other_Pct")]
    if all(v is not None for v in n_parts):
        stats["Unmapped_Reads"] = sum(n_parts)
    if all(v is not None for v in p_parts):
        stats["Unmapped_Pct"] = round(sum(p_parts), 2)

    return stats


# ---------------------------------------------------------------------------
# flagstat parsing
# ---------------------------------------------------------------------------
def parse_flagstat(path):
    if not os.path.isfile(path):
        return {}

    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]

    def grab(pattern, line, group=1, cast=int):
        m = re.search(pattern, line)
        return cast(m.group(group)) if m else None

    stats = {}
    for line in lines:
        if "in total" in line:
            stats["total"] = grab(r'^(\d+)', line)
        elif line.endswith("primary") and "duplicates" not in line:
            stats["primary"] = grab(r'^(\d+)', line)
        elif "secondary" in line:
            stats["secondary"] = grab(r'^(\d+)', line)
        elif "properly paired" in line:
            stats["properly_paired"] = grab(r'^(\d+)', line)
    return stats


# ---------------------------------------------------------------------------
# Picard MarkDuplicates metrics parsing
# ---------------------------------------------------------------------------
def parse_dup_metrics(path):
    if not os.path.isfile(path):
        return {}

    with open(path) as f:
        lines = f.readlines()

    header_idx = next((i for i, l in enumerate(lines) if l.startswith("LIBRARY")), None)
    if header_idx is None:
        return {}

    header = lines[header_idx].strip().split("\t")
    values = lines[header_idx + 1].strip().split("\t")
    row = dict(zip(header, values))

    def as_float(key):
        try:
            return float(row.get(key, ""))
        except (ValueError, TypeError):
            return None

    return {
        "read_pairs_examined":  as_float("READ_PAIRS_EXAMINED"),
        "read_pair_duplicates": as_float("READ_PAIR_DUPLICATES"),
        "percent_duplication":  as_float("PERCENT_DUPLICATION"),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
COLUMN_ORDER = [
    "File_ID", "Sample", "Lineage_Pop", "Tissue", "Sex_or_Code", "Replicate",
    # --- STAR ---
    "Input_Read_Pairs", "Avg_Input_Read_Length",
    "Uniq_Mapped_Reads", "Uniq_Mapped_Pct",
    "Multi_Mapped_Reads", "Multi_Mapped_Pct",
    "TooMany_Loci_Reads", "TooMany_Loci_Pct",
    "Unmapped_Reads", "Unmapped_Pct",
    "Mismatch_Rate_Pct",
    # --- Picard duplicates ---
    "Read_Pairs_Examined", "Read_Pair_Duplicates", "Percent_Duplication",
    # --- final filtered set ---
    "Final_Reads_After_Dedup", "Pct_Final_of_Input_Reads",
    # --- supplementary flagstat ---
    "Raw_Primary_Aln", "Raw_Secondary_Aln",
]


def main():
    final_files = sorted(glob.glob(os.path.join(BAM_DIR, "*.final.flagstat.txt")))
    if not final_files:
        sys.exit(f"No *.final.flagstat.txt files found in {BAM_DIR}")

    rows, missing_star = [], []
    for final_path in final_files:
        file_id = os.path.basename(final_path).replace(".final.flagstat.txt", "")
        sample = parse_sample_id(file_id)

        if SAMPLES_OF_INTEREST is not None and sample not in SAMPLES_OF_INTEREST:
            continue

        star_path = os.path.join(BAM_DIR, f"{file_id}{STAR_SUFFIX}Log.final.out")
        if not os.path.isfile(star_path):
            # fall back to any suffix, in case the reference tag differs
            hits = glob.glob(os.path.join(BAM_DIR, f"{file_id}*Log.final.out"))
            star_path = hits[0] if hits else star_path
        if not os.path.isfile(star_path):
            missing_star.append(sample)

        star  = parse_star_log(star_path)
        raw   = parse_flagstat(os.path.join(BAM_DIR, f"{file_id}.raw.flagstat.txt"))
        final = parse_flagstat(final_path)
        dup   = parse_dup_metrics(os.path.join(BAM_DIR, f"{file_id}.dup_metrics.txt"))

        p1, p2, p3, p4 = split_sample_fields(sample)

        row = {
            "File_ID": file_id, "Sample": sample,
            "Lineage_Pop": p1, "Tissue": p2, "Sex_or_Code": p3, "Replicate": p4,
            "Read_Pairs_Examined":  dup.get("read_pairs_examined"),
            "Read_Pair_Duplicates": dup.get("read_pair_duplicates"),
            "Percent_Duplication": (round(dup["percent_duplication"] * 100, 2)
                                    if dup.get("percent_duplication") is not None else None),
            "Final_Reads_After_Dedup": final.get("primary"),
            "Raw_Primary_Aln":   raw.get("primary"),
            "Raw_Secondary_Aln": raw.get("secondary"),
        }
        row.update(star)

        # STAR counts read PAIRS; flagstat counts read MATES -> x2 to compare
        if row.get("Input_Read_Pairs") and row.get("Final_Reads_After_Dedup") is not None:
            row["Pct_Final_of_Input_Reads"] = round(
                100 * row["Final_Reads_After_Dedup"] / (row["Input_Read_Pairs"] * 2), 2
            )

        rows.append(row)

    if not rows:
        sys.exit("No samples matched SAMPLES_OF_INTEREST - check the sample names.")

    df = pd.DataFrame(rows)
    for col in COLUMN_ORDER:
        if col not in df.columns:
            df[col] = None
    df = df[COLUMN_ORDER].sort_values("Sample").reset_index(drop=True)

    summary = (df.groupby(df["Sample"].str.rsplit("-", n=1).str[0])
                 .agg(n=("Sample", "size"),
                      median_input_read_pairs=("Input_Read_Pairs", "median"),
                      median_uniq_mapped_pct=("Uniq_Mapped_Pct", "median"),
                      median_multi_mapped_pct=("Multi_Mapped_Pct", "median"),
                      median_unmapped_pct=("Unmapped_Pct", "median"),
                      median_duplication_pct=("Percent_Duplication", "median"),
                      median_final_reads=("Final_Reads_After_Dedup", "median"),
                      min_final_reads=("Final_Reads_After_Dedup", "min"),
                      max_final_reads=("Final_Reads_After_Dedup", "max"))
                 .reset_index(names="Group"))

    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="mapping_stats", index=False)
        summary.to_excel(writer, sheet_name="summary_by_group", index=False)

    print(f"Wrote {len(df)} samples to {OUT_XLSX}")

    if SAMPLES_OF_INTEREST is not None:
        found = set(df["Sample"])
        for s in SAMPLES_OF_INTEREST:
            if s not in found:
                print(f"WARNING: requested sample not found: {s}")
    if missing_star:
        print(f"WARNING: no Log.final.out for {len(missing_star)} samples: {', '.join(missing_star)}")
    for col, label in [("Input_Read_Pairs", "STAR"),
                       ("Percent_Duplication", "dup_metrics"),
                       ("Raw_Primary_Aln", "raw.flagstat")]:
        n = df[col].isna().sum()
        if n:
            print(f"WARNING: {n} samples missing {label} data")


if __name__ == "__main__":
    main()