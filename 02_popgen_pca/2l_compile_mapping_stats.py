#!/usr/bin/env python3
"""
Compile STAR/Picard/samtools flagstat mapping statistics into one Excel sheet.

Run this ON NeSI (in the bam/ directory, or point BAM_DIR at it) after loading
a module with pandas + openpyxl, e.g.:

    module load Python/3.11.6-foss-2023a
    pip install --user pandas openpyxl   # only if not already available
    python compile_mapping_stats.py

Expects, per sample, up to three files in BAM_DIR:
    {sample}.raw.flagstat.txt
    {sample}.final.flagstat.txt
    {sample}.dup_metrics.txt

Output: mapping_stats_summary.xlsx in the same directory.
"""

import re
import glob
import os
import sys

try:
    import pandas as pd
except ImportError:
    sys.exit("pandas not found — load/pip install pandas (and openpyxl) first.")

BAM_DIR = "."  # change if running from elsewhere, e.g. "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/bam"
OUT_XLSX = os.path.join(BAM_DIR, "mapping_stats_summary.xlsx")

# ---------------------------------------------------------------------------
# Sample name parsing
# ---------------------------------------------------------------------------
# Handles both filename styles seen:
#   V350293713_L01_100-CLF-OV-O-3.final.flagstat.txt  -> sample = CLF-OV-O-3
#   AXP-WB-L.final.flagstat.txt                        -> sample = AXP-WB-L
SAMPLE_PREFIX_RE = re.compile(r'^V\d+_L\d+_\d+[-_](.+)$')


def parse_sample_id(file_id):
    """Strip lane/well prefix (V..._L01_100-) if present."""
    m = SAMPLE_PREFIX_RE.match(file_id)
    return m.group(1) if m else file_id


def split_sample_fields(sample):
    """
    Best-effort split of hyphen-delimited sample codes (e.g. CLF-OV-O-3)
    into separate columns so they're easy to filter/sort in Excel.
    Returns up to 4 parts, padded with '' if fewer.
    """
    parts = sample.split('-')
    parts += [''] * (4 - len(parts))
    return parts[:4]


# ---------------------------------------------------------------------------
# flagstat parsing
# ---------------------------------------------------------------------------
def parse_flagstat(path):
    """Parse a samtools flagstat text file into a dict of key stats."""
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
        elif "supplementary" in line:
            stats["supplementary"] = grab(r'^(\d+)', line)
        elif line.split(" ", 4)[-1].startswith("primary duplicates"):
            stats["primary_duplicates"] = grab(r'^(\d+)', line)
        elif "primary mapped" in line:
            stats["primary_mapped"] = grab(r'^(\d+)', line)
            stats["primary_mapped_pct"] = grab(r'\(([\d.]+)%', line, cast=float)
        elif re.match(r'^\d+ \+ \d+ mapped', line):
            stats["mapped"] = grab(r'^(\d+)', line)
            stats["mapped_pct"] = grab(r'\(([\d.]+)%', line, cast=float)
        elif "paired in sequencing" in line:
            stats["paired_in_sequencing"] = grab(r'^(\d+)', line)
        elif "properly paired" in line:
            stats["properly_paired"] = grab(r'^(\d+)', line)
            stats["properly_paired_pct"] = grab(r'\(([\d.]+)%', line, cast=float)
        elif "singletons" in line:
            stats["singletons"] = grab(r'^(\d+)', line)

    return stats


# ---------------------------------------------------------------------------
# Picard MarkDuplicates metrics parsing
# ---------------------------------------------------------------------------
def parse_dup_metrics(path):
    if not os.path.isfile(path):
        return {}

    with open(path) as f:
        lines = f.readlines()

    header_idx = None
    for i, line in enumerate(lines):
        if line.startswith("LIBRARY"):
            header_idx = i
            break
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
        "read_pairs_examined": as_float("READ_PAIRS_EXAMINED"),
        "read_pair_duplicates": as_float("READ_PAIR_DUPLICATES"),
        "percent_duplication": as_float("PERCENT_DUPLICATION"),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    final_files = sorted(glob.glob(os.path.join(BAM_DIR, "*.final.flagstat.txt")))
    if not final_files:
        sys.exit(f"No *.final.flagstat.txt files found in {BAM_DIR}")

    rows = []
    for final_path in final_files:
        base = os.path.basename(final_path)
        file_id = base.replace(".final.flagstat.txt", "")

        raw_path = os.path.join(BAM_DIR, f"{file_id}.raw.flagstat.txt")
        dup_path = os.path.join(BAM_DIR, f"{file_id}.dup_metrics.txt")

        sample = parse_sample_id(file_id)
        part1, part2, part3, part4 = split_sample_fields(sample)

        raw = parse_flagstat(raw_path)
        final = parse_flagstat(final_path)
        dup = parse_dup_metrics(dup_path)

        row = {
            "File_ID": file_id,
            "Sample": sample,
            "Lineage_Pop": part1,
            "Tissue": part2,
            "Sex_or_Code": part3,
            "Replicate": part4,

            "Raw_Total_Aln": raw.get("total"),
            "Raw_Primary": raw.get("primary"),
            "Raw_Secondary": raw.get("secondary"),
            "Raw_Primary_Mapped_Pct": raw.get("primary_mapped_pct"),

            "Uniq_Filtered_Total": final.get("total"),
            "Uniq_Filtered_Primary": final.get("primary"),
            "Uniq_Filtered_Mapped_Pct": final.get("mapped_pct"),
            "Uniq_Filtered_Properly_Paired_Pct": final.get("properly_paired_pct"),

            "Read_Pairs_Examined_Picard": dup.get("read_pairs_examined"),
            "Read_Pair_Duplicates_Picard": dup.get("read_pair_duplicates"),
            "Percent_Duplication_Picard": (
                round(dup["percent_duplication"] * 100, 2)
                if dup.get("percent_duplication") is not None else None
            ),

            "Final_Reads_After_Dedup": final.get("primary"),
        }

        # % of raw primary reads retained after uniq-filter + dedup
        if raw.get("primary") and final.get("primary"):
            row["Pct_Raw_Reads_Retained_Final"] = round(
                100 * final["primary"] / raw["primary"], 2
            )
        else:
            row["Pct_Raw_Reads_Retained_Final"] = None

        rows.append(row)

    df = pd.DataFrame(rows)
    df.sort_values("Sample", inplace=True)

    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="mapping_stats", index=False)

    print(f"Wrote {len(df)} samples to {OUT_XLSX}")
    missing_raw = df["Raw_Total_Aln"].isna().sum()
    missing_dup = df["Percent_Duplication_Picard"].isna().sum()
    if missing_raw:
        print(f"WARNING: {missing_raw} samples missing raw.flagstat data")
    if missing_dup:
        print(f"WARNING: {missing_dup} samples missing dup_metrics data")


if __name__ == "__main__":
    main()
