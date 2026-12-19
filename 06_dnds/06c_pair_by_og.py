#!/usr/bin/env python3
"""
Pair extracted A and B haplotype CDS sequences into per-OG fasta files.

Usage:
    python3 pair_by_og.py <SCO.tsv> <A_extracted.fa> <B_extracted.fa> <output_dir>

SCO.tsv format (tab-separated, header row): Orthogroup  GeneA_id  GeneB_id
"""
import sys
import os

def read_fasta(path):
    """Return dict: header_id (first token) -> sequence string"""
    seqs = {}
    header = None
    chunks = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    seqs[header] = "".join(chunks)
                header = line[1:].split()[0]  # first whitespace-delimited token
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            seqs[header] = "".join(chunks)
    return seqs

def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)

    sco_path, a_fasta, b_fasta, out_dir = sys.argv[1:5]
    os.makedirs(out_dir, exist_ok=True)

    print(f"Reading {a_fasta} ...")
    a_seqs = read_fasta(a_fasta)
    print(f"  {len(a_seqs)} sequences")

    print(f"Reading {b_fasta} ...")
    b_seqs = read_fasta(b_fasta)
    print(f"  {len(b_seqs)} sequences")

    n_written = 0
    n_missing = 0
    missing_log = os.path.join(out_dir, "..", os.path.basename(out_dir) + "_pairing_missing.log")

    with open(sco_path) as sco, open(missing_log, "w") as mlog:
        header_line = sco.readline()  # skip header
        for line in sco:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            og, geneA, geneB = parts[0], parts[1], parts[2]

            seqA = a_seqs.get(geneA)
            seqB = b_seqs.get(geneB)

            if seqA is None or seqB is None:
                mlog.write(f"{og}\t{geneA}\t{geneB}\tA_found={seqA is not None}\tB_found={seqB is not None}\n")
                n_missing += 1
                continue

            out_path = os.path.join(out_dir, f"{og}.fasta")
            with open(out_path, "w") as out:
                out.write(f">{og}_A {geneA}\n{seqA}\n")
                out.write(f">{og}_B {geneB}\n{seqB}\n")
            n_written += 1

    print(f"Done: {n_written} pair fastas written to {out_dir}")
    if n_missing:
        print(f"WARNING: {n_missing} OGs had missing sequences, logged to {missing_log}")

if __name__ == "__main__":
    main()