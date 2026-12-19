# softmask_to_bed_fixed.py
import re
import sys

current_chr = None
seq_chunks  = []

with open(sys.argv[1]) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            # Process previous chromosome
            if current_chr and seq_chunks:
                seq = "".join(seq_chunks)
                for m in re.finditer(r"[acgtn]+", seq):
                    print(current_chr, m.start(), m.end(), sep="\t")
            current_chr = line[1:].split()[0]  # take ID before first space
            seq_chunks  = []
        else:
            seq_chunks.append(line)             # preserve case as-is

    # Process last chromosome
    if current_chr and seq_chunks:
        seq = "".join(seq_chunks)
        for m in re.finditer(r"[acgtn]+", seq):
            print(current_chr, m.start(), m.end(), sep="\t")
