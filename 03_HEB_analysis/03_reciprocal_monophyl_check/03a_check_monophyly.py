#!/usr/bin/env python3
"""
Check whether cli, axg_A3_B, axp_B, axi_B1, axi_B2 form a monophyletic group.
Note: for axg it is just the B haps, the file is just called A3_B

Trees are rerooted on the first non-target leaf to avoid seed-node artefacts.

For non-monophyletic trees:
  - rogue_target_taxa       : target taxa NOT inside the MRCA of the other four
  - intruders_in_target_mrca: non-target taxa inside the MRCA of non-rogue targets

Usage:
    python3 check_monophyly.py <input.nex>
"""

import argparse
import dendropy

TARGET_PREFIXES = ("cli|", "axg_A3_B|", "axp_B|", "axi_B1|", "axi_B2|")

def get_prefix(label):
    for p in TARGET_PREFIXES:
        if label.startswith(p):
            return p.rstrip("|")
    return None

def get_target_taxa(tree):
    return {leaf.taxon.label for leaf in tree.leaf_node_iter()
            if any(leaf.taxon.label.startswith(p) for p in TARGET_PREFIXES)}

def reroot_on_nontarget(tree):
    """Reroot on first non-target leaf to avoid seed-node artefacts."""
    leaf = next(
        (l for l in tree.leaf_node_iter()
         if not any(l.taxon.label.startswith(p) for p in TARGET_PREFIXES)), None
    )
    if leaf is not None:
        tree.reroot_at_edge(leaf.edge, update_bipartitions=False)
    tree.is_rooted = True

def mrca_leaf_set(tree, labels):
    if len(labels) < 2:
        return frozenset(labels)
    taxa = [tree.taxon_namespace.get_taxon(label=l) for l in labels]
    taxa = [t for t in taxa if t is not None]
    return frozenset(leaf.taxon.label for leaf in tree.mrca(taxa=taxa).leaf_iter())

def parse_tree_name(tree): 
    return tree.label.strip() if tree.label else "unknown" 

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nexus_file")
    parser.add_argument("--out-mono",    default="monophyletic_trees.txt")
    parser.add_argument("--out-non",     default="non_monophyletic_trees.txt")
    parser.add_argument("--out-missing", default="missing_taxa_trees.txt")
    args = parser.parse_args()

    print(f"Reading trees from: {args.nexus_file}", flush=True)
    trees = dendropy.TreeList.get(
        path=args.nexus_file,
        schema="nexus",
        preserve_underscores=True,
    )
    print(f"  Loaded {len(trees)} trees.", flush=True)

    mono_rows     = []
    non_mono_rows = []
    missing_rows  = []
    all_b_prefixes = {p.rstrip("|") for p in TARGET_PREFIXES}

    for i, tree in enumerate(trees):
        name   = parse_tree_name(tree)

        reroot_on_nontarget(tree)

        target = get_target_taxa(tree)

        present = {get_prefix(t) for t in target}
        missing = all_b_prefixes - present
        if missing:
            missing_rows.append(f"{name}\tmissing: {','.join(sorted(missing))}")
            continue

        full_mrca = mrca_leaf_set(tree, target)
        is_mono   = (full_mrca == target)

        if is_mono:
            mono_rows.append(name)
        else:
            # Rogue: target taxa outside MRCA of the other four (leave-one-out)
            rogue_labels = set()
            for lbl in sorted(target):
                reduced = target - {lbl}
                if lbl not in mrca_leaf_set(tree, reduced):
                    rogue_labels.add(lbl)

            # Intruders: non-target taxa inside MRCA of non-rogue targets
            core = target - rogue_labels
            if len(core) >= 2:
                core_mrca = mrca_leaf_set(tree, core)
                intruders = {t.split("|")[0] for t in core_mrca
                             if not any(t.startswith(p) for p in TARGET_PREFIXES)}
            else:
                intruders = set()

            rogue_str    = ",".join(sorted({get_prefix(l) for l in rogue_labels})) if rogue_labels else "-"
            intruder_str = ",".join(sorted(intruders)) if intruders else "-"
            non_mono_rows.append(f"{name}\t{rogue_str}\t{intruder_str}")

        if (i + 1) % 200 == 0:
            print(f"  Processed {i+1}/{len(trees)} ...", flush=True)

    print(f"\nResults:")
    print(f"  Monophyletic      : {len(mono_rows)}")
    print(f"  Non-monophyletic  : {len(non_mono_rows)}")
    print(f"  Missing >=1 taxon : {len(missing_rows)}")

    with open(args.out_mono, "w") as fh:
        fh.write("\n".join(mono_rows) + "\n")
    with open(args.out_non, "w") as fh:
        fh.write("gene\trogue_target_taxa\tintruders_in_target_mrca\n")
        fh.write("\n".join(non_mono_rows) + "\n")
    with open(args.out_missing, "w") as fh:
        fh.write("\n".join(missing_rows) + "\n")

    print(f"\nWritten: {args.out_mono}, {args.out_non}, {args.out_missing}")

if __name__ == "__main__":
    main()
