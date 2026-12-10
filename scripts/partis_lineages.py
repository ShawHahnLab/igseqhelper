#!/usr/bin/env python

"""
Summarize partis info per-lineage-group, one row per group+timepoint+category.

This ignores rows in the input with exclusion_reason defined.
"""

import re
import argparse
from collections import defaultdict
from csv import DictReader, DictWriter

COLS_HEAVY =  [
    "v_family",
    "j_family",
    "v_identity_min",
    "v_identity_max",
    "d_call",
    "junction_aa_v_min",
    "junction_aa_v_max",
    "junction_aa_length_min",
    "junction_aa_length_max"]
COLS_LIGHT = [f"light_{col}" for col in COLS_HEAVY if col != "d_call"]
COLS_UCA_HEAVY = ["uca_sequence_id", "uca_sequence", "uca_identity_max", "uca_identity_min"] + \
    [f"uca_cdr{idx+1}_aa_length_diff" for idx in range(3)]
COLS_UCA_LIGHT = [f"{col}_light" for col in COLS_UCA_HEAVY]
COLS = ["lineage_group", "names", "timepoint", "category", "total"] + \
    COLS_HEAVY + COLS_LIGHT + COLS_UCA_HEAVY + COLS_UCA_LIGHT

def _load_seq_info(csv_in):
    seq_info = []
    with open(csv_in, encoding="ASCII") as f_in:
        for row in DictReader(f_in):
            if not row["exclusion_reason"]:
                seq_info.append(row)
    groups = defaultdict(list)
    for row in seq_info:
        # group rows by lineage group, including those with none assigned
        # (in case all sequences were included in the input CSV)
        groups[row["lineage_group"]].append(row)
    return groups

def condense_families(rows, key):
    """Give a single string with /-separated unique values"""
    return "/".join(sorted({row[key] for row in rows if row[key]}))

def get_junction_aa_lengths(rows, prefix):
    """Nonzero junction aa lengths"""
    return [r[f"{prefix}junction_aa_length"] for r in rows if r[f"{prefix}junction_aa_length"]]

def get_juncts(rows, prefix):
    """Non-empty junctions paired with corresponding v identities"""
    juncts = [(
        float(row[f"{prefix}v_identity"]) if row[f"{prefix}v_identity"] else 0,
        row[f"{prefix}junction_aa"]) for row in rows]
    juncts = [pair for pair in juncts if pair[1]]
    juncts.sort()
    return juncts

def _get_chain_attrs(rows, chain, lineage_group):
    prefix = {"heavy": "", "light": "light_"}[chain]
    if chain == "light":
        # (one special case: drop light chain details from entries where we had
        # clashing light chains for the same heavy chain)
        rows = list(filter(
            lambda row: not re.search(
                r"arbitrarily selected IG[KL] ab among duplicates",
                row["notes"]),
            rows))
    v_family = ""
    j_family = ""
    d_call = ""
    junctlens = get_junction_aa_lengths(rows, prefix)
    junction_aa_length_min = min(junctlens, default=None)
    junction_aa_length_max = max(junctlens, default=None)
    juncts = None
    if lineage_group:
        v_family = condense_families(rows, f"{prefix}v_family")
        j_family = condense_families(rows, f"{prefix}j_family")
        d_call = set()
        if chain == "heavy":
            for row in rows:
                d_call = d_call | set(re.split("[/,]", row["d_call"]))
            d_call = "/".join(sorted(d_call - {""}))
        juncts = get_juncts(rows, prefix)
    attrs = {
        f"{prefix}v_family": v_family,
        f"{prefix}j_family": j_family,
        f"{prefix}v_identity_min": f"{juncts[0][0]:.2f}" if juncts else "",
        f"{prefix}v_identity_max": f"{juncts[-1][0]:.2f}" if juncts else "",
        f"{prefix}d_call": d_call, # only keep below if heavy
        f"{prefix}junction_aa_v_min": juncts[0][1] if juncts else "",
        f"{prefix}junction_aa_v_max": juncts[-1][1] if juncts else "",
        f"{prefix}junction_aa_length_min": junction_aa_length_min,
        f"{prefix}junction_aa_length_max": junction_aa_length_max}
    if chain != "heavy":
        del attrs[f"{prefix}d_call"]
    return attrs

def _group_rows(rows):
    chunk = defaultdict(list)
    for row in rows:
        timepoint = int(row["timepoint"])
        category = row["category"]
        chunk[(timepoint, category)].append(row)
    return chunk

def _summarize_uca_info(rows, chain):
    # condense per-seq UCA info: note UCA used (ensure only one) and the unique
    # instances of any differing CDR AA lengths compared to UCA
    suffix = {"heavy": "", "light": "_light"}[chain]
    uca_seq_id = {row[f"uca_sequence_id{suffix}"] for row in rows}
    uca_seq = {row[f"uca_sequence{suffix}"] for row in rows}
    # summarize UCA identity info but only for those with CDRs defined (to
    # avoid one-off weird antibodies skewing the values)
    prefix = {"heavy": "", "light": "light_"}[chain]
    cdr_rows = list(filter(lambda row: all(row[f"{prefix}cdr{x}_aa"] for x in (1, 2, 3)), rows))
    uca_idents = [row[f"uca_identity{suffix}"] for row in cdr_rows]
    uca_idents = [float(val) for val in uca_idents if val != ""]
    assert len(uca_seq_id) == 1
    assert len(uca_seq) == 1
    uca_seq_id = uca_seq_id.pop()
    uca_seq = uca_seq.pop()
    out = {
        f"uca_sequence_id{suffix}": uca_seq_id,
        f"uca_sequence{suffix}": uca_seq}
    if uca_idents:
        out[f"uca_identity_max{suffix}"] = max(uca_idents)
        out[f"uca_identity_min{suffix}"] = min(uca_idents)
    for idx in range(3):
        diff = sorted({row[f"uca_cdr{idx+1}_aa_length_diff{suffix}"] for row in rows} - {"+0"})
        out[f"uca_cdr{idx+1}_aa_length_diff{suffix}"] = " ".join(diff)
    return out

def partis_lineages(csv_in, csv_out):
    """Summarize partis info per-lineage-group, one row per group+timepoint+category"""
    groups = _load_seq_info(csv_in)
    out = []
    for lineage_group, rows in groups.items():
        # within each lineage group, group rows by timepoint and category
        for key, rows in _group_rows(rows).items():
            # set up output per group+timepoint+category
            # note original IDs (if there aren't too many of them; will cap
            # total number for cateogry NGS since there many be a huge number)
            names = ""
            names = {row["sequence_id_original"] for row in rows}
            names = "(many)" if (len(names) >= 10 and key[1] == "ngs") else "/".join(sorted(names))
            row_out = {
                "lineage_group": lineage_group,
                "names": names}
            row_out.update(_summarize_uca_info(rows, "heavy"))
            row_out.update(_summarize_uca_info(rows, "light"))
            row_out.update(_get_chain_attrs(rows, "heavy", lineage_group))
            row_out.update(_get_chain_attrs(rows, "light", lineage_group))
            row_out.update({
                "timepoint": key[0],
                "category": key[1],
                "total": len(rows)})
            out.append(row_out)
    # total counts per lineage goup across timepoints and categories
    totals = defaultdict(int)
    for row in out:
        totals[row["lineage_group"]] += row["total"]
    # sort by lineage group by decreasing total count, then by increasing
    # timepoint, then by category
    def sorter(row):
        return (
            -totals[row["lineage_group"]],
            row["lineage_group"],
            row["timepoint"],
            row["category"])
    out.sort(key=sorter)
    with open(csv_out, "w", encoding="ASCII") as f_out:
        writer = DictWriter(f_out, COLS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)

def main():
    """CLI for partis_lineages"""
    parser = argparse.ArgumentParser()
    arg = parser.add_argument
    arg("input",
        help="CSV with per-sequence summary info derived from partis partitioning")
    arg("output",
        help="CSV to write with per lineage group+timepoint+dataset cateogry summary information")
    args = parser.parse_args()
    partis_lineages(args.input, args.output)

if __name__ == "__main__":
    main()
