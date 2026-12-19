#!/usr/bin/env python

"""
Report sequence and lineage info from partis, merging metadata for our seqs+isolates.

This notes rows that seem like duplicates or conflicting sequences based on
cell barcodes, for 10x, but doesn't actually remove them.

If an AIRR TSV for UCA sequences is provided, the IDs should be formatted as
{lineage_group}_{thing}_{chain} where {thing} is "UCA", "UCA_Draft", or "RUA"
and {chain} is "heavy" or "light".
"""

import re
import sys
import gzip
import argparse
from collections import defaultdict
from csv import DictReader, DictWriter
from Bio import Align

# Used to compare ab seqs with their UCAs
# I've been having a hell of a time with alignment settings that handle all
# edge cases, but, I THINK this will give reasonable alignments even for:
#  * "too long" antibody sequences (10x with more than just VDJ)
#  * "too short" without full VDJ
#  * indels compared to UCA
ALIGNER = Align.PairwiseAligner()
ALIGNER.gap_score = -2
ALIGNER.mismatch_score = -1
ALIGNER.end_gap_score = -1
ALIGNER.open_gap_score = -10
#ALIGNER.internal_gap_score = -5
#ALIGNER.mode = "local"

def get_family(txt):
    if not txt:
        return ""
    family = re.match("(IG[HKL][VDJ][0-9]+)", txt)
    return family.group(1) if family else ""

def _load_metadata(csv_path, key=None):
    things = {}
    if csv_path:
        first = lambda row: list(row.keys())[0]
        with open(csv_path, encoding="ASCII") as f_in:
            things = {row[key or first(row)]: row for row in DictReader(f_in)}
    return things

def _load_igblast_airr(airr_path, key="sequence_id"):
    if airr_path:
        with gzip.open(airr_path, "rt", encoding="ASCII") as f_in:
            return {row[key]: row for row in DictReader(f_in, delimiter="\t")}
    return {}

def _load_clones_from_partis_airr(airr_in, metadata, keep_all):
    # clone ID -> AIRR rows (need all to decide what to keep later)
    clones = defaultdict(list)
    # clone IDs of interest for our isolates
    cloneids = set()
    with open(airr_in, encoding="ASCII") as f_in:
        for row in DictReader(f_in, delimiter="\t"):
            clones[row["clone_id"]].append(row)
            if not keep_all:
                if row["sequence_id"] in metadata["isolates"]:
                    cloneids.add(row["clone_id"])
    if keep_all:
        cloneids = None
    return clones, cloneids

def __infer_basics_from_metadata(seqid_in, metadata):
    category, seqid = seqid_in.split("-", 1)
    item = ""
    # isolate metadata is per isolate, the others are per item
    if category == "isolate":
        attrs = metadata.get(f"{category}s", {}).get(seqid, {})
    else:
        item, seqid = seqid.split("-", 1)
        attrs = metadata.get(f"{category}s", {}).get(item, {})
    timepoint_seqid = re.match("wk([0-9]+)-.*", seqid_in)
    if timepoint_seqid:
        timepoint_seqid = timepoint_seqid.group(1)
    # will assume any 16 NT motif inside a seq ID, delimited by dashes or
    # underscores, is a 10x cell barcode
    cell_barcode = ""
    if (match := re.search(r"[-_]([ACTG]{16})[-_]", seqid_in)):
        cell_barcode = match.group(1)
    elif (match := re.search(r"[-_]([ACTG]{16})[-_]", attrs.get("AltName", ""))):
        # or, for isolate entries that are actually from 10x, note the barcode
        # from that metadata if present.
        cell_barcode = match.group(1)
    row_out = {
        "sequence_id": seqid_in,
        "sequence_id_original": seqid,
        "cell_barcode": cell_barcode,
        "category": category,
        "item": item,
        "timepoint": attrs.get("Timepoint", timepoint_seqid),
        "exclusion_reason": "",
        "notes": [],
        "lineage": "",
        "sequence_light": ""}
    if attrs.get("Comments"):
        row_out["notes"].append(attrs.get("Comments"))
    # Catch the special case of seqset entries (10x) that have been added to
    # the isolates table.  Watch out for duplicates though.
    if category == "seqset":
        isolate_alt_name = attrs["Subject"] + "-wk" + attrs["Timepoint"] + "-" + seqid
        isolate_map = {r["AltName"]: r for r in metadata["isolates"].values() if r["AltName"]}
        if isolate_alt_name in isolate_map:
            row_out["notes"].append("Matched to isolate via seqset entry seq ID")
            attrs = isolate_map[isolate_alt_name]
            row_out["category"] = "isolate"
            row_out["item"] = ""
            row_out["sequence_id_original"] = attrs["Isolate"]
            row_out["lineage"] = attrs["Lineage"]
            # (Assuming the isolate is present within the partis output itself
            # here, later we'll also set exclusion_reason for this one.)
    if attrs.get("Skip") == "TRUE":
        # skip entries if that's noted in their metadata (isolates
        # we don't want to actually analyze, basically); generally
        # they shouldn't get this far anyway, but if so, we'll
        # exclude them now
        return None
    # A bit of post-processing on the category labels
    # (using the shorthand "ngs" for per-specimen material, and
    # including a more specific suffix for cases where a
    # particular preparation method was noted, like 10x)
    if row_out["category"] == "specimen":
        row_out["category"] = "ngs"
    if attrs.get("Method"):
        # (oh except don't both with a suffix for Sanger isolates;
        # that can just be left implicit, since most are Sanger)
        if not (row_out["category"] == "isolate" and attrs["Method"] == "Sanger"):
            row_out["category"] += "_" + attrs["Method"]
    # Note paired light seqs where available (this will just be for isolates)
    row_out["sequence_light"] = attrs.get("LightSeq", "")
    # (Isolate lineage names that include the keyword "unassigned"
    # in the name will be interpreted as placeholders and ignored.
    # Other categories won't have a Lineage explicitly provided
    # anyway.)
    row_out["lineage"] = attrs.get("Lineage", "")
    if "unassigned" in row_out["lineage"]:
        row_out["lineage"] = ""
    return row_out

def __include_igblast_attrs(row_out, igblast):
    # if there are IgBLAST-provided annotations, use those, but if not, use
    # what's already in this row.  Note this will also use the sequence from
    # IgBLAST if available since partis seems to pad it with N for some reason
    igblast_attrs = igblast.get(row_out["sequence_id"], row_out)
    row_out.update({
        "sequence": igblast_attrs["sequence"],
        "v_family": get_family(igblast_attrs["v_call"]),
        "j_family": get_family(igblast_attrs["j_call"]),
        "v_identity": igblast_attrs["v_identity"],
        "d_call": igblast_attrs["d_call"],
        "junction_aa": igblast_attrs["junction_aa"],
        "junction_aa_length":
            len(igblast_attrs["junction_aa"]) if igblast_attrs["junction_aa"] else None})
    # NOTE: I only realized much later that for certain edge cases (with Sanger
    # sequences with messy 5' ends, basically) the `{thing}_aa` sequences from
    # IgBLAST do NOT actually provide the translation of `{thing}` but rather a
    # slightly truncated version (corresponding to an inferred frame shift for
    # the overall antibody sequence).  Given that the nucleotide sequences
    # appear to more reliably give what I would actually expect, in a perfect
    # world I would switch this around and just do the translation myself from
    # those.  But for now, just leaving this note, and adding the NT seqs so I
    # can make use of them for this if needed.
    row_out.update({f"cdr{num}": igblast_attrs[f"cdr{num}"] for num in range(1, 4)})
    row_out.update({f"cdr{num}_aa": igblast_attrs[f"cdr{num}_aa"] for num in range(1, 4)})

def __include_custom_attrs(row_out, custom_annots):
    # Do we have our own manual annotations for this ID?  If so, take the
    # lineage from there if not otherwise specified, and add the comment, if
    # there is one, to the list of notes.
    # (now using the same full, unambiguous ID used in my partis rules, so we
    # can generalize this beyond just the NGS rows)
    if (custom_attrs := custom_annots.get(row_out["sequence_id"])):
        # also sanity check with sequence content if present
        if custom_attrs.get("sequence") and \
                row_out.get("sequence") and \
                custom_attrs["sequence"] not in row_out["sequence"]:
            print(row_out["sequence"])
            print(custom_attrs["sequence"])
            raise ValueError(f"Sequence mismatch for {row_out['sequence_id']}")
        if (note := custom_attrs.get("comments")):
            row_out["notes"].append(note)
        if not row_out["lineage"]:
            row_out["lineage"] = custom_attrs.get("Lineage", "")

def __include_isolate_light_attrs(row_out, isolate_light_annots):
    attrs = isolate_light_annots.get(row_out["sequence_light"], {})
    row_out.update({
    "light_v_family": get_family(attrs.get("v_call")),
    "light_j_family": get_family(attrs.get("j_call")),
    "light_v_identity": attrs.get("v_identity"),
    "light_junction_aa": attrs.get("junction_aa"),
    "light_junction_aa_length":
        len(attrs.get("junction_aa", "")) if row_out["sequence_light"] else None})
    row_out.update({f"light_cdr{num}": attrs.get(f"cdr{num}") for num in range(1, 4)})
    row_out.update({f"light_cdr{num}_aa": attrs.get(f"cdr{num}_aa") for num in range(1, 4)})

def _check_for_duplicated_isolates(out):
    # Sanity-check the isolates to ensure we don't have duplicates.  I worry
    # this could happen for the 10x sequences that could be present both in the
    # "seqsets" files and also stored as isolates.
    isolate_tally = defaultdict(int)
    for row in out:
        if "isolate" in row["category"] and not row["exclusion_reason"]:
            isolate_tally[row["sequence_id_original"]] += 1
    isolate_tally = {key: val for key, val in isolate_tally.items() if val > 1}
    if isolate_tally:
        print("Duplicated isolates in output!")
        for isolate, num in isolate_tally.items():
            print(f"  {isolate}: {num}")
        print(isolate_tally)
        raise ValueError("Duplicated isolates in output!")

def _exclude_based_on_cell_barcodes(out):
    # for rows with cell barcodes inferred, exclude duplicates, but exclude all
    # rows for the cell if the heavy chain sequences clash.  The one exception
    # is if we have a named isolate with one of those barcodes (keep that, with
    # warning).
    exclude_extras = set()
    exclude_clashes = set()
    # first, group those with barcodes, by barcodes (if not already excluded)
    by_barcode = defaultdict(list)
    for row in out:
        if row["cell_barcode"] and not row["exclusion_reason"]:
            by_barcode[row["cell_barcode"]].append(row)
    # Handle case of duplicate pairs across isolate_10x and seqset_10x.  These
    # should have been caught and noted when inferring details from the
    # metadata earlier.  Previously I excluded rows there, but realized
    # exclusion should only happen based on duplicates within this partis table
    # and not the separate metadata.
    for chunk in by_barcode.values():
        if len(chunk) == 2 and {row["category"] for row in chunk} == {"isolate_10x"}:
            for row in chunk:
                if "Matched to isolate via seqset entry seq ID" in row["notes"]:
                    row["exclusion_reason"] = "isolate"
    # leave out any freshly-excluded ones before checking the rest
    by_barcode = {key: [row for row in rows if not row["exclusion_reason"]] \
            for key, rows in by_barcode.items()}
    # Confirm only the item identifier and associated long seq ID differ, and
    # if so, mark all but the first for removal (...and excluding notes since I
    # make that a list object)
    skips = ("sequence_id", "item", "notes")
    for chunk in by_barcode.values():
        check = {tuple(((k, v) for k, v in row.items() if k not in skips)) for row in chunk}
        if len(check) != 1:
            # If there's more than one unique case, after excluding the keys
            # that actually should differ, categorize this as a clash between
            # distinct heavy chains for all rows.
            for row in chunk:
                exclude_clashes.add(row["sequence_id"])
        else:
            # Otherwise, just note the extra rows past the first one as
            # duplicates.
            for row in chunk[1:]:
                exclude_extras.add(row["sequence_id"])
    # Mark those cases for exclusion.  (Looping over all rows but this will
    # only set a non-empty string for the applicable 10x cases.)
    if exclude_clashes:
        sys.stderr.write(
            f"Excluding {len(exclude_clashes)} sequences "
            "with mismatched heavy chains within cells\n")
    for row in out:
        if row["sequence_id"] in exclude_extras:
            if "isolate" in row["category"]:
                sys.stderr.write(
                    f"Keeping {row['sequence_id']} despite duplicate barcode elsewhere\n")
            else:
                row["exclusion_reason"] = "duplicate"
        if row["sequence_id"] in exclude_clashes:
            if "isolate" in row["category"]:
                sys.stderr.write(
                    f"Keeping {row['sequence_id']} despite barcode clash\n")
            else:
                row["exclusion_reason"] = "clash"

def _prep_seq_lineage_info(clones, metadata, custom_annots, igblast, isolate_light_annots, cloneids):
    # include everything that's listed under any of those clone IDs of
    # interest, if defined.  Each sequence can have one clone ID from partis
    # and one (if it's in our isolate metadata) Lineage assigned from us.
    out = []
    for cloneid, rows in clones.items():
        if cloneids is None or cloneid in cloneids:
            # keep all for this clone, or everything if specified
            for row in rows:
                # start of by figuring out what sort of sequence this is, and
                # its metadata, from the sequence ID.  Category of None implies
                # skip this one entirely, based on the supplied metadata.
                row_out = __infer_basics_from_metadata(row["sequence_id"], metadata)
                if row_out is None:
                    continue
                # Add additional information with the help of IgBLAST output
                # and (if applicable) manually-defined info on sequences
                __include_igblast_attrs(row_out, igblast)
                __include_custom_attrs(row_out, custom_annots)
                if not "mismatched light chain" in "".join(row_out["notes"]):
                    __include_isolate_light_attrs(row_out, isolate_light_annots)
                row_out.update({
                    "partis_clone_id": row["clone_id"] or "",
                    "lineage": row_out["lineage"] or ""})
                out.append(row_out)
    return out

def _assign_lineage_groups(out, lin_prefix=None, auto_group_for=None):
    # For each partis clone ID, note the set of all corresponding lineages we
    # have manually assigned from any data source
    clone_lineages = defaultdict(set)
    for row in out:
        clone_lineages[row["partis_clone_id"]].add(row["lineage"])
    # Clone IDs that include any sequences without a lineage assigned will be
    # used to gather up *all* sequences referencing that clone ID, across
    # whatever lineages do happen to be assigned, into one lineage group.
    for row in out:
        lins = clone_lineages[row["partis_clone_id"]]
        row["lineage_group_category"] = ""
        row["lineage_group"] = ""
        if lins == {""}:
            # If no lineages were assigned to any of the sequences with this
            # clone ID assigned, just label it by the clone ID (if there is
            # one; really weird-looking sequences may not get a clone ID
            # assigned at all)
            row["lineage_group_category"] = "none"
            if row["partis_clone_id"]:
                row["lineage_group"] = "partis-" + row["partis_clone_id"]
                if lin_prefix:
                    row["lineage_group"] = lin_prefix + "-" + row["lineage_group"]
                row["lineage_group_category"] = "automatic"
        elif "" in lins or (auto_group_for and row["category"] in auto_group_for):
            # (Bypassing the empty-lineage-assignment check for given category
            # (originally 10x isolates specifically), so I can always check the
            # partis groupings in case partis merged some of those together.
            # That's only because I've noted a bunch of lineage labels from
            # elsewhere that I haven't yet confirmed.)
            # Otherwise, if it's a mix of assigned and blank lineages, use this
            # clone ID to group by all observed lineage names for this clone.
            # (TODO Wait, should I also span across other clone IDs that
            # overlap by lineage name, too?  Yeah probably.  Currently this is
            # set up so that we could end with some things labeled "linA" and
            # others "linA/linB".  But good enough for now.)
            lineages = set(clone_lineages[row["partis_clone_id"]]) - {""}
            lineages = sorted(lineages)
            # edge case for a few Duke entries that would otherwise be like
            # "DI57-Duke-H035106-K028816/DI57-Duke-H035106-L028115"
            # will instead be like
            # "DI57-Duke-035106"
            duke_pattern = r"([A-Z0-9]+-Duke-H?[0-9]+)-[KL][0-9]*$"
            duke_pattern2 = r"([A-Z0-9]+-Duke-clone[0-9]+)-?[KL]$"
            row["lineage_group"] = "/".join(lineages)
            if len(lineages) > 1:
                if all(re.match(duke_pattern, lin) for lin in lineages):
                    prefix = re.match(duke_pattern, lineages[0]).group(1)
                    if all(lin.startswith(prefix) for lin in lineages):
                        # if all start like that, then use short form
                        row["lineage_group"] = re.sub(r"-H?([0-9]+)$", r"-\1", prefix)
                elif all(re.match(duke_pattern2, lin) for lin in lineages):
                    # or this
                    # "DH17-Duke-clone103-K/DH17-Duke-clone103-L"
                    # will instead be like
                    # "DH17-Duke-clone103"
                    prefix = re.match(duke_pattern2, lineages[0]).group(1)
                    if all(lin.startswith(prefix) for lin in lineages):
                        # if all start like that, then use short form
                        row["lineage_group"] = prefix
            row["lineage_group_category"] = "partis-grouped"
        else:
            # otherwise just use this row's one lineage as its group name,
            # ignoring partis' grouping
            row["lineage_group"] = row["lineage"]
            row["lineage_group_category"] = "manual"

def _calc_ident(aln_target, aln_query):
    """Calcuate % identity of aligned query to target, ignoring end gaps"""
    span_target = re.fullmatch("-*(.*[^-])-*", aln_target).span(1)
    span_query = re.fullmatch("-*(.*[^-])-*", aln_query).span(1)
    idx_start = max(span_target[0], span_query[0])
    idx_end = min(span_target[1], span_query[1])
    subseq_target = aln_target[idx_start:idx_end]
    subseq_query = aln_query[idx_start:idx_end]
    matches = sum(x == y for x, y in zip(subseq_target, subseq_query, strict=True))
    ident = matches/(idx_end - idx_start + 1)*100
    return ident

def _note_uca_diffs(out, uca_annots):
    for row in out:
        for suffix in ("", "_light"):
            row[f"uca_sequence_id{suffix}"] = ""
            row[f"uca_sequence{suffix}"] = ""
            row.update({f"uca_cdr{num}_aa_length_diff{suffix}": None for num in range(1, 4)})
        # When considering candidate sequence IDs for comparison, prefer "UCA",
        # then "RUA"
        prefixes = [row["lineage_group"] + f"_{suf}" for suf in ("UCA", "UCA_Draft", "RUA")]
        for chain in ("heavy", "light"):
            for prefix in prefixes:
                if (uca_attrs := uca_annots.get(f"{prefix}_{chain}")):
                    out_suffix = "" if chain == "heavy" else "_light"
                    uca_seq = uca_attrs["sequence"].replace("-", "")
                    row[f"uca_sequence_id{out_suffix}"] = uca_attrs["sequence_id"]
                    row[f"uca_sequence{out_suffix}"] = uca_seq
                    # We have V identity % as supplied via IgBLAST AIRR, but
                    # for cases where we have a UCA sequence, also calculate
                    # based on that
                    if row[f"sequence{out_suffix}"]:
                        aln = ALIGNER.align(
                            uca_seq.upper(),
                            row[f"sequence{out_suffix}"].replace("-", "").upper())[0]
                        row[f"uca_identity{out_suffix}"] = _calc_ident(aln[0], aln[1])
                    for num in range(1, 4):
                        len_uca = len(uca_attrs[f"cdr{num}_aa"])
                        ab_key = f"cdr{num}_aa"
                        if chain == "light":
                            ab_key = "light_" + ab_key
                        if (len_ab := row.get(ab_key)):
                            len_ab = len(len_ab)
                            diff = len_ab - len_uca
                            diff = f"{diff:+}"
                            row[f"uca_cdr{num}_aa_length_diff{out_suffix}"] = diff
                    # If we found a candidate sequence (UCA/UCA draft/RUA) for
                    # this chain, stop looking and move on
                    break

def _exclude_duke_pair_edge_cases(out):
    # For instances where I have multiple antibody entries with the exact same
    # heavy chain noted (not the same sequence content but literally the same
    # observed heavy chain represented in more than one ab entry), as happens
    # when Duke reported things like IGH+IGK+IGL, ensure I don't include the
    # same one multiple times for a single lineage group.
    # These are isolates with names like "CE89-Duke-H033694-K028155".
    # If this issue comes up, and one of the duplicated cases has a light chain
    # matching the lineage for other members, prefer that one.
    def getlightlocus(row):
        try:
            return row["light_v_family"][2] # "K" or "L"
        except (IndexError, KeyError):
            return None
    chunks = defaultdict(list)
    for row in out:
        chunks[row["lineage_group"]].append(row)
    for rows in chunks.values():
        duke_isol = defaultdict(list)
        lights = defaultdict(int)
        for row in rows:
            if row["category"] == "isolate" and \
                    (match := re.match(r".*-Duke-H([0-9]+)-[KL][0-9]+", row["sequence_id"])):
                # for the Duke ones, group them by heavy ID
                heavy_num = match.group(1)
                duke_isol[heavy_num].append(row)
            else:
                # for the others, just note what light loci are present, if any
                if (light_locus := getlightlocus(row)):
                    lights[light_locus] += 1
        for rows in duke_isol.values():
            # for cases with more than one row for a Duke ab number, keep at
            # most one row
            if len(rows) > 1:
                # is there a clear winner among light loci for the whole lineage?
                # ("K" or "L" or "")
                # if so, prefer that entry
                light_here = sorted(((val, key) for val, key in lights.items()), reverse=True)
                light_here = [pair for pair in light_here if pair[0] == light_here[0][0]]
                light_here = light_here[0][1] if len(light_here) == 1 else None
                rows = sorted(rows, key=lambda row, x=light_here: getlightlocus(row) != x)
                # In any case just take the first one, once we're done with any sorting
                seqid = rows[0]["sequence_id"]
                if not light_here:
                    rows[0]["notes"].append("arbitrarily selected "
                        f"IG{getlightlocus(rows[0])} ab among duplicates")
                for row in rows[1:]:
                    row["exclusion_reason"] = ("duplicate heavy entry with "
                        f"alternate light chain compared with {seqid}")

def _finalize(out):
    for row in out:
        row["notes"] = "; ".join(row["notes"])
    out.sort(key = lambda row: (
        row["lineage_group"] == "",
        row["partis_clone_id"] == "",
        row["lineage_group"],
        row["lineage"],
        row["partis_clone_id"],
        row["sequence_id"]))

def partis_seq_lineage_info(
        airr_in, csv_out,
        metadata_isolates=None, metadata_specimens=None, metadata_seqsets=None,
        csv_custom_annots=None,
        airr_in_igblast=None, airr_in_isolate_light=None, airr_in_uca=None,
        *, lin_prefix=None, keep_all=False, auto_group_for=None):
    """Report sequences with partis clones overlapping with our isolates"""
    # name -> attrs
    metadata = {
        "isolates": _load_metadata(metadata_isolates),
        "specimens": _load_metadata(metadata_specimens),
        "seqsets": _load_metadata(metadata_seqsets),
        }
    # seq ID here -> custom attrs incl. Lineage
    custom_annots = _load_metadata(csv_custom_annots, "sequence_id")
    # seq ID here -> IgBLAST attrs
    igblast_annots = _load_igblast_airr(airr_in_igblast)
    # unique isolate light seq -> AIRR attrs
    # (This is purely to get some very basic attributes for the light chains so
    # we'll just track via sequence)
    isolate_light_annots = _load_igblast_airr(airr_in_isolate_light, "sequence")
    # UCA/RUA seq ID -> AIRR attrs
    # if provided, will note differences (just CDRH3 AA len currently) to UCA/RUA
    uca_annots = _load_igblast_airr(airr_in_uca)
    clones, cloneids = _load_clones_from_partis_airr(airr_in, metadata, keep_all)
    out = _prep_seq_lineage_info(
            clones, metadata, custom_annots, igblast_annots, isolate_light_annots, cloneids)
    _exclude_based_on_cell_barcodes(out)
    _check_for_duplicated_isolates(out)
    _assign_lineage_groups(out, lin_prefix, auto_group_for)
    _note_uca_diffs(out, uca_annots)
    _exclude_duke_pair_edge_cases(out)
    _finalize(out)
    keys_by_chain = [
        "v_family", "j_family", "v_identity", "junction_aa", "junction_aa_length"] + \
        [f"cdr{num}" for num in range(1, 4)] + \
        [f"cdr{num}_aa" for num in range(1, 4)]
    keys = [
        "lineage_group",
        "sequence_id",
        "sequence",
        "sequence_light"] + \
            keys_by_chain + \
            [f"light_{key}" for key in keys_by_chain] + [
        "d_call",
        "timepoint",
        "category",
        "item",
        "sequence_id_original",
        "cell_barcode",
        "partis_clone_id",
        "lineage_group_category",
        "lineage",
        "uca_sequence_id",
        "uca_sequence",
        "uca_identity",
        "uca_cdr1_aa_length_diff",
        "uca_cdr2_aa_length_diff",
        "uca_cdr3_aa_length_diff",
        "uca_sequence_id_light",
        "uca_sequence_light",
        "uca_identity_light",
        "uca_cdr1_aa_length_diff_light",
        "uca_cdr2_aa_length_diff_light",
        "uca_cdr3_aa_length_diff_light",
        "exclusion_reason",
        "notes"]
    with open(csv_out, "w", encoding="ASCII") as f_out:
        writer = DictWriter(f_out, keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)

def main():
    """CLI for seq_lineage_info"""
    parser = argparse.ArgumentParser()
    arg = parser.add_argument
    arg("input", help="Partis AIRR TSV with clone_id")
    arg("output", help="CSV to write with summary sequence and lineage information")
    arg("--metadata-isolates", help="CSV with Isolate metadata")
    arg("--metadata-specimens", help="CSV with Specimen metadata")
    arg("--metadata-seqsets", help="CSV with SeqSet metadata")
    arg("-n", "--custom-annotations", help="optional CSV with Lineage info for known sequences")
    arg("-A", "--igblast-airr", help="optional AIRR tsv.gz from IgBLAST to prefer for annotations")
    arg("-L", "--isolate-light-airr", help="optional AIRR tsv.gz for isolate light chain sequences")
    arg("-U", "--uca-airr", help="optional AIRR tsv.gz for UCA sequences (heavy/light/both)")
    arg("-P", "--lineage-name-prefix",
        help="optional prefix for auto-named lineage groups (like subject ID)")
    arg("-X", "--auto-group-for", nargs="+",
        help="category label(s) to allow merging lineage groups" \
        " even if all have assigned lineages already (e.g. isolate_10x)")
    arg("-a", "--all", action="store_true",
        help="keep all sequences or only those belonging to clones that also include isolates?")
    args = parser.parse_args()
    partis_seq_lineage_info(
        args.input, args.output,
        args.metadata_isolates, args.metadata_specimens, args.metadata_seqsets,
        args.custom_annotations, args.igblast_airr, args.isolate_light_airr, args.uca_airr,
        lin_prefix=args.lineage_name_prefix, keep_all=args.all, auto_group_for=args.auto_group_for)

if __name__ == "__main__":
    main()
