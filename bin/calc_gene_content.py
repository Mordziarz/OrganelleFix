#!/usr/bin/env python3
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gene_categories import classify_gene_category, get_category_order

GENERIC_PLACEHOLDERS = {
    "unnamed", "na", "none", ".", "gene", "cds", "trna", "rrna",
    "exon", "intron", "misc_feature", "repeat_region", "source",
    "region", "regulatory", "orf", "unknown",
}

SKIP_FEATURE_TYPES = {
    "intron", "repeat_region", "misc_feature", "source", "region",
    "regulatory", "ncrna", "origin", "rep_origin",
}

TRANS_SPLICED_BY_ORG = {
    "plastome": {"rps12"},
    "mitogenome": {"nad1", "nad2", "nad5"},
}

RRNA_ALIASES = {
    "16s": ("rrn16", "rrn16"), "16srrna": ("rrn16", "rrn16"), "rrn16": ("rrn16", "rrn16"),
    "rrn16s": ("rrn16", "rrn16"), "rrs": ("rrn16", "rrn16"),
    "23s": ("rrn23", "rrn23"), "23srrna": ("rrn23", "rrn23"), "rrn23": ("rrn23", "rrn23"),
    "rrn23s": ("rrn23", "rrn23"), "rrl": ("rrn23", "rrn23"),
    "45s": ("rrn4.5", "rrn4.5"), "4.5s": ("rrn4.5", "rrn4.5"), "4.5srrna": ("rrn4.5", "rrn4.5"),
    "45srrna": ("rrn4.5", "rrn4.5"), "rrn4.5": ("rrn4.5", "rrn4.5"), "rrn4.5s": ("rrn4.5", "rrn4.5"),
    "rrn45": ("rrn4.5", "rrn4.5"),
    "5s": ("rrn5", "rrn5"), "5srrna": ("rrn5", "rrn5"), "rrn5": ("rrn5", "rrn5"),
    "rrn5s": ("rrn5", "rrn5"), "rrf": ("rrn5", "rrn5"),
    "18s": ("rrn18", "rrn18"), "18srrna": ("rrn18", "rrn18"), "rrn18": ("rrn18", "rrn18"),
    "rrn18s": ("rrn18", "rrn18"), "rns": ("rrn18", "rrn18"), "rrns": ("rrn18", "rrn18"),
    "ssu": ("rrn18", "rrn18"), "ssurrna": ("rrn18", "rrn18"),
    "26s": ("rrn26", "rrn26"), "26srrna": ("rrn26", "rrn26"), "rrn26": ("rrn26", "rrn26"),
    "rrn26s": ("rrn26", "rrn26"), "rnl": ("rrn26", "rrn26"), "rrnl": ("rrn26", "rrn26"),
    "lsu": ("rrn26", "rrn26"), "lsurrna": ("rrn26", "rrn26"),
}

GENE_SYNONYMS = {
    "ycf3": ("pafi", "pafI"), "pafi": ("pafi", "pafI"),
    "ycf4": ("pafii", "pafII"), "pafii": ("pafii", "pafII"),
    "psbn": ("pbf1", "pbf1"), "pbf1": ("pbf1", "pbf1"),
    "clpp1": ("clpp", "clpP"), "clpp": ("clpp", "clpP"),
    "lhba": ("psbz", "psbZ"), "psbz": ("psbz", "psbZ"),
    "cytb": ("cob", "cob"),
    "orfx": ("mttb", "mttB"), "mttb": ("mttb", "mttB"),
    "rps12_3end": ("rps12", "rps12"), "rps12_5end": ("rps12", "rps12"),
    "rps12-3end": ("rps12", "rps12"), "rps12-5end": ("rps12", "rps12"),
    "rps12a": ("rps12", "rps12"), "rps12b": ("rps12", "rps12"),
}

AA_TO_AA1 = {
    "ala": "A", "alanine": "A", "arg": "R", "arginine": "R",
    "asn": "N", "asparagine": "N", "asp": "D", "aspartic": "D", "aspartate": "D",
    "cys": "C", "cysteine": "C", "gln": "Q", "glutamine": "Q",
    "glu": "E", "glutamic": "E", "glutamate": "E", "gly": "G", "glycine": "G",
    "his": "H", "histidine": "H", "ile": "I", "isoleucine": "I",
    "leu": "L", "leucine": "L", "lys": "K", "lysine": "K",
    "met": "M", "methionine": "M", "fmet": "fM", "formylmethionine": "fM", "imet": "fM",
    "phe": "F", "phenylalanine": "F", "pro": "P", "proline": "P",
    "ser": "S", "serine": "S", "thr": "T", "threonine": "T",
    "trp": "W", "tryptophan": "W", "tyr": "Y", "tyrosine": "Y",
    "val": "V", "valine": "V",
}


def parse_arguments():
    p = argparse.ArgumentParser(
        description="Build gene copy-number and intron-count matrices with sequence-based BLASTN reconciliation."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--genomes", required=True, nargs="+", help="List of genome FASTA files")
    p.add_argument("--beds", required=True, nargs="+", help="List of 6-column annotation BED files")
    p.add_argument("--cds_files", required=True, nargs="+", help="List of CDS FASTA files (fallback & trans-splicing)")
    p.add_argument("--threads", type=int, default=1, help="Unused with -subject; retained for CLI compatibility")
    return p.parse_args()


def clean_gene_name(raw_name):
    name = raw_name.strip()
    if not name:
        return None, None

    name = re.sub(r"^gene=", "", name, flags=re.IGNORECASE).strip()
    name = re.sub(r"([_-](copy|exon|part|frag)\d*)$", "", name, flags=re.IGNORECASE)
    name = re.sub(r"(_\d+)$", "", name).strip()

    low = name.lower()
    if not low or low in GENERIC_PLACEHOLDERS:
        return None, None

    if low in GENE_SYNONYMS:
        return GENE_SYNONYMS[low]

    compact = re.sub(r"[^a-z0-9.]", "", low)
    if compact in RRNA_ALIASES:
        return RRNA_ALIASES[compact]

    m_trna = re.match(r"^trna[-_\s]*([a-z]{3,16})(?:[-_\s(]*([acgut]{3})\)?)?$", low)
    if not m_trna:
        m_trna = re.match(r"^([a-z]{3,16})[-_\s]*trna(?:[-_\s(]*([acgut]{3})\)?)?$", low)
    if m_trna:
        aa_word = m_trna.group(1)
        anticodon = m_trna.group(2)
        if aa_word in AA_TO_AA1:
            aa1 = AA_TO_AA1[aa_word]
            disp = f"trn{aa1}-{anticodon.upper().replace('T', 'U')}" if anticodon else f"trn{aa1}"
            return disp.lower(), disp

    m_trn = re.match(r"^(trn[a-z]{1,2})[-_\s(]+([acgut]{3})\)?$", low)
    if m_trn:
        prefix = m_trn.group(1)
        aa_part = prefix[3:]
        aa_fmt = aa_part[0].upper() if len(aa_part) == 1 else (aa_part[0].lower() + aa_part[1:].upper())
        ac = m_trn.group(2).upper().replace("T", "U")
        disp = f"trn{aa_fmt}-{ac}"
        return disp.lower(), disp

    m_bare = re.match(r"^trn([a-z]{1,2})$", low)
    if m_bare:
        aa_part = m_bare.group(1)
        aa_fmt = aa_part[0].upper() if len(aa_part) == 1 else (aa_part[0].lower() + aa_part[1:].upper())
        disp = f"trn{aa_fmt}"
        return disp.lower(), disp

    key = re.sub(r"[^a-zA-Z0-9.-]", "", name).lower()
    if not key or key in GENERIC_PLACEHOLDERS:
        return None, None
    return key, name


def classify_feature(gene_key, ftype):
    ft = (ftype or "").strip().lower()
    if ft == "rrna" or gene_key.startswith("rrn"):
        return "rRNA"
    if ft == "trna" or gene_key.startswith("trn"):
        return "tRNA"
    return "CDS"


def filter_abutting_trna_introns(leaves):
    if len(leaves) < 3:
        return leaves
    ordered = sorted(leaves)
    keep = []
    for i, (s, e) in enumerate(ordered):
        if 0 < i < len(ordered) - 1 and (e - s) > 200:
            ps, pe = ordered[i - 1]
            ns, ne = ordered[i + 1]
            if (pe - ps) <= 150 and (ne - ns) <= 150 and abs(s - pe) <= 2 and abs(ns - e) <= 2:
                continue
        keep.append((s, e))
    return keep


def extract_spliced_seq(genome_dict, chrom, exons, strand):
    rec = genome_dict.get(chrom)
    if rec is None and len(genome_dict) == 1:
        rec = next(iter(genome_dict.values()))
    if rec is None:
        return ""
    seq_len = len(rec.seq)
    ordered = sorted(exons, key=lambda x: x[0], reverse=(strand == "-"))
    chunks = []
    for s, e in ordered:
        cs = max(0, min(seq_len, s))
        ce = max(0, min(seq_len, e))
        if ce > cs:
            sub = rec.seq[cs:ce]
            if strand == "-":
                sub = sub.reverse_complement()
            chunks.append(str(sub).upper())
    return "".join(chunks)


def extract_span_seq(genome_dict, chrom, start, end, strand):
    rec = genome_dict.get(chrom)
    if rec is None and len(genome_dict) == 1:
        rec = next(iter(genome_dict.values()))
    if rec is None:
        return ""
    seq_len = len(rec.seq)
    cs = max(0, min(seq_len, start))
    ce = max(0, min(seq_len, end))
    if ce <= cs:
        return ""
    sub = rec.seq[cs:ce]
    if strand == "-":
        sub = sub.reverse_complement()
    return str(sub).upper()


def parse_cds_metadata(cds_path):
    """Read spliced CDS sequences and exon counts per gene key for fallback & trans-spliced reconciliation."""
    cds_info = {}
    if not os.path.exists(cds_path) or os.path.getsize(cds_path) == 0:
        return cds_info

    for rec in SeqIO.parse(cds_path, "fasta"):
        m = re.search(r"gene=([^\s]+)", rec.description, re.IGNORECASE)
        raw = m.group(1) if m else rec.id
        key, disp = clean_gene_name(raw)
        if key is None:
            continue
        m_ex = re.search(r"exons=(\d+)", rec.description, re.IGNORECASE)
        n_ex = int(m_ex.group(1)) if m_ex else 1
        seq_s = str(rec.seq).upper()
        prev = cds_info.get(key)
        if prev is None or (n_ex, len(seq_s)) > (prev["n_exons"], len(prev["seq"])):
            cds_info[key] = {"name": disp, "n_exons": n_ex, "seq": seq_s}
    return cds_info


def merge_origin_wrapped_loci(loci, genome_dict):
    """Merge feature halves split across circular origin [0, ...] and [..., L] back into 1 locus."""
    by_group = defaultdict(list)
    for idx, loc in enumerate(loci):
        by_group[(loc["chrom"], loc["gene_key"], loc["strand"])].append(idx)

    merged_indices = set()
    new_loci = []

    for (ch, gk, st), idxs in by_group.items():
        rec = genome_dict.get(ch)
        if rec is None or len(idxs) < 2:
            continue
        seq_len = len(rec.seq)
        at_start = [i for i in idxs if loci[i]["start"] == 0]
        at_end = [i for i in idxs if loci[i]["end"] == seq_len]
        if len(at_start) == 1 and len(at_end) == 1 and at_start[0] != at_end[0]:
            i0, iL = at_start[0], at_end[0]
            l0, lL = loci[i0], loci[iL]
            # The split at L | 0 divides one continuous exon into two halves, so subtract 1 from exon count
            n_ex = max(1, lL["n_exons"] + l0["n_exons"] - 1)
            combined_exons = list(lL["exons"]) + list(l0["exons"])
            if st == "-":
                spliced = l0["spliced_seq"] + lL["spliced_seq"]
                span_seq = l0["span_seq"] + lL["span_seq"]
            else:
                spliced = lL["spliced_seq"] + l0["spliced_seq"]
                span_seq = lL["span_seq"] + l0["span_seq"]

            merged_loc = dict(lL)
            merged_loc.update({
                "exons": combined_exons,
                "n_exons": n_ex,
                "n_introns": max(0, n_ex - 1),
                "span_len": lL["span_len"] + l0["span_len"],
                "spliced_seq": spliced,
                "span_seq": span_seq,
            })
            merged_indices.add(i0)
            merged_indices.add(iL)
            new_loci.append(merged_loc)

    out = [loc for idx, loc in enumerate(loci) if idx not in merged_indices]
    out.extend(new_loci)
    return out


def collapse_trans_spliced_loci(loci, organelle, cds_info):
    """Collapse distant fragments of known trans-spliced organellar genes into a single locus."""
    ts_genes = TRANS_SPLICED_BY_ORG.get(organelle.lower(), set())
    if not ts_genes:
        return loci

    kept = []
    ts_buckets = defaultdict(list)
    for loc in loci:
        if loc["gene_key"] in ts_genes:
            ts_buckets[loc["gene_key"]].append(loc)
        else:
            kept.append(loc)

    for gk, bucket in ts_buckets.items():
        if len(bucket) == 1:
            loc = bucket[0]
            cinfo = cds_info.get(gk)
            if cinfo and cinfo["n_exons"] > loc["n_exons"]:
                loc["n_exons"] = cinfo["n_exons"]
                loc["n_introns"] = max(0, cinfo["n_exons"] - 1)
            kept.append(loc)
            continue

        # Collapse multiple trans-spliced fragments into 1 biological gene locus
        primary = max(bucket, key=lambda x: (x["n_exons"], x["span_len"]))
        cinfo = cds_info.get(gk)
        if cinfo:
            n_ex = cinfo["n_exons"]
            spliced = cinfo["seq"]
        else:
            n_ex = sum(x["n_exons"] for x in bucket)
            spliced = "".join(x["spliced_seq"] for x in bucket)

        merged = dict(primary)
        merged.update({
            "n_exons": max(1, n_ex),
            "n_introns": max(0, n_ex - 1),
            "span_len": sum(x["span_len"] for x in bucket),
            "spliced_seq": spliced,
        })
        kept.append(merged)

    return kept


def load_sample_loci(sample_id, genome_path, bed_path, cds_path, organelle):
    genome_dict = {r.id: r for r in SeqIO.parse(genome_path, "fasta")} if os.path.exists(genome_path) else {}
    cds_info = parse_cds_metadata(cds_path)

    all_intervals = defaultdict(list)
    ftype_votes = defaultdict(Counter)
    display_votes = defaultdict(Counter)

    if os.path.exists(bed_path) and os.path.getsize(bed_path) > 0:
        with open(bed_path, "r") as fh:
            for raw_line in fh:
                if not raw_line.strip() or raw_line.startswith("#"):
                    continue
                parts = raw_line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                chrom = parts[0].strip()
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    continue
                if end < start:
                    start, end = end, start
                if end <= start:
                    continue

                ftype = parts[4].strip().lower() if len(parts) >= 5 and parts[4].strip() else "gene"
                if ftype in SKIP_FEATURE_TYPES:
                    continue

                key, disp = clean_gene_name(parts[3])
                if key is None:
                    continue

                strand = parts[5].strip() if len(parts) >= 6 and parts[5].strip() in ("+", "-") else "+"
                display_votes[key][disp] += 1
                ftype_votes[key][ftype] += 1
                all_intervals[key].append((chrom, start, end, strand, ftype == "gene"))

    bare_keys = [k for k in list(all_intervals.keys()) if re.match(r"^trn[a-z]{1,2}$", k)]
    for bk in bare_keys:
        matching_ac = [k for k in all_intervals.keys() if k.startswith(bk + "-")]
        if not matching_ac:
            continue
        remaining = []
        for ch, s, e, st, is_g in all_intervals[bk]:
            target = None
            for ak in matching_ac:
                for ach, as_, ae, _, _ in all_intervals[ak]:
                    if ach == ch and not (e + 50 < as_ or s - 50 > ae):
                        target = ak
                        break
                if target is not None:
                    break
            if target is not None:
                all_intervals[target].append((ch, s, e, st, is_g))
                ftype_votes[target].update(ftype_votes[bk])
            else:
                remaining.append((ch, s, e, st, is_g))
        if remaining:
            all_intervals[bk] = remaining
        else:
            del all_intervals[bk]

    max_intron_gap = 5000 if organelle.lower() == "plastome" else 15000
    loci = []

    for key, ivs in all_intervals.items():
        specific_fts = {ft: cnt for ft, cnt in ftype_votes[key].items() if ft in ("cds", "trna", "rrna")}
        primary_ft = max(specific_fts.items(), key=lambda x: x[1])[0] if specific_fts else "gene"
        fclass = classify_feature(key, primary_ft)
        disp = display_votes[key].most_common(1)[0][0] if display_votes[key] else key

        by_cs = defaultdict(list)
        for ch, s, e, st, is_g in ivs:
            by_cs[(ch, st)].append((s, e, is_g))

        for (ch, st), raw_ivs in by_cs.items():
            coord_has_gene = defaultdict(bool)
            for s, e, is_g in raw_ivs:
                if is_g:
                    coord_has_gene[(s, e)] = True
            uniq = sorted(coord_has_gene.keys() | {(s, e) for s, e, _ in raw_ivs})

            comps = []
            cur_comp = [uniq[0]]
            cur_end = uniq[0][1]
            for s, e in uniq[1:]:
                if s <= cur_end:
                    cur_comp.append((s, e))
                    cur_end = max(cur_end, e)
                else:
                    comps.append((cur_comp[0][0], cur_end, cur_comp))
                    cur_comp = [(s, e)]
                    cur_end = e
            comps.append((cur_comp[0][0], cur_end, cur_comp))

            atomic = []
            for cs, ce, civs in comps:
                has_parent_gene = any(coord_has_gene.get(iv, False) for iv in civs)
                leaves = []
                for s, e in sorted(civs, key=lambda x: (x[1] - x[0], x[0])):
                    contained = [lv for lv in leaves if s <= lv[0] and lv[1] <= e and (s, e) != lv]
                    if not contained:
                        ov = [i for i, lv in enumerate(leaves) if not (e <= lv[0] or s >= lv[1])]
                        if not ov:
                            leaves.append((s, e))
                        else:
                            ns = min([s] + [leaves[i][0] for i in ov])
                            ne = max([e] + [leaves[i][1] for i in ov])
                            leaves = [lv for i, lv in enumerate(leaves) if i not in ov]
                            leaves.append((ns, ne))
                leaves.sort()
                if fclass == "tRNA":
                    leaves = filter_abutting_trna_introns(leaves)
                atomic.append((cs, ce, leaves, len(leaves) >= 2, has_parent_gene))

            idx = 0
            while idx < len(atomic):
                bs, be, exs, is_comp, has_pg = atomic[idx]
                if is_comp:
                    l_start, l_end, l_exs = bs, be, list(exs)
                    idx += 1
                else:
                    cur_end = be
                    cur_exs = list(exs)
                    cur_has_pg = has_pg
                    j = idx + 1
                    while j < len(atomic):
                        ns, ne, nexs, ncomp, nhas_pg = atomic[j]
                        if ncomp:
                            break
                        gap = ns - cur_end
                        if fclass == "tRNA":
                            len1 = cur_exs[-1][1] - cur_exs[-1][0]
                            len2 = ne - ns
                            can_cluster = (min(len1, len2) < 65) and (max(len1, len2) <= 200) and (gap <= min(3000, max_intron_gap))
                        else:
                            can_cluster = (not cur_has_pg) and (not nhas_pg) and (gap <= max_intron_gap)

                        if can_cluster:
                            cur_end = max(cur_end, ne)
                            cur_exs.extend(nexs)
                            j += 1
                        else:
                            break
                    l_start, l_end, l_exs = bs, cur_end, cur_exs
                    idx = j

                spliced = extract_spliced_seq(genome_dict, ch, l_exs, st)
                span_seq = extract_span_seq(genome_dict, ch, l_start, l_end, st)
                loci.append({
                    "sample_id": sample_id,
                    "chrom": ch,
                    "start": l_start,
                    "end": l_end,
                    "strand": st,
                    "raw_key": key,
                    "raw_name": disp,
                    "gene_key": key,
                    "gene_name": disp,
                    "fclass": fclass,
                    "exons": l_exs,
                    "n_exons": len(l_exs),
                    "n_introns": max(0, len(l_exs) - 1),
                    "span_len": l_end - l_start,
                    "spliced_seq": spliced,
                    "span_seq": span_seq,
                })

    loci = merge_origin_wrapped_loci(loci, genome_dict)
    loci = collapse_trans_spliced_loci(loci, organelle, cds_info)

    present_keys = {loc["gene_key"] for loc in loci}
    for key, info in cds_info.items():
        if key in present_keys:
            continue
        seq_s = info["seq"]
        n_ex = max(1, info["n_exons"])
        loci.append({
            "sample_id": sample_id,
            "chrom": "cds_fallback",
            "start": 0,
            "end": len(seq_s),
            "strand": "+",
            "raw_key": key,
            "raw_name": info["name"],
            "gene_key": key,
            "gene_name": info["name"],
            "fclass": classify_feature(key, "cds"),
            "exons": [(0, len(seq_s))],
            "n_exons": n_ex,
            "n_introns": max(0, n_ex - 1),
            "span_len": len(seq_s),
            "spliced_seq": seq_s,
            "span_seq": seq_s,
        })

    return loci, display_votes


def run_blastn_tsv(query_fa, subject_fa, task, evalue):
    if not shutil.which("blastn"):
        return []
    with tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as tmp:
        out_path = tmp.name
    try:
        cmd = [
            "blastn",
            "-task", task,
            "-query", query_fa,
            "-subject", subject_fa,
            "-dust", "no",
            "-soft_masking", "false",
            "-evalue", str(evalue),
            "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send qlen slen bitscore",
            "-out", out_path,
        ]
        res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            print(f"[WARNING] blastn failed (code {res.returncode}): {res.stderr.strip()}", file=sys.stderr)
            return []
        hits = []
        if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            with open(out_path, "r") as fh:
                for line in fh:
                    c = line.strip().split("\t")
                    if len(c) < 11:
                        continue
                    hits.append({
                        "qid": c[0],
                        "sid": c[1],
                        "pident": float(c[2]),
                        "length": int(c[3]),
                        "qstart": int(c[4]),
                        "qend": int(c[5]),
                        "sstart": int(c[6]),
                        "send": int(c[7]),
                        "qlen": int(c[8]),
                        "slen": int(c[9]),
                        "bitscore": float(c[10]),
                    })
        return hits
    finally:
        if os.path.exists(out_path):
            os.remove(out_path)


def merged_cov_len(intervals):
    if not intervals:
        return 0
    ivs = sorted((min(a, b), max(a, b)) for a, b in intervals)
    tot = 0
    cs, ce = ivs[0]
    for s, e in ivs[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    tot += ce - cs + 1
    return tot


def reconcile_loci_by_sequence(all_loci, n_samples):
    reconcile_log = []
    if not shutil.which("blastn") or n_samples < 2:
        return reconcile_log

    with tempfile.TemporaryDirectory() as tmpdir:
        # Stage 1: Sequence-based bare tRNA -> trnX-NNN reconciliation
        ref_trnas = {}
        for loc in all_loci:
            if loc["fclass"] == "tRNA" and re.match(r"^trn[a-z]{1,2}-[acgu]{3}$", loc["gene_key"]):
                seq = loc["spliced_seq"]
                if 50 <= len(seq) <= 130:
                    rk = (loc["gene_key"], loc["sample_id"])
                    if rk not in ref_trnas or loc["n_exons"] > ref_trnas[rk][1]:
                        ref_trnas[rk] = (loc["gene_name"], loc["n_exons"], seq)

        bare_trna_idxs = [
            i for i, loc in enumerate(all_loci)
            if loc["fclass"] == "tRNA" and re.match(r"^trn[a-z]{1,2}$", loc["gene_key"]) and len(loc["spliced_seq"]) >= 40
        ]

        if ref_trnas and bare_trna_idxs:
            q_fa = os.path.join(tmpdir, "bare_trna_q.fa")
            s_fa = os.path.join(tmpdir, "ref_trna_s.fa")
            subj_meta = {}
            with open(s_fa, "w") as fh:
                for sidx, ((gkey, sid), (gname, nex, seq)) in enumerate(sorted(ref_trnas.items())):
                    tag = f"S{sidx}"
                    subj_meta[tag] = (gkey, gname, nex, len(seq))
                    fh.write(f">{tag}\n{seq}\n")
            with open(q_fa, "w") as fh:
                for qidx in bare_trna_idxs:
                    fh.write(f">Q{qidx}\n{all_loci[qidx]['spliced_seq']}\n")

            hits = run_blastn_tsv(q_fa, s_fa, task="blastn-short", evalue="1e-3")
            by_q_s = defaultdict(list)
            for h in hits:
                by_q_s[(h["qid"], h["sid"])].append(h)

            by_q = defaultdict(list)
            for (qid, sid), hlist in by_q_s.items():
                qidx = int(qid[1:])
                loc = all_loci[qidx]
                sgkey, sgname, snex, slen = subj_meta[sid]
                same_aa = sgkey.startswith(loc["gene_key"] + "-")
                q_cov_bp = merged_cov_len([(h["qstart"], h["qend"]) for h in hlist])
                s_cov_bp = merged_cov_len([(h["sstart"], h["send"]) for h in hlist])
                eff_cov = max(q_cov_bp / max(1, hlist[0]["qlen"]), s_cov_bp / max(1, slen))
                tot_len = sum(h["length"] for h in hlist)
                w_pid = sum(h["pident"] * h["length"] for h in hlist) / max(1, tot_len)
                tot_bits = sum(h["bitscore"] for h in hlist)

                if same_aa and w_pid >= 70.0 and eff_cov >= 0.55:
                    bonus = 5.0 if (snex > 1) == (loc["n_exons"] > 1) else 0.0
                    by_q[qidx].append((tot_bits + bonus, w_pid, eff_cov, sgkey, sgname))
                elif (not same_aa) and w_pid >= 88.0 and eff_cov >= 0.80:
                    by_q[qidx].append((tot_bits, w_pid, eff_cov, sgkey, sgname))

            for qidx, cands in by_q.items():
                cands.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
                _, pid, cov, new_key, new_name = cands[0]
                loc = all_loci[qidx]
                old_name = loc["gene_name"]
                loc["gene_key"] = new_key
                loc["gene_name"] = new_name
                reconcile_log.append({
                    "sample_id": loc["sample_id"],
                    "chrom": loc["chrom"],
                    "start": loc["start"],
                    "end": loc["end"],
                    "raw_name": old_name,
                    "reconciled_name": new_name,
                    "action": "trna_sequence_match",
                    "pident": round(pid, 2),
                    "coverage_pct": round(cov * 100.0, 1),
                    "introns_before": loc["n_introns"],
                    "introns_after": loc["n_introns"],
                })

        # Stage 2: Orphan/synonym CDS & rRNA sequence reconciliation
        gene_samples = defaultdict(set)
        sample_gene_keys = defaultdict(set)
        for loc in all_loci:
            gene_samples[loc["gene_key"]].add(loc["sample_id"])
            sample_gene_keys[loc["sample_id"]].add(loc["gene_key"])

        canon_refs = {}
        orphan_idxs = []
        for idx, loc in enumerate(all_loci):
            if loc["fclass"] == "tRNA":
                continue
            occ = len(gene_samples[loc["gene_key"]])
            seq = loc["spliced_seq"]
            if len(seq) < 60:
                continue
            if occ >= max(2, (n_samples + 1) // 2):
                rk = (loc["gene_key"], loc["sample_id"])
                if rk not in canon_refs or len(seq) > len(canon_refs[rk][2]):
                    canon_refs[rk] = (loc["gene_name"], loc["fclass"], seq)
            elif occ < n_samples:
                orphan_idxs.append(idx)

        if canon_refs and orphan_idxs:
            q_fa = os.path.join(tmpdir, "orphan_cds_q.fa")
            s_fa = os.path.join(tmpdir, "canon_cds_s.fa")
            subj_meta = {}
            with open(s_fa, "w") as fh:
                for sidx, ((gkey, sid), (gname, fcl, seq)) in enumerate(sorted(canon_refs.items())):
                    tag = f"C{sidx}"
                    subj_meta[tag] = (gkey, gname, fcl, len(seq))
                    fh.write(f">{tag}\n{seq}\n")
            with open(q_fa, "w") as fh:
                for qidx in orphan_idxs:
                    fh.write(f">Q{qidx}\n{all_loci[qidx]['spliced_seq']}\n")

            hits = run_blastn_tsv(q_fa, s_fa, task="blastn", evalue="1e-10")
            by_q = defaultdict(list)
            for h in hits:
                qidx = int(h["qid"][1:])
                loc = all_loci[qidx]
                sgkey, sgname, sfcl, slen = subj_meta[h["sid"]]
                if sgkey == loc["gene_key"] or sfcl != loc["fclass"]:
                    continue
                if sgkey in sample_gene_keys[loc["sample_id"]]:
                    continue
                if len(gene_samples[sgkey]) <= len(gene_samples[loc["gene_key"]]):
                    continue
                cov = h["length"] / max(1, min(h["qlen"], slen))
                if h["pident"] >= 75.0 and h["length"] >= 60 and cov >= 0.50:
                    by_q[qidx].append((h["bitscore"], h["pident"], cov, sgkey, sgname))

            for qidx, cands in by_q.items():
                cands.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
                _, pid, cov, new_key, new_name = cands[0]
                loc = all_loci[qidx]
                if new_key in sample_gene_keys[loc["sample_id"]]:
                    continue
                old_name = loc["gene_name"]
                loc["gene_key"] = new_key
                loc["gene_name"] = new_name
                sample_gene_keys[loc["sample_id"]].add(new_key)
                reconcile_log.append({
                    "sample_id": loc["sample_id"],
                    "chrom": loc["chrom"],
                    "start": loc["start"],
                    "end": loc["end"],
                    "raw_name": old_name,
                    "reconciled_name": new_name,
                    "action": "cds_rrna_sequence_match",
                    "pident": round(pid, 2),
                    "coverage_pct": round(cov * 100.0, 1),
                    "introns_before": loc["n_introns"],
                    "introns_after": loc["n_introns"],
                })

        # Stage 3: Sequence-based intron recovery for unsplit single-block loci
        spliced_intron_refs = {}
        for loc in all_loci:
            if loc["n_introns"] >= 1 and len(loc["spliced_seq"]) >= 45:
                gk = loc["gene_key"]
                prev = spliced_intron_refs.get(gk)
                if prev is None or (loc["n_exons"], len(loc["spliced_seq"])) > (prev[1], len(prev[0])):
                    spliced_intron_refs[gk] = (loc["spliced_seq"], loc["n_exons"], loc["fclass"])

        for loc in all_loci:
            gk = loc["gene_key"]
            if loc["n_introns"] >= 1 or gk not in spliced_intron_refs:
                continue
            ref_seq, ref_exons, _ = spliced_intron_refs[gk]
            span_seq = loc["span_seq"]
            if not span_seq:
                continue

            if loc["fclass"] == "tRNA":
                is_cand = len(span_seq) >= max(160, int(len(ref_seq) * 2.0))
                task = "blastn-short"
                evalue = "1e-2"
                min_hsp_len = 15
            else:
                is_cand = len(span_seq) >= int(len(ref_seq) * 1.25) and (len(span_seq) - len(ref_seq)) >= 120
                task = "blastn"
                evalue = "1e-5"
                min_hsp_len = 25

            if not is_cand:
                continue

            q_fa = os.path.join(tmpdir, "intron_ref_q.fa")
            s_fa = os.path.join(tmpdir, "intron_span_s.fa")
            with open(q_fa, "w") as fh:
                fh.write(f">ref\n{ref_seq}\n")
            with open(s_fa, "w") as fh:
                fh.write(f">span\n{span_seq}\n")

            hits = run_blastn_tsv(q_fa, s_fa, task=task, evalue=evalue)
            fwd_hits = [
                h for h in hits
                if h["sstart"] < h["send"] and h["pident"] >= 70.0 and h["length"] >= min_hsp_len
            ]
            if len(fwd_hits) < 2:
                continue

            fwd_hits.sort(key=lambda h: (h["bitscore"], h["length"]), reverse=True)
            chosen = []
            for h in fwd_hits:
                conflict = False
                for c in chosen:
                    q_ov = min(h["qend"], c["qend"]) - max(h["qstart"], c["qstart"]) + 1
                    s_ov = min(h["send"], c["send"]) - max(h["sstart"], c["sstart"]) + 1
                    if q_ov > 10 or s_ov > 10:
                        conflict = True
                        break
                    if (h["qstart"] < c["qstart"]) != (h["sstart"] < c["sstart"]):
                        conflict = True
                        break
                if not conflict:
                    chosen.append(h)

            if len(chosen) < 2:
                continue

            chosen.sort(key=lambda h: h["sstart"])
            intron_gaps = sum(1 for a, b in zip(chosen, chosen[1:]) if (b["sstart"] - a["send"] - 1) >= 80)
            q_cov = merged_cov_len([(h["qstart"], h["qend"]) for h in chosen]) / max(1, len(ref_seq))
            w_pid = sum(h["pident"] * h["length"] for h in chosen) / max(1, sum(h["length"] for h in chosen))

            if intron_gaps >= 1 and q_cov >= 0.60:
                old_intr = loc["n_introns"]
                loc["n_introns"] = intron_gaps
                loc["n_exons"] = intron_gaps + 1
                reconcile_log.append({
                    "sample_id": loc["sample_id"],
                    "chrom": loc["chrom"],
                    "start": loc["start"],
                    "end": loc["end"],
                    "raw_name": loc["raw_name"],
                    "reconciled_name": loc["gene_name"],
                    "action": "sequence_intron_recovery",
                    "pident": round(w_pid, 2),
                    "coverage_pct": round(q_cov * 100.0, 1),
                    "introns_before": old_intr,
                    "introns_after": intron_gaps,
                })

    return reconcile_log


def main():
    args = parse_arguments()
    if not (len(args.samples) == len(args.genomes) == len(args.beds) == len(args.cds_files)):
        print("[ERROR] Mismatched counts for --samples, --genomes, --beds, and --cds_files.", file=sys.stderr)
        sys.exit(1)

    all_loci = []
    for sid, gen_p, bed_p, cds_p in zip(args.samples, args.genomes, args.beds, args.cds_files):
        loci, _ = load_sample_loci(sid, gen_p, bed_p, cds_p, args.organelle)
        all_loci.extend(loci)

    reconcile_log = reconcile_loci_by_sequence(all_loci, len(args.samples))

    sample_stats = {sid: {} for sid in args.samples}
    global_class = defaultdict(Counter)
    final_votes = defaultdict(Counter)

    for loc in all_loci:
        sid = loc["sample_id"]
        gk = loc["gene_key"]
        final_votes[gk][loc["gene_name"]] += 1
        global_class[gk][loc["fclass"]] += 1

        entry = sample_stats[sid].get(gk)
        if entry is None:
            sample_stats[sid][gk] = {
                "copy_count": 1,
                "max_exons": loc["n_exons"],
                "max_introns": loc["n_introns"],
                "feature_class": loc["fclass"],
            }
        else:
            entry["copy_count"] += 1
            entry["max_exons"] = max(entry["max_exons"], loc["n_exons"])
            entry["max_introns"] = max(entry["max_introns"], loc["n_introns"])

    all_keys = sorted(global_class.keys())
    canon_name = {k: final_votes[k].most_common(1)[0][0] if final_votes[k] else k for k in all_keys}
    canon_class = {k: global_class[k].most_common(1)[0][0] for k in all_keys}
    canon_group = {k: classify_gene_category(canon_name[k], args.organelle, canon_class[k]) for k in all_keys}

    cat_order = get_category_order(args.organelle)
    cat_rank = {c: i for i, c in enumerate(cat_order)}
    ordered_keys = sorted(
        all_keys,
        key=lambda k: (cat_rank.get(canon_group[k], 99), canon_group[k], canon_name[k].lower())
    )

    long_rows = []
    copy_matrix = []
    intron_matrix = []

    for k in ordered_keys:
        gname = canon_name[k]
        fclass = canon_class[k]
        fgroup = canon_group[k]

        copy_row = {"gene": gname, "feature_class": fclass, "functional_group": fgroup}
        intron_row = {"gene": gname, "feature_class": fclass, "functional_group": fgroup}
        has_any_intron = False

        for sid in args.samples:
            info = sample_stats[sid].get(k)
            if info is None:
                cc, me, mi, st = 0, 0, 0, "Absent"
            else:
                cc = info["copy_count"]
                me = info["max_exons"]
                mi = info["max_introns"]
                st = "Single-copy" if cc == 1 else "Duplicated"
                if mi > 0:
                    has_any_intron = True

            copy_row[sid] = cc
            intron_row[sid] = mi if cc > 0 else "NA"

            long_rows.append({
                "sample_id": sid,
                "gene": gname,
                "feature_class": fclass,
                "functional_group": fgroup,
                "copy_count": cc,
                "max_exons": me,
                "max_introns": mi,
                "status": st,
            })

        copy_matrix.append(copy_row)
        if has_any_intron:
            intron_matrix.append(intron_row)

    summary_rows = []
    for sid in args.samples:
        st_map = sample_stats[sid]
        n_uniq = len(st_map)
        n_tot = sum(v["copy_count"] for v in st_map.values())
        n_cds = sum(1 for k in st_map if canon_class[k] == "CDS")
        n_trna = sum(1 for k in st_map if canon_class[k] == "tRNA")
        n_rrna = sum(1 for k in st_map if canon_class[k] == "rRNA")
        n_dup = sum(1 for v in st_map.values() if v["copy_count"] >= 2)
        n_intr = sum(1 for v in st_map.values() if v["max_introns"] >= 1)
        n_miss = len(ordered_keys) - n_uniq

        summary_rows.append({
            "sample_id": sid,
            "unique_genes": n_uniq,
            "total_gene_copies": n_tot,
            "unique_cds": n_cds,
            "unique_trna": n_trna,
            "unique_rrna": n_rrna,
            "duplicated_genes": n_dup,
            "intron_containing_genes": n_intr,
            "absent_vs_pangenome": n_miss,
        })

    long_fields = [
        "sample_id", "gene", "feature_class", "functional_group",
        "copy_count", "max_exons", "max_introns", "status",
    ]
    mat_fields = ["gene", "feature_class", "functional_group"] + list(args.samples)
    sum_fields = [
        "sample_id", "unique_genes", "total_gene_copies",
        "unique_cds", "unique_trna", "unique_rrna",
        "duplicated_genes", "intron_containing_genes", "absent_vs_pangenome",
    ]
    rec_fields = [
        "sample_id", "chrom", "start", "end", "raw_name", "reconciled_name",
        "action", "pident", "coverage_pct", "introns_before", "introns_after",
    ]

    with open(f"{args.organelle}_gene_content_long.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=long_fields, delimiter="\t")
        w.writeheader()
        w.writerows(long_rows)

    with open(f"{args.organelle}_gene_copy_matrix.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=mat_fields, delimiter="\t")
        w.writeheader()
        w.writerows(copy_matrix)

    with open(f"{args.organelle}_intron_matrix.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=mat_fields, delimiter="\t")
        w.writeheader()
        w.writerows(intron_matrix)

    with open(f"{args.organelle}_gene_content_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sum_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    with open(f"{args.organelle}_gene_reconciliation.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=rec_fields, delimiter="\t")
        w.writeheader()
        w.writerows(reconcile_log)

    print(
        f"[GENE_CONTENT] {args.organelle}: {len(ordered_keys)} pan-genes across {len(args.samples)} samples "
        f"({len(intron_matrix)} intron-containing genes; {len(reconcile_log)} sequence reconciliations)."
    )


if __name__ == "__main__":
    main()
