#!/usr/bin/env python3
import argparse
import os
import re
import sys
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

GENERIC_PLACEHOLDERS = {
    "unnamed", "na", "none", ".", "gene", "cds", "trna", "rrna",
    "exon", "intron", "misc_feature", "repeat_region", "source",
    "region", "regulatory", "orf", "unknown",
}

SKIP_FEATURE_TYPES = {
    "intron", "repeat_region", "misc_feature", "source", "region",
    "regulatory", "ncrna", "origin", "rep_origin", "mat_peptide",
    "sig_peptide", "transit_peptide", "5'utr", "3'utr", "promoter",
}

RRNA_ALIASES = {
    "16s": "rrn16", "16srrna": "rrn16", "rrn16": "rrn16", "rrn16s": "rrn16", "rrs": "rrn16",
    "23s": "rrn23", "23srrna": "rrn23", "rrn23": "rrn23", "rrn23s": "rrn23", "rrl": "rrn23",
    "45s": "rrn4.5", "4.5s": "rrn4.5", "4.5srrna": "rrn4.5", "45srrna": "rrn4.5",
    "rrn4.5": "rrn4.5", "rrn4.5s": "rrn4.5", "rrn45": "rrn4.5",
    "5s": "rrn5", "5srrna": "rrn5", "rrn5": "rrn5", "rrn5s": "rrn5", "rrf": "rrn5",
    "18s": "rrn18", "18srrna": "rrn18", "rrn18": "rrn18", "rrn18s": "rrn18",
    "rns": "rrn18", "rrns": "rrn18", "ssu": "rrn18", "ssurrna": "rrn18",
    "26s": "rrn26", "26srrna": "rrn26", "rrn26": "rrn26", "rrn26s": "rrn26",
    "rnl": "rrn26", "rrnl": "rrn26", "lsu": "rrn26", "lsurrna": "rrn26",
}

GENE_SYNONYMS = {
    "ycf3": "pafI", "pafi": "pafI",
    "ycf4": "pafII", "pafii": "pafII",
    "psbn": "pbf1", "pbf1": "pbf1",
    "clpp1": "clpP", "clpp": "clpP",
    "lhba": "psbZ", "psbz": "psbZ",
    "cytb": "cob",
    "orfx": "mttB", "mttb": "mttB",
    "rps12_3end": "rps12", "rps12_5end": "rps12",
    "rps12-3end": "rps12", "rps12-5end": "rps12",
    "rps12a": "rps12", "rps12b": "rps12",
}

AA_TO_AA1 = {
    "ala": "A", "alanine": "A",
    "arg": "R", "arginine": "R",
    "asn": "N", "asparagine": "N",
    "asp": "D", "aspartic": "D", "aspartate": "D",
    "cys": "C", "cysteine": "C",
    "gln": "Q", "glutamine": "Q",
    "glu": "E", "glutamic": "E", "glutamate": "E",
    "gly": "G", "glycine": "G",
    "his": "H", "histidine": "H",
    "ile": "I", "isoleucine": "I",
    "leu": "L", "leucine": "L",
    "lys": "K", "lysine": "K",
    "met": "M", "methionine": "M",
    "fmet": "fM", "formylmethionine": "fM", "imet": "fM",
    "phe": "F", "phenylalanine": "F",
    "pro": "P", "proline": "P",
    "ser": "S", "serine": "S",
    "thr": "T", "threonine": "T",
    "trp": "W", "tryptophan": "W",
    "tyr": "Y", "tyrosine": "Y",
    "val": "V", "valine": "V",
}


def extract_gbk_anticodon(qualifiers):
    for ac_str in qualifiers.get("anticodon", []):
        m = re.search(r"seq\s*:\s*([acgut]{3})", str(ac_str), re.IGNORECASE)
        if m:
            return m.group(1).upper().replace("T", "U")
    for prod in qualifiers.get("product", []):
        m = re.search(r"\(([acgut]{3})\)", str(prod), re.IGNORECASE)
        if m:
            return m.group(1).upper().replace("T", "U")
    for note in qualifiers.get("note", []):
        m = re.search(r"anticodon[\s:=]+([acgut]{3})\b", str(note), re.IGNORECASE)
        if m:
            return m.group(1).upper().replace("T", "U")
    return None


def canonicalize_gene_name(raw_name, feat_type="", anticodon_hint=None):
    if not raw_name:
        return None
    name = str(raw_name).strip()
    name = re.sub(r"^gene=", "", name, flags=re.IGNORECASE).strip()
    name_clean = re.sub(r"\s+", " ", name).strip()
    name_clean = re.sub(r"([_-](copy|exon|part|frag)\d*)$", "", name_clean, flags=re.IGNORECASE)
    name_clean = re.sub(r"(_\d+)$", "", name_clean).strip()

    low = name_clean.lower()
    if not low or low in GENERIC_PLACEHOLDERS:
        return None

    if low in GENE_SYNONYMS:
        return GENE_SYNONYMS[low]

    compact = re.sub(r"[^a-z0-9.]", "", low)
    if compact in RRNA_ALIASES:
        return RRNA_ALIASES[compact]

    ft_low = (feat_type or "").strip().lower()
    if ft_low == "rrna" or "ribosomal rna" in low or "rrna" in low:
        m_s = re.search(r"(\d+(?:\.\d+)?)\s*s\b", low)
        if m_s:
            cand = f"rrn{m_s.group(1)}"
            return RRNA_ALIASES.get(cand, cand)

    m_trna = re.match(r"^trna[-_\s]*([a-z]{3,16})(?:[-_\s(]*([acgut]{3})\)?)?$", low)
    if not m_trna:
        m_trna = re.match(r"^([a-z]{3,16})[-_\s]*trna(?:[-_\s(]*([acgut]{3})\)?)?$", low)
    if m_trna:
        aa_word = m_trna.group(1)
        ac = m_trna.group(2) or anticodon_hint
        if aa_word in AA_TO_AA1:
            aa1 = AA_TO_AA1[aa_word]
            return f"trn{aa1}-{ac.upper().replace('T', 'U')}" if ac else f"trn{aa1}"

    m_trn = re.match(r"^(trn[a-z]{1,2})[-_\s(]+([acgut]{3})\)?$", low)
    if m_trn:
        prefix = m_trn.group(1)
        aa_part = prefix[3:]
        aa_fmt = aa_part[0].upper() if len(aa_part) == 1 else (aa_part[0].lower() + aa_part[1:].upper())
        ac = m_trn.group(2).upper().replace("T", "U")
        return f"trn{aa_fmt}-{ac}"

    m_bare = re.match(r"^trn([a-z]{1,2})$", low)
    if m_bare:
        aa_part = m_bare.group(1)
        aa_fmt = aa_part[0].upper() if len(aa_part) == 1 else (aa_part[0].lower() + aa_part[1:].upper())
        if anticodon_hint:
            return f"trn{aa_fmt}-{anticodon_hint.upper().replace('T', 'U')}"
        return f"trn{aa_fmt}"

    safe = re.sub(r"\s+", "_", name_clean)
    if safe.lower() in GENE_SYNONYMS:
        return GENE_SYNONYMS[safe.lower()]
    return None if safe.lower() in GENERIC_PLACEHOLDERS else safe


def canonicalize_ftype(raw_ftype, gene_name):
    ft = (raw_ftype or "").strip().lower()
    if ft in SKIP_FEATURE_TYPES:
        return None
    if ft == "gene":
        return "gene"
    if ft == "cds":
        return "CDS"
    if ft == "trna":
        return "tRNA"
    if ft == "rrna":
        return "rRNA"
    if ft in ("pseudogene", "pseudo"):
        return "pseudogene"
    if ft in ("exon", ".", "") or re.fullmatch(r"\d+(\.\d+)?", ft):
        g = gene_name.lower()
        if g.startswith("rrn"):
            return "rRNA"
        if g.startswith("trn"):
            return "tRNA"
        return "CDS" if ft == "exon" else "gene"
    return None


def filter_abutting_trna_introns(parts):
    if len(parts) < 3:
        return parts
    ordered = sorted(parts, key=lambda p: (int(p.start), int(p.end)))
    keep = []
    for i, part in enumerate(ordered):
        s, e = int(part.start), int(part.end)
        if 0 < i < len(ordered) - 1 and (e - s) > 200:
            ps, pe = int(ordered[i - 1].start), int(ordered[i - 1].end)
            ns, ne = int(ordered[i + 1].start), int(ordered[i + 1].end)
            if (pe - ps) <= 150 and (ne - ns) <= 150 and abs(s - pe) <= 2 and abs(ns - e) <= 2:
                continue
        keep.append(part)
    return keep


def subtract_introns_from_span(span_s, span_e, intron_ivs):
    clipped = []
    for s, e in intron_ivs:
        cs, ce = max(span_s, s), min(span_e, e)
        if cs > span_s and ce < span_e and ce > cs:
            clipped.append((cs, ce))
    if not clipped:
        return []
    clipped.sort()
    merged = [clipped[0]]
    for s, e in clipped[1:]:
        if s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))

    exons = []
    cur = span_s
    for is_, ie in merged:
        if is_ > cur:
            exons.append((cur, is_))
        cur = ie
    if span_e > cur:
        exons.append((cur, span_e))
    return exons if len(exons) >= 2 else []


def merge_overlapping_gene_spans(rows):
    """Merge strictly overlapping duplicate 'gene' or 'pseudogene' spans for the same (chrom, gene, type, strand)."""
    other = [r for r in rows if r[4] not in ("gene", "pseudogene")]
    groups = defaultdict(list)
    for r in rows:
        if r[4] in ("gene", "pseudogene"):
            groups[(r[0], r[3].lower(), r[4], r[5])].append(r)

    merged = []
    for grows in groups.values():
        grows.sort(key=lambda r: (r[1], r[2]))
        cur = list(grows[0])
        for r in grows[1:]:
            if r[1] < cur[2]:
                cur[2] = max(cur[2], r[2])
            else:
                merged.append(cur)
                cur = list(r)
        merged.append(cur)

    return other + merged


def clean_gene_key(name):
    if not name:
        return "unnamed"
    cleaned = re.sub(r"[^a-zA-Z0-9]", "", str(name)).lower()
    return cleaned if cleaned else "unnamed"


def is_valid_file(path):
    if not path or path == "None":
        return False
    bn = os.path.basename(path)
    if bn.startswith(("NO_FASTA_", "NO_GBK_", "NO_BED_")):
        return False
    return os.path.isfile(path) and os.path.getsize(path) > 0


def standardize_contig_ids(records, sample_id, organelle):
    safe_prefix = re.sub(r"[^a-zA-Z0-9._-]", "_", f"{sample_id}_{organelle}")
    id_map = {}
    new_records = []
    n = len(records)

    for idx, rec in enumerate(records, start=1):
        old_id = rec.id
        new_id = safe_prefix if n == 1 else f"{safe_prefix}_contig{idx}"
        id_map[old_id] = new_id
        new_records.append(SeqRecord(rec.seq, id=new_id, name=new_id, description=""))

    return new_records, id_map


def extract_circular_seq(seq_rec, start, end, strand):
    try:
        if start <= end:
            sub_seq = seq_rec.seq[start:end]
        else:
            sub_seq = seq_rec.seq[start:] + seq_rec.seq[:end]
        if strand == "-":
            sub_seq = sub_seq.reverse_complement()
        return sub_seq
    except Exception:
        return Seq("")


def cluster_bed_exons(entries, max_intron_gap=10000):
    ordered = sorted(entries, key=lambda x: (x["start"], x["end"]))
    clusters = []
    curr_cluster = [ordered[0]]
    curr_end = ordered[0]["end"]

    for entry in ordered[1:]:
        if entry["start"] - curr_end <= max_intron_gap:
            curr_cluster.append(entry)
            curr_end = max(curr_end, entry["end"])
        else:
            clusters.append(curr_cluster)
            curr_cluster = [entry]
            curr_end = entry["end"]

    clusters.append(curr_cluster)
    return clusters


def standardize_bed_rows(raw_rows):
    """Unified BED cleanup applied identically to both GenBank and FASTA+BED inputs."""
    explicit_introns = defaultdict(list)
    cleaned = []

    for chrom, start, end, raw_name, raw_ftype, strand in raw_rows:
        if end < start:
            start, end = end, start
        if end <= start:
            continue

        ft_low = (raw_ftype or "").strip().lower()
        st = strand.strip() if strand and strand.strip() in ("+", "-") else "+"

        if ft_low == "intron":
            cname = canonicalize_gene_name(raw_name, "")
            if cname:
                explicit_introns[(chrom, cname.lower(), st)].append((start, end))
            continue

        if ft_low in SKIP_FEATURE_TYPES:
            continue

        cname = canonicalize_gene_name(raw_name, ft_low)
        if not cname:
            continue

        ftype = canonicalize_ftype(ft_low, cname)
        if not ftype:
            continue

        cleaned.append([chrom, start, end, cname, ftype, st])

    if explicit_introns:
        extra_exons = []
        by_gene_key = defaultdict(list)
        pseudo_by_key = defaultdict(list)
        for row in cleaned:
            key = (row[0], row[3].lower(), row[5])
            if row[4] == "pseudogene":
                pseudo_by_key[key].append((row[1], row[2]))
            else:
                by_gene_key[key].append(row)

        for (ch, gkey, st), intr_ivs in explicit_introns.items():
            grows = by_gene_key.get((ch, gkey, st), [])
            if not grows:
                continue
            ps_ivs = pseudo_by_key.get((ch, gkey, st), [])
            spec_type = "rRNA" if gkey.startswith("rrn") else ("tRNA" if gkey.startswith("trn") else "CDS")
            for row in grows:
                gs, ge = row[1], row[2]
                if any(ps < ge and pe > gs for ps, pe in ps_ivs):
                    continue
                has_nested = any(
                    r is not row and gs <= r[1] and r[2] <= ge and (r[1], r[2]) != (gs, ge)
                    for r in grows
                )
                if has_nested:
                    continue
                exons = subtract_introns_from_span(gs, ge, intr_ivs)
                if exons:
                    row[4] = "gene"
                    for es, ee in exons:
                        extra_exons.append([ch, es, ee, row[3], spec_type, st])
        cleaned.extend(extra_exons)

    ac_trnas = defaultdict(list)
    for row in cleaned:
        nm = row[3]
        if re.match(r"^trn[a-zA-Z]{1,2}-[ACGU]{3}$", nm):
            bare = nm.split("-")[0].lower()
            ac_trnas[(row[0], bare)].append((row[1], row[2], nm))

    for row in cleaned:
        nm = row[3]
        if re.match(r"^trn[a-zA-Z]{1,2}$", nm):
            for s2, e2, target_nm in ac_trnas.get((row[0], nm.lower()), []):
                if not (row[2] + 50 < s2 or row[1] - 50 > e2):
                    row[3] = target_nm
                    break

    cleaned = merge_overlapping_gene_spans(cleaned)

    by_gene = defaultdict(list)
    for idx, row in enumerate(cleaned):
        if row[4] == "pseudogene":
            continue
        by_gene[(row[0], row[3].lower(), row[5])].append(idx)

    for (ch, gkey, st), idxs in by_gene.items():
        if len(idxs) < 2:
            continue
        coords = [(cleaned[i][1], cleaned[i][2], i) for i in idxs]
        spec_type = "rRNA" if gkey.startswith("rrn") else ("tRNA" if gkey.startswith("trn") else "CDS")
        for s, e, i in coords:
            children = [
                (cs, ce, ci) for cs, ce, ci in coords
                if ci != i and s <= cs and ce <= e and (cs, ce) != (s, e)
            ]
            if len(children) >= 2:
                children.sort()
                disjoint = [children[0]]
                for cs, ce, ci in children[1:]:
                    if cs >= disjoint[-1][1]:
                        disjoint.append((cs, ce, ci))
                if len(disjoint) >= 2:
                    cleaned[i][4] = "gene"
                    for _, _, ci in children:
                        if cleaned[ci][4] == "gene":
                            cleaned[ci][4] = spec_type

    cleaned = merge_overlapping_gene_spans(cleaned)

    if any(r[4] == "CDS" for r in cleaned):
        typed_by_gene = defaultdict(list)
        typed_exact = set()
        for r in cleaned:
            if r[4] in ("CDS", "tRNA", "rRNA"):
                typed_by_gene[(r[0], r[3].lower())].append((r[1], r[2]))
                typed_exact.add((r[0], r[1], r[2], r[5]))
        for r in cleaned:
            if r[4] == "gene":
                ivs = typed_by_gene.get((r[0], r[3].lower()), [])
                has_child = (r[0], r[1], r[2], r[5]) in typed_exact or any(
                    cs < r[2] and ce > r[1] for cs, ce in ivs
                )
                if not has_child:
                    g_low = r[3].lower()
                    if g_low.startswith("trn"):
                        r[4] = "tRNA"
                    elif g_low.startswith("rrn"):
                        r[4] = "rRNA"
                    else:
                        r[4] = "pseudogene"


    cleaned = merge_overlapping_gene_spans(cleaned)

    ftype_rank = {"gene": 0, "CDS": 1, "rRNA": 2, "tRNA": 3, "pseudogene": 4}
    dedup = sorted(
        {tuple(r) for r in cleaned},
        key=lambda r: (r[0], r[1], -r[2], ftype_rank.get(r[4], 9), r[3].lower()),
    )
    return dedup


def main():
    parser = argparse.ArgumentParser(description="Genome preparation supporting GenBank and FASTA+BED.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--organelle", default="organelle")
    parser.add_argument("--fasta", default=None)
    parser.add_argument("--gbk", default=None)
    parser.add_argument("--bed", default=None)
    parser.add_argument("--max-intron-gap", type=int, default=10000)
    args = parser.parse_args()

    sample_id = args.sample_id
    organelle = args.organelle.strip().lower()
    has_fasta = is_valid_file(args.fasta)
    has_gbk = is_valid_file(args.gbk)
    has_bed = is_valid_file(args.bed)

    if not has_fasta and not has_gbk and not has_bed:
        print(f"Error for sample {sample_id}: No valid input files provided!", file=sys.stderr)
        sys.exit(1)

    raw_bed_rows = []
    cds_records = []
    copy_counts = Counter()

    if has_gbk:
        records = list(SeqIO.parse(args.gbk, "genbank"))
        if not records:
            print(f"Error for sample {sample_id}: GenBank file contains no records.", file=sys.stderr)
            sys.exit(1)

        clean_records, id_map = standardize_contig_ids(records, sample_id, organelle)
        SeqIO.write(clean_records, "genome.fasta", "fasta")

        for record in records:
            chrom = id_map[record.id]

            locus_to_ncrna = {}
            coord_to_ncrna = {}
            for feat in record.features:
                if feat.type not in ("rRNA", "tRNA"):
                    continue
                if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
                    continue
                ac_hint = extract_gbk_anticodon(feat.qualifiers) if feat.type == "tRNA" else None
                raw_cand = (
                    feat.qualifiers.get("gene", [None])[0]
                    or feat.qualifiers.get("product", [None])[0]
                    or feat.qualifiers.get("locus_tag", [None])[0]
                )
                nc_name = canonicalize_gene_name(raw_cand, feat.type, anticodon_hint=ac_hint)
                if nc_name:
                    ltag = feat.qualifiers.get("locus_tag", [None])[0]
                    if ltag:
                        locus_to_ncrna[ltag] = nc_name
                    coord_to_ncrna[(int(feat.location.start), int(feat.location.end))] = nc_name

            for feat in record.features:
                if feat.type not in ("gene", "CDS", "tRNA", "rRNA"):
                    continue
                is_pseudo = ("pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers)
                out_ftype = "pseudogene" if is_pseudo else feat.type

                ltag = feat.qualifiers.get("locus_tag", [None])[0]
                ckey = (int(feat.location.start), int(feat.location.end))
                ac_hint = extract_gbk_anticodon(feat.qualifiers) if feat.type in ("tRNA", "gene") else None

                enriched = None if is_pseudo else (locus_to_ncrna.get(ltag) or coord_to_ncrna.get(ckey))
                if enriched and feat.type in ("gene", "tRNA", "rRNA"):
                    safe_name = enriched
                else:
                    raw_name = (
                        feat.qualifiers.get("gene", [None])[0]
                        or feat.qualifiers.get("product", [None])[0]
                        or ltag
                    )
                    safe_name = canonicalize_gene_name(raw_name, feat.type, anticodon_hint=ac_hint)

                if not safe_name:
                    continue

                parts = list(feat.location.parts) if hasattr(feat.location, "parts") else [feat.location]
                if feat.type == "tRNA":
                    parts = filter_abutting_trna_introns(parts)

                if out_ftype in ("gene", "pseudogene") and len(parts) > 1:
                    strands = {("+" if (p.strand is None or p.strand >= 0) else "-") for p in parts}
                    span_s = min(int(p.start) for p in parts)
                    span_e = max(int(p.end) for p in parts)
                    if len(strands) == 1 and (span_e - span_s) <= args.max_intron_gap:
                        raw_bed_rows.append((chrom, span_s, span_e, safe_name, out_ftype, next(iter(strands))))
                    else:
                        for part in parts:
                            p_strand = "+" if (part.strand is None or part.strand >= 0) else "-"
                            raw_bed_rows.append((chrom, int(part.start), int(part.end), safe_name, out_ftype, p_strand))
                else:
                    for part in parts:
                        p_strand = "+" if (part.strand is None or part.strand >= 0) else "-"
                        raw_bed_rows.append((chrom, int(part.start), int(part.end), safe_name, out_ftype, p_strand))

                if feat.type == "CDS" and not is_pseudo:
                    gkey = clean_gene_key(safe_name)
                    if gkey == "unnamed":
                        continue
                    try:
                        full_cds_seq = feat.extract(record.seq)
                    except Exception as exc:
                        print(f"[WARNING] {sample_id}: failed to extract CDS '{safe_name}': {exc}", file=sys.stderr)
                        continue

                    if len(full_cds_seq) == 0:
                        continue

                    copy_counts[gkey] += 1
                    copy_idx = copy_counts[gkey]
                    min_start = min(int(p.start) for p in parts)
                    max_end = max(int(p.end) for p in parts)
                    strand_set = {p.strand for p in parts if p.strand is not None}
                    if strand_set == {1}:
                        strand_lbl = "+"
                    elif strand_set == {-1}:
                        strand_lbl = "-"
                    else:
                        strand_lbl = "mixed"

                    fid = f"{chrom}_{safe_name}_CDS_copy{copy_idx}_{min_start}_{max_end}_{strand_lbl}"
                    desc = f"gene={safe_name} type=CDS copy={copy_idx} exons={len(parts)} location=[{min_start}:{max_end}]"
                    cds_records.append(SeqRecord(full_cds_seq, id=fid, description=desc))

        bed_rows = standardize_bed_rows(raw_bed_rows)

    elif has_fasta and has_bed:
        records = list(SeqIO.parse(args.fasta, "fasta"))
        if not records:
            print(f"Error for sample {sample_id}: FASTA file contains no records.", file=sys.stderr)
            sys.exit(1)

        clean_records, id_map = standardize_contig_ids(records, sample_id, organelle)
        SeqIO.write(clean_records, "genome.fasta", "fasta")

        single_contig_target = clean_records[0].id if len(clean_records) == 1 else None

        with open(args.bed, "r") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                raw_chrom = parts[0].strip()
                mapped_chrom = id_map.get(raw_chrom, single_contig_target)
                if mapped_chrom is None:
                    continue
                try:
                    s_int = int(parts[1])
                    e_int = int(parts[2])
                except ValueError:
                    continue
                raw_name = parts[3].strip()
                raw_ftype = parts[4].strip() if len(parts) >= 5 and parts[4].strip() else "gene"
                strand = parts[5].strip() if len(parts) >= 6 and parts[5].strip() in ("+", "-") else "+"
                raw_bed_rows.append((mapped_chrom, s_int, e_int, raw_name, raw_ftype, strand))

        bed_rows = standardize_bed_rows(raw_bed_rows)

        genome_dict = {r.id: r for r in clean_records}
        cds_groups = defaultdict(list)
        gene_spans = defaultdict(list)

        for chrom, start, end, name, ftype, strand in bed_rows:
            if chrom not in genome_dict:
                continue
            gkey = clean_gene_key(name)
            if gkey == "unnamed":
                continue
            if ftype == "CDS":
                cds_groups[(chrom, gkey, strand)].append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "name": name,
                    "gkey": gkey,
                    "strand": strand,
                })
            elif ftype == "gene":
                span = (start, end)
                if span not in gene_spans[(chrom, gkey, strand)]:
                    gene_spans[(chrom, gkey, strand)].append(span)

        for (chrom, gkey, strand), entries in cds_groups.items():
            seq_rec = genome_dict[chrom]
            spans = sorted(
                gene_spans.get((chrom, gkey, strand), []),
                key=lambda sp: (sp[1] - sp[0], sp[0]),
            )

            clusters = []
            if spans:
                assigned = defaultdict(list)
                unassigned = []
                for entry in entries:
                    matched_span = None
                    for sp in spans:
                        if sp[0] <= entry["start"] and entry["end"] <= sp[1]:
                            matched_span = sp
                            break
                    if matched_span is not None:
                        assigned[matched_span].append(entry)
                    else:
                        unassigned.append(entry)

                for sp in sorted(assigned.keys()):
                    clusters.append(assigned[sp])
                if unassigned:
                    clusters.extend(cluster_bed_exons(unassigned, max_intron_gap=args.max_intron_gap))
            else:
                clusters = cluster_bed_exons(entries, max_intron_gap=args.max_intron_gap)

            for cluster in clusters:
                if strand == "-":
                    cluster.sort(key=lambda x: x["start"], reverse=True)
                else:
                    cluster.sort(key=lambda x: x["start"])

                full_cds_seq = Seq("")
                for entry in cluster:
                    full_cds_seq += extract_circular_seq(seq_rec, entry["start"], entry["end"], strand)

                if len(full_cds_seq) == 0:
                    continue

                copy_counts[gkey] += 1
                copy_idx = copy_counts[gkey]
                min_start = min(e["start"] for e in cluster)
                max_end = max(e["end"] for e in cluster)
                orig_name = cluster[0]["name"]

                fid = f"{chrom}_{orig_name}_CDS_copy{copy_idx}_{min_start}_{max_end}_{strand}"
                desc = f"gene={orig_name} type=CDS copy={copy_idx} exons={len(cluster)} location=[{min_start}:{max_end}]"
                cds_records.append(SeqRecord(full_cds_seq, id=fid, description=desc))
    else:
        print(
            f"Error for sample {sample_id}: Invalid input combination. Provide either gbk OR (fasta + bed).",
            file=sys.stderr,
        )
        sys.exit(1)

    with open("annotations.bed", "w") as bed_file:
        for chrom, start, end, name, ftype, strand in bed_rows:
            bed_file.write(f"{chrom}\t{start}\t{end}\t{name}\t{ftype}\t{strand}\n")

    SeqIO.write(cds_records, "CDS.fasta", "fasta")
    print(
        f"[PREPARE_GENOME] {sample_id} ({organelle}): {len(bed_rows)} standardized BED features, "
        f"{len(cds_records)} CDS records ({len(copy_counts)} unique genes)."
    )


if __name__ == "__main__":
    main()
