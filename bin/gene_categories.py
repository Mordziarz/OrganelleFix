#!/usr/bin/env python3
import re

PLASTOME_CATEGORY_ORDER = [
    "Photosystem I",
    "Photosystem II",
    "Cytochrome b6f",
    "ATP synthase",
    "NADH dehydrogenase",
    "Rubisco",
    "RNA polymerase",
    "Ribosomal proteins (SSU)",
    "Ribosomal proteins (LSU)",
    "Other plastid CDS",
    "Ribosomal RNA",
    "Transfer RNA",
]

MITOGENOME_CATEGORY_ORDER = [
    "Complex I (nad)",
    "Complex II (sdh)",
    "Complex III (cob)",
    "Complex IV (cox)",
    "ATP synthase",
    "Cytochrome c biogenesis",
    "Ribosomal proteins (SSU)",
    "Ribosomal proteins (LSU)",
    "Other mito CDS",
    "Ribosomal RNA",
    "Transfer RNA",
]


def get_category_order(organelle="plastome"):
    org = (organelle or "plastome").strip().lower()
    if org in ("plastome", "chloroplast", "plastid", "cp"):
        return PLASTOME_CATEGORY_ORDER
    return MITOGENOME_CATEGORY_ORDER


def classify_gene_category(gene_name, organelle="plastome", feat_class=None):
    """Unified functional gene classification shared across all OrganelleFix modules."""
    fc = (feat_class or "").strip().lower()
    g = re.sub(r"[^a-zA-Z0-9]", "", str(gene_name or "")).lower()
    org = (organelle or "plastome").strip().lower()

    if fc == "rrna" or g.startswith("rrn"):
        return "Ribosomal RNA"
    if fc == "trna" or g.startswith("trn"):
        return "Transfer RNA"

    if org in ("plastome", "chloroplast", "plastid", "cp"):
        if re.match(r"^psa[a-z0-9]*$", g) or g in ("pafi", "pafii", "ycf3", "ycf4"):
            return "Photosystem I"
        if re.match(r"^psb[a-z0-9]*$", g) or g == "pbf1":
            return "Photosystem II"
        if re.match(r"^pet[a-z0-9]*$", g):
            return "Cytochrome b6f"
        if re.match(r"^atp[a-z0-9]*$", g):
            return "ATP synthase"
        if re.match(r"^ndh[a-z0-9]*$", g):
            return "NADH dehydrogenase"
        if g == "rbcl":
            return "Rubisco"
        if re.match(r"^rpo[a-z0-9]*$", g):
            return "RNA polymerase"
        if re.match(r"^rps[a-z0-9]*$", g):
            return "Ribosomal proteins (SSU)"
        if re.match(r"^rpl[a-z0-9]*$", g):
            return "Ribosomal proteins (LSU)"
        return "Other plastid CDS"

    if re.match(r"^nad[0-9]+[a-z]*$", g):
        return "Complex I (nad)"
    if re.match(r"^sdh[a-z0-9]*$", g):
        return "Complex II (sdh)"
    if re.match(r"^cob[0-9]*$", g) or g == "cytb":
        return "Complex III (cob)"
    if re.match(r"^cox[0-9]+[a-z]*$", g):
        return "Complex IV (cox)"
    if re.match(r"^atp[0-9]+[a-z]*$", g):
        return "ATP synthase"
    if g.startswith("ccm"):
        return "Cytochrome c biogenesis"
    if re.match(r"^rps[a-z0-9]*$", g):
        return "Ribosomal proteins (SSU)"
    if re.match(r"^rpl[a-z0-9]*$", g):
        return "Ribosomal proteins (LSU)"
    return "Other mito CDS"
