#!/usr/bin/env python3
# =============================================================================
# Helper:     extract_orthologs.py
# Project:    onychophora-vitellogenin
# Purpose:    CDS of one query protein from a miniprot GFF: the highest-scoring mRNA for each query,
#             its CDS pieces fetched with `samtools faidx` and joined in transcript orientation; rejected if the
#             translation has internal stops, the CDS length is not a multiple of 3, or it covers < MINCOV of the query.
# Usage:      extract_orthologs.py <miniprot.gff> <target.fna> <min_query_cov> <qlen.tsv> > hits.tsv
#             (query, cds, cov, note[, longest in-frame piece, its coverage] for frameshift models)
#             extract_orthologs.py --test
# Author:     Sergio Marchant        Date: 2026-11-16
# =============================================================================
import re
import subprocess
import sys

CODE = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def translate(s):
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def longest_open_segment(s):
    """longest stretch of whole codons without a stop codon in the frame of the CDS start (frame 0 of the miniprot
    span): the frame is broken after a frameshift, so stops appear there; miniprot can report a frameshifted model
    as one CDS feature. Other frames are not used (they do not encode the aligned protein)."""
    best = ""
    for f in (0,):
        seg = ""
        for i in range(f, len(s) - 2, 3):
            c = s[i:i + 3]
            if CODE.get(c, "X") == "*":
                best = seg if len(seg) > len(best) else best; seg = ""
            else:
                seg += c
        best = seg if len(seg) > len(best) else best
    return best


def parse(gff):
    """{mRNA id: dict(score, strand, target, qstart, qend, qlen?, cds=[(ctg, start, end)])}"""
    m = {}
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        if f[2] == "mRNA":
            t = attr["Target"].split()
            m[attr["ID"]] = dict(score=float(f[5]), strand=f[6], query=t[0], qs=int(t[1]), qe=int(t[2]), cds=[],
                                 fs="Frameshift" in attr)
        elif f[2] == "CDS":
            m[attr["Parent"]]["cds"].append((f[0], int(f[3]), int(f[4])))
    return m


def fetch(fna, ctg, a, b):
    out = subprocess.run(["samtools", "faidx", fna, f"{ctg}:{a}-{b}"], capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()


def best_cds(models, fna, qlen, mincov):
    rows = {}
    for mid, d in sorted(models.items(), key=lambda x: -x[1]["score"]):
        q = d["query"]
        if q in rows:
            continue
        pieces = sorted(d["cds"], key=lambda x: x[1])
        s = "".join(fetch(fna, *p) for p in pieces)
        if d["strand"] == "-":
            s = revcomp(s)
        prot = translate(s).rstrip("*")
        cov = (d["qe"] - d["qs"] + 1) / qlen[q]
        note = "ok"
        extra = ""
        if d["fs"]:
            # longest in-frame CDS piece (the frameshift splits the model), kept as fallback if the correction is
            # rejected; its query coverage is approximated by its length in codons
            span = "".join(fetch(fna, *p) for p in pieces)
            span = revcomp(span) if d["strand"] == "-" else span
            seg = longest_open_segment(span)
            extra = f"\t{seg}\t{len(seg) / 3 / qlen[q]:.3f}"
            # whole aligned span (frameshift bases included) for proovframe; transcript orientation
            ctg = pieces[0][0]
            s = fetch(fna, ctg, pieces[0][1], pieces[-1][2])
            s = revcomp(s) if d["strand"] == "-" else s
            note = "frameshift"
        elif len(s) % 3:
            note = "length not multiple of 3"
        elif "*" in prot:
            note = "internal stop"
        elif cov < mincov:
            note = f"coverage {cov:.2f}"
        rows[q] = (s[:len(s) - len(s) % 3] if note == "ok" else s, cov, note + extra)
    return rows


def test():
    assert translate("ATGTTTTAA") == "MF*" and revcomp("ATGC") == "GCAT"
    assert longest_open_segment("TAGTAGTAGATGAAACCCGGG") == "ATGAAACCCGGG"   # frame 0, after three stops
    assert longest_open_segment("ATGAAACCCTGAGG") == "ATGAAACCC"              # prefix before the broken frame
    print("extract_orthologs.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test(); sys.exit()
    gff, fna, mincov = sys.argv[1], sys.argv[2], float(sys.argv[3])
    qlen = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[4])) if len(sys.argv) > 4 else {}
    qlen = {k: int(v) for k, v in qlen.items()}
    for q, (s, cov, note) in best_cds(parse(gff), fna, qlen, mincov).items():
        print(f"{q}\t{s}\t{cov:.3f}\t{note}")
