#!/usr/bin/env python3
# =============================================================================
# Helper:     codon_align.py
# Project:    onychophora-vitellogenin
# Purpose:    Codon alignment for the selection tests: CDS translated (standard code), proteins aligned with
#             MAFFT (L-INS-i), alignment back-translated codon by codon; terminal stop removed, internal stop or
#             ambiguous codons masked (NNN) so that HyPhy/codeml accept them; sequences renamed through a map.
# Usage:      codon_align.py <cds.fna> <out_prefix> [name_map.tsv]   -> <out_prefix>.aln.fasta, .aln.phy
#             codon_align.py --test
# Author:     Sergio Marchant        Date: 2026-11-17
# =============================================================================
import subprocess
import sys

CODE = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def read(path):
    seqs, name = {}, None
    for l in open(path):
        if l.startswith(">"):
            name = l[1:].strip().split()[0]; seqs[name] = []
        else:
            seqs[name].append(l.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def clean_codons(s):
    s = s[:len(s) - len(s) % 3]
    cod = [s[i:i + 3] for i in range(0, len(s), 3)]
    if cod and CODE.get(cod[-1]) == "*":
        cod = cod[:-1]
    return ["NNN" if CODE.get(c, "X") in ("*", "X") else c for c in cod]


def backtranslate(aln_prot, codons):
    out, i = [], 0
    for aa in aln_prot:
        if aa == "-":
            out.append("---")
        else:
            out.append(codons[i]); i += 1
    assert i == len(codons), (i, len(codons))
    return "".join(out)


def test():
    cod = clean_codons("ATGTAAGGGTAG")
    assert cod == ["ATG", "NNN", "GGG"], cod
    assert backtranslate("M-XG", cod) == "ATG---NNNGGG"
    print("codon_align.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test(); sys.exit()
    cds, prefix = sys.argv[1], sys.argv[2]
    names = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[3])) if len(sys.argv) > 3 else {}
    seqs = {names.get(k, k): clean_codons(v) for k, v in read(cds).items()}
    prot = "".join(f">{k}\n{''.join('X' if c == 'NNN' else CODE[c] for c in v)}\n" for k, v in seqs.items())
    aln = subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", "-"], input=prot,
                         capture_output=True, text=True, check=True).stdout
    al, name = {}, None
    for l in aln.splitlines():
        if l.startswith(">"):
            name = l[1:].strip(); al[name] = ""
        else:
            al[name] += l.strip().upper()
    nuc = {k: backtranslate(v, seqs[k]) for k, v in al.items()}
    L = len(next(iter(nuc.values())))
    open(prefix + ".aln.fasta", "w").write("".join(f">{k}\n{v}\n" for k, v in nuc.items()))
    open(prefix + ".aln.phy", "w").write(f" {len(nuc)} {L}\n" + "".join(f"{k}  {v}\n" for k, v in nuc.items()))
