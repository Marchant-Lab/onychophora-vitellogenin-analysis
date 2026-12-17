#!/usr/bin/env python3
# =============================================================================
# Helper:     frameshift_fix.py
# Project:    onychophora-vitellogenin
# Purpose:    Step 26: accept or reject the frameshift corrections that proovframe made to
#             ortholog CDS regions flagged by miniprot. A correction is accepted only where an indel is a plausible
#             sequencing/assembly error: the edited base (or a neighbour) lies in a run of >= 3 identical bases or next
#             to an N. If any correction of a sequence fails, the sequence is rejected. Every codon touched by an
#             accepted correction is masked (NNN), so no base is invented. Decisions go to a table for review.
# Usage:      frameshift_fix.py <in.fna> <proovframe_fixed.fna> <out.fna> <corrections.tsv>   |   --test
# Author:     Sergio Marchant        Date: 2026-11-16
# =============================================================================
import difflib
import sys


def read(path):
    seqs, name = {}, None
    for l in open(path):
        if l.startswith(">"):
            name = l[1:].strip(); seqs[name] = []
        else:
            seqs[name].append(l.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def run_len(s, i):
    """length of the run of identical bases containing position i."""
    if not 0 <= i < len(s):
        return 0
    a = b = i
    while a > 0 and s[a - 1] == s[i]:
        a -= 1
    while b < len(s) - 1 and s[b + 1] == s[i]:
        b += 1
    return b - a + 1


def indel_error_context(orig, i):
    """an indel at/around original position i is a plausible sequencing/assembly error: homopolymer >= 3 or an N within 1 base."""
    near = [j for j in (i - 1, i, i + 1) if 0 <= j < len(orig)]
    return any(orig[j] == "N" for j in near) or any(run_len(orig, j) >= 3 for j in near)


def correct(orig, fixed):
    """(accepted, masked_sequence, edits) for one sequence; edits = [(op, orig_pos, fixed_pos, context_ok)]."""
    edits = []
    for op, i1, i2, j1, j2 in difflib.SequenceMatcher(None, orig, fixed, autojunk=False).get_opcodes():
        if op == "equal":
            continue
        if op == "replace" or (i2 - i1) > 2 or (j2 - j1) > 2:      # only 1–2 base indels are frameshift fixes
            edits.append((op, i1, j1, False)); continue
        edits.append((op, i1, j1, indel_error_context(orig, i1)))
    if not edits or not all(e[3] for e in edits):
        return False, orig, edits
    s = list(fixed)
    for _, _, j, _ in edits:
        c = min(j, len(s) - 1) // 3
        s[3 * c:3 * c + 3] = "NNN"
    return True, "".join(s), edits


def main(inp, fixed_path, out, table):
    seqs, fixed = read(inp), read(fixed_path)
    with open(out, "w") as fo, open(table, "a") as ft:
        for h, s in seqs.items():
            if h not in fixed:
                ft.write(f"{h}\tno proovframe output\t0\t\t\n"); continue
            ok, new, edits = correct(s, fixed[h])
            ft.write("\t".join(map(str, [h, "accepted" if ok else "rejected", len(edits),
                                         ",".join(f"{e[0]}@{e[1] + 1}" for e in edits), ",".join(str(e[3]) for e in edits)])) + "\n")
            if ok:
                fo.write(f">{h}\n{new}\n")


def test():
    orig = "ATGAAAAGGCCC"            # extra A in an A-homopolymer
    ok, s, e = correct(orig, "ATGAAAGGCCC")
    assert ok and len(s) == 11 and s[3:6] == "NNN" and e[0][3], (ok, s, e)
    ok, s, e = correct("ATGCGTACC", "ATGCTACC")   # deletion outside any homopolymer/N: rejected
    assert not ok and s == "ATGCGTACC"
    print("frameshift_fix.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test()
    else:
        main(*sys.argv[1:5])
