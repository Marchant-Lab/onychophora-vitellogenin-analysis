#!/usr/bin/env python3
# =============================================================================
# Helper:     relax_power.py (used by 34_relax_power.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Parametric simulation of a focal gene for the power of RELAX. Codon alignments are simulated with pyvolve
#             (MG94 with the GTR rates of the HyPhy fit, F3x4 codon frequencies of the real alignment) on the real tree
#             and branch lengths (RELAX null fit), with the three-class omega distribution of the RELAX null model on
#             reference (and unclassified) branches and omega^k on test branches, i.e. the RELAX model with a chosen
#             true k. Branch lengths are multiplied by a calibration factor (HyPhy and pyvolve use different units;
#             fitted in the step by refitting k = 1 replicates).
#   simulate: relax_power.py sim <relax.json> <aln.fasta> <k> <seed> <scale> <out.fasta>
#   summary:  relax_power.py summary <sim_dir> <observed_k> <out.tsv>        (sim_dir/k<k>/r<seed>/relax.json)
#   scale:    relax_power.py scale <relax.json> <sim_dir>                   (tree length real / median refitted, k = 1)
#   test:     relax_power.py --test
# Environment: conda "onychophora-sim" (envs/onychophora-sim.yml: pyvolve, numpy, biopython)
# Author:     Sergio Marchant        Date: 2026-11-29
# =============================================================================
import glob, io, json, os, sys

STOPS = {"TAA", "TAG", "TGA"}
NULL = "RELAX null"


def f3x4(seqs):
    """F3x4 codon frequencies (61 sense codons, pyvolve order) from position-specific nucleotide frequencies"""
    from pyvolve.genetics import Genetics
    cnt = [{b: 1e-6 for b in "ACGT"} for _ in range(3)]
    for s in seqs:
        for i in range(0, len(s) - 2, 3):
            c = s[i:i + 3]
            if set(c) <= set("ACGT") and c not in STOPS:
                for p in range(3):
                    cnt[p][c[p]] += 1
    fr = [{b: v / sum(c.values()) for b, v in c.items()} for c in cnt]
    codons = Genetics().codons
    raw = [fr[0][c[0]] * fr[1][c[1]] * fr[2][c[2]] for c in codons]
    return [x / sum(raw) for x in raw]


def newick(clade, bl, sets, scale):
    """pyvolve newick: every branch carries its model, #test# or #ref# (unclassified -> ref)"""
    if clade.clades:
        s = "(" + ",".join(newick(c, bl, sets, scale) for c in clade.clades) + ")"
    else:
        s = clade.name
    if clade.name in bl:   # the root has no branch
        s += f":{bl[clade.name] * scale:.8f}#{'test' if sets[clade.name] == 'Test' else 'ref'}#"
    return s


def build(js, k, scale):
    """-> (pyvolve tree string, ref omegas, test omegas, proportions, mu) from a RELAX JSON"""
    from Bio import Phylo
    tree = Phylo.read(io.StringIO(js["input"]["trees"]["0"] + ";"), "newick")
    bl = {n: v[NULL] for n, v in js["branch attributes"]["0"].items()}
    sets = js["tested"]["0"]
    rd = js["fits"][NULL]["Rate Distributions"]["Reference"]
    cl = [rd[i] for i in sorted(rd, key=int)]
    w = [c["omega"] for c in cl]; p = [c["proportion"] for c in cl]
    g = js["fits"]["Nucleotide GTR"]["Rate Distributions"]
    mu = {}
    for x, y in ["AC", "AG", "AT", "CG", "CT", "GT"]:
        mu[x + y] = mu[y + x] = g[f"Substitution rate from nucleotide {x} to nucleotide {y}"]
    return newick(tree.root, bl, sets, scale) + ";", w, [x ** k for x in w], p, mu


def simulate(js_path, aln, k, seed, scale, out):
    import numpy as np
    import pyvolve
    js = json.load(open(js_path))
    real = read_fasta(aln)
    tr, w, wt, p, mu = build(js, k, scale)
    freqs = f3x4(list(real.values()))
    np.random.seed(seed)
    ref = pyvolve.Model("MG", {"omega": w, "mu": mu, "state_freqs": freqs}, rate_probs=p, neutral_scaling=True, name="ref")
    test = pyvolve.Model("MG", {"omega": wt, "mu": mu, "state_freqs": freqs}, rate_probs=p, neutral_scaling=True, name="test")
    part = pyvolve.Partition(models=[ref, test], size=js["input"]["number of sites"], root_model_name="ref")
    ev = pyvolve.Evolver(partitions=part, tree=pyvolve.read_tree(tree=tr))
    ev(seqfile=out, ratefile=None, infofile=None)
    # same missing data as the real alignment: codons that are gaps or ambiguous there become gaps
    sim = read_fasta(out)
    with open(out, "w") as fh:
        for name, seq in sim.items():
            fh.write(f">{name}\n{mask(seq, real[name])}\n")


def read_fasta(path):
    d, name = {}, None
    for l in open(path):
        if l.startswith(">"):
            name = l[1:].strip(); d[name] = ""
        else:
            d[name] += l.strip().upper()
    return d


def mask(sim, real):
    """codon-wise: keep the simulated codon only where the real codon is fully A/C/G/T"""
    return "".join(sim[i:i + 3] if set(real[i:i + 3]) <= set("ACGT") else "---" for i in range(0, len(sim), 3))


def load(f):
    try:
        t = json.load(open(f))["test results"]
        return t["relaxation or intensification parameter"], t["p-value"]
    except (OSError, ValueError, KeyError):
        return None


def summary(d, kobs, out):
    rows = []
    for kd in sorted(glob.glob(f"{d}/k*"), key=lambda x: -float(x.split("/k")[-1])):
        ktrue = float(kd.split("/k")[-1])
        res = [r for r in (load(f) for f in glob.glob(f"{kd}/r*/relax.json")) if r]
        if not res:
            continue
        n = len(res)
        ks = sorted(r[0] for r in res)
        rows.append([ktrue, n,
                     sum(1 for kk, pp in res if pp < 0.05 and kk < 1) / n,      # relaxation detected
                     sum(1 for kk, pp in res if pp < 0.05 and kk > 1) / n,      # intensification detected
                     ks[n // 2], sum(1 for kk in ks if kk >= kobs) / n])
    with open(out, "w") as fh:
        fh.write("true_k\treplicates\tdetected_relaxation_p<0.05\tdetected_intensification_p<0.05\tmedian_estimated_k\t"
                 f"share_estimated_k>=observed_{kobs}\n")
        for r in rows:
            fh.write(f"{r[0]:g}\t{r[1]}\t{r[2]:.3f}\t{r[3]:.3f}\t{r[4]:.3f}\t{r[5]:.3f}\n")


def scale(js_path, d):
    """tree length of the real RELAX null fit / mean tree length refitted on k = 1 simulations"""
    real = sum(v[NULL] for v in json.load(open(js_path))["branch attributes"]["0"].values())
    fits = []
    for f in glob.glob(f"{d}/r*/relax.json"):
        try:
            fits.append(sum(v[NULL] for v in json.load(open(f))["branch attributes"]["0"].values()))
        except (OSError, ValueError, KeyError):
            pass
    fits.sort()
    print(f"{real / fits[len(fits) // 2]:.6f}")   # median: a few boundary fits give extreme tree lengths


def test():
    from Bio import Phylo
    js = {"input": {"trees": {"0": "((A,B)N1,C,D)"}}, "tested": {"0": {"A": "Test", "B": "Test", "N1": "Test", "C": "Reference", "D": "Unclassified"}},
          "branch attributes": {"0": {x: {NULL: 0.1} for x in ("A", "B", "N1", "C", "D")}},
          "fits": {NULL: {"Rate Distributions": {"Reference": {"0": {"omega": 0.1, "proportion": 0.9}, "1": {"omega": 2.0, "proportion": 0.1}}}},
                   "Nucleotide GTR": {"Rate Distributions": {f"Substitution rate from nucleotide {x} to nucleotide {y}": 1.0 for x, y in ["AC", "AG", "AT", "CG", "CT", "GT"]}}}}
    tr, w, wt, p, mu = build(js, 0.5, 2.0)
    assert tr == "((A:0.20000000#test#,B:0.20000000#test#):0.20000000#test#,C:0.20000000#ref#,D:0.20000000#ref#);", tr
    assert abs(wt[0] - 0.1 ** 0.5) < 1e-12 and wt[1] == 2.0 ** 0.5 and p == [0.9, 0.1] and mu["GA"] == 1.0
    assert mask("AAACCCGGG", "AA-CCCNGG") == "---CCC---"
    fr = f3x4(["ATGAAATTT", "ATGAAGTTC"])
    assert len(fr) == 61 and abs(sum(fr) - 1) < 1e-9
    print("relax_power.py: tests OK")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--test":
        test()
    elif a[0] == "sim":
        simulate(a[1], a[2], float(a[3]), int(a[4]), float(a[5]), a[6])
    elif a[0] == "summary":
        summary(a[1], float(a[2]), a[3])
    elif a[0] == "scale":
        scale(a[1], a[2])
