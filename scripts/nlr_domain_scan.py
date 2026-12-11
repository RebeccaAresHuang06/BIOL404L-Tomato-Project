# nlr_domain_scan.py -- written by Claude (AI)
# Finds NLR genes among the genes in this project and records their protein domains.
# Re-written when the repository was organized: the scan was first run step by step
# during the analysis, and this script repeats the same two steps in one file.
# Running it gives the same table as results/NLR_domain_scan.tsv.
#
# Inputs (download first, see README):
#   GCF_036512215.1_SLM_r2.1_protein.faa.gz   NCBI RefSeq proteins
#   GCF_036512215.1_SLM_r2.1_genomic.gff.gz   NCBI RefSeq annotation (protein -> gene)
#   hmms/<Pfam ID>.hmm                          Pfam HMMs from InterPro (11 files)
#
# Step 1: search every tomato protein with the Pfam NB-ARC HMM (PF00931), E < 1e-5,
#         and keep NP_ proteins (the ones encoded by the NM_ transcripts that Salmon quantified).
# Step 2: scan those NP_ proteins with 11 Pfam HMMs (hmmscan, E <= 1e-2).
#         NLR = NB-ARC + at least one LRR domain; type comes from the N-terminal domain.
#
# Usage: python nlr_domain_scan.py <protein.faa.gz> <genomic.gff.gz> <hmm folder> <output.tsv>

import sys, glob, gzip, os
import pyhmmer

prot_faa, gff, hmm_dir, out_tsv = sys.argv[1:5]
alphabet = pyhmmer.easel.Alphabet.amino()

LRR = {"LRR_1", "LRR_8", "LRR_14", "LRR_3", "LRR_4"}
TIR = {"TIR", "TIR_2"}

def name(x):
    return x.decode() if isinstance(x, bytes) else x

# protein -> gene, from the CDS lines of the GFF
p2g = {}
for line in gzip.open(gff, "rt"):
    if line.startswith("#"):
        continue
    f = line.split("\t")
    if len(f) < 9 or f[2] != "CDS":
        continue
    a = dict(kv.split("=", 1) for kv in f[8].strip().split(";") if "=" in kv)
    pid = a.get("protein_id")
    if pid and pid not in p2g:
        p2g[pid] = a.get("gene")

with pyhmmer.easel.SequenceFile(prot_faa, digital=True, alphabet=alphabet) as sf:
    seqs = sf.read_block()

# ---- Step 1: NB-ARC search over all proteins ----
with pyhmmer.plan7.HMMFile(os.path.join(hmm_dir, "PF00931.hmm")) as hf:
    nbarc = list(hf)
hit_prot = set()
for hits in pyhmmer.hmmsearch(nbarc, seqs, E=1e-5):
    for h in hits:
        if h.included:
            hit_prot.add(name(h.name))

genes_all = {p2g[p] for p in hit_prot if p in p2g}
np_prot = sorted(p for p in hit_prot if p.startswith("NP_"))
print("Step 1: proteins with NB-ARC:", len(hit_prot), "| genes:", len(genes_all))
print("        NP_ proteins:", len(np_prot), "| genes:", len({p2g[p] for p in np_prot}))

# ---- Step 2: domain scan of the NP_ proteins ----
hmms = []
for f in sorted(glob.glob(os.path.join(hmm_dir, "*.hmm"))):
    with pyhmmer.plan7.HMMFile(f) as hf:
        hmms.extend(list(hf))

by_name = {name(s.name): s for s in seqs}
block = pyhmmer.easel.DigitalSequenceBlock(alphabet, [by_name[p] for p in np_prot])

rows = []
for hits in pyhmmer.hmmscan(block, hmms, E=1e-2):
    prot = name(hits.query.name)
    doms = [name(h.name) for h in hits if h.included for d in h.domains.included]
    has_nbarc = "NB-ARC" in doms
    n_lrr = sum(1 for d in doms if d in LRR)
    if "Rx_N" in doms:
        nterm = "CC (Rx_N)"
    elif any(d in TIR for d in doms):
        nterm = "TIR"
    elif "RPW8" in doms:
        nterm = "RPW8"
    else:
        nterm = "none found"
    if has_nbarc and n_lrr > 0:
        nlr_type = {"CC (Rx_N)": "CC-NLR", "TIR": "TIR-NLR", "RPW8": "RPW8-NLR"}.get(
            nterm, "NLR (N-terminal domain not found)")
    elif has_nbarc:
        nlr_type = ("CC-NB" if nterm == "CC (Rx_N)" else "NB") + ", no LRR found"
    else:
        nlr_type = "no NB-ARC found"
    rows.append((p2g.get(prot), prot, len(by_name[prot].sequence),
                 "yes" if has_nbarc else "no", n_lrr, nterm, nlr_type))

with open(out_tsv, "w") as out:
    out.write("gene\tprotein\tlength_aa\tNB-ARC\tLRR_domains_found\tN_terminal\ttype\n")
    for r in sorted(rows):
        out.write("\t".join(str(x) for x in r) + "\n")
print("Step 2: wrote", len(rows), "proteins to", out_tsv)
