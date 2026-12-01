#!/usr/bin/env python3
"""
Oxidation- and methylation-mimic twins: an extra Peptide Specificity rule for
the unreviewed (Salk + TrEMBL) entries of the Brain Microprotein Atlas.

Peptide Specificity (make_peptide_flags.py + add_twin_peptides.py) asks whether
an entry's detected peptides occur in another human UniProt protein as the same
sequence, I = L, a same-composition rearrangement or an N/Q deamidation-like
variant. This script applies one more rule to the peptides that table calls
unique: does another protein contain a peptide that, after one oxidation (+O,
15.9949 Da) or one methylation (+CH2, 14.0157 Da) on one residue, has exactly
the entry peptide's elemental composition? With the modification on that
residue the two give the same precursor mass and identical b/y ions, so the
spectrum cannot tell them apart.

  oxidation    A->S, F->Y                       (other protein -> entry)
  methylation  G->A, S->T, V->I/L, N->Q, D->E

Only this direction is checked: the entry residue equals the other protein's
residue plus the modification. The pairs are derived from the residue
compositions used by make_peptide_flags.py; the entry itself is never a twin.

Combined verdict (`interpretation`): a peptide with such a twin counts as
matched. The entry verdict is the most severe of its matches, ranked
  shared / possible fragment > same-mass > oxidation-like > methylation-like
  > deamidation-like > unique
so Unique and Deamidation-only entries can become
  "Ambiguous: could be an oxidized peptide of another protein"
  "Ambiguous: could be a methylated peptide of another protein"
and the "(only some peptides; others unique)" suffix is recomputed. Entries
with no new twin keep the flag table's verdict string unchanged. The flag table
itself is not modified; the dashboard applies the changed rows.

Inputs
  --master   microprotein_master.csv (or the .zip containing it);
             default ../data/microprotein_master.zip
  --flags    the shipped flag table; default
             ../data/unreviewed_microproteins_peptide_flags.csv
  --fasta    UniProt human proteome UP000005640 incl. Swiss-Prot, TrEMBL and
             isoforms (gzipped FASTA), as for make_peptide_flags.py. Record the
             UniProt release: matches depend on it.
Outputs (in --outdir, default ../data/)
  peptide_mod_mimics.csv                  one row per flagged entry with MS peptides
  peptide_mod_mimics_data_dictionary.csv  column definitions

Requires: python>=3.9, pandas, numpy.
"""
import argparse, ast, bisect, gzip, os, re, time, zipfile
from multiprocessing import Pool
import numpy as np
import pandas as pd

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")

# Parsed at module level: Pool workers (spawn on macOS) re-import this module and need FASTA.
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--master", default=os.path.join(DATA_DIR, "microprotein_master.zip"))
ap.add_argument("--flags", default=os.path.join(DATA_DIR, "unreviewed_microproteins_peptide_flags.csv"))
ap.add_argument("--fasta", required=True, help="UniProt UP000005640 FASTA incl. isoforms (.gz or plain)")
ap.add_argument("--outdir", default=DATA_DIR)
ap.add_argument("--processes", type=int, default=8)
ap.add_argument("--limit", type=int, default=None, help="test run on the first N entries with peptides")
args = ap.parse_args()

# ------------------------------------------------------------- reference
names, seqs, cur, buf = [], [], None, []
with (gzip.open if args.fasta.endswith(".gz") else open)(args.fasta, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            if cur is not None:
                names.append(cur); seqs.append("".join(buf))
            h = line[1:].split(); acc = h[0].split("|")[1] if "|" in h[0] else h[0]
            gn = re.search(r"GN=(\S+)", line); cur = f"{acc}|{gn.group(1) if gn else acc}"; buf = []
        else:
            buf.append(line.strip())
    if cur is not None:
        names.append(cur); seqs.append("".join(buf))
ref = pd.DataFrame({"name": names, "sequence": seqs}).drop_duplicates("sequence")
refnames, refseqs = ref.name.tolist(), ref.sequence.tolist()
refIL = [s.replace("I", "L") for s in refseqs]
bigIL = "|".join(refIL)        # I and L merged (MS cannot tell them apart)
offs = list(np.cumsum([0] + [len(s) + 1 for s in refseqs[:-1]]))

# ------------------------------------------------------ mimic substitutions
# elemental composition (C,H,N,O,S), as in make_peptide_flags.py
comp = {"G": (2,3,1,1,0), "A": (3,5,1,1,0), "S": (3,5,1,2,0), "P": (5,7,1,1,0),
        "V": (5,9,1,1,0), "T": (4,7,1,2,0), "C": (3,5,1,1,1), "L": (6,11,1,1,0),
        "N": (4,6,2,2,0), "D": (4,5,1,3,0), "Q": (5,8,2,2,0), "K": (6,12,2,1,0),
        "E": (5,7,1,3,0), "M": (5,9,1,1,1), "H": (6,7,3,1,0), "F": (9,9,1,1,0),
        "R": (6,12,4,1,0), "Y": (9,9,1,2,0), "W": (11,10,2,1,0)}   # I = L
MOD_DELTA = {"oxidation": (0, 0, 0, 1, 0), "methylation": (1, 2, 0, 0, 0)}
# kind -> {entry residue: [other protein's residues]}
MIMIC = {kind: {x: [y for y in comp if tuple(c + e for c, e in zip(comp[y], d)) == comp[x]]
                for x in comp} for kind, d in MOD_DELTA.items()}
MIMIC = {kind: {x: ys for x, ys in t.items() if ys} for kind, t in MIMIC.items()}

# ------------------------------------------------------------- verdicts
PARTIAL = " (only some peptides; others unique)"
V_UNIQUE = "Supported: peptides unique to this entry"
V_OX = "Ambiguous: could be an oxidized peptide of another protein"
V_ME = "Ambiguous: could be a methylated peptide of another protein"
SEVERITY = {
    V_UNIQUE: 0,
    "Mostly supported: differs only by a deamidation-like mass match": 1,
    V_ME: 2,
    V_OX: 3,
    "Ambiguous: same-mass peptide in another protein; fragment ions may separate them": 4,
    "Ambiguous: peptide shared with another protein": 5,
    "Ambiguous: could be a fragment of the full-length protein from the same gene": 5,
    "Ambiguous: could be a fragment of a different protein": 5,
}


def find(q, ownIL):
    """(reference index, start) of every non-overlapping occurrence of q, the entry excluded"""
    out = []
    for mt in re.finditer(re.escape(q), bigIL):
        k = bisect.bisect_right(offs, mt.start()) - 1
        if refIL[k] != ownIL:
            out.append((k, mt.start() - offs[k]))
    return out


def tryp(s, i, j):
    prev = s[i - 1] if i > 0 else "^"; nxt = s[j] if j < len(s) else "$"
    n_ok = prev in "KR^"; c_ok = s[j - 1] in "KR" or nxt == "$"
    return "tryptic" if n_ok and c_ok else ("semi-tryptic" if n_ok or c_ok else "non-tryptic")


def ctx(s, i, j):
    return f"{s[i - 1] if i > 0 else '^'}.{s[i:j]}.{s[j] if j < len(s) else '$'}"


def bare(c):
    """'K.PEPTIDE.R' -> 'PEPTIDE' (add_twin_peptides.py writes the raw peptide if not placed)"""
    parts = c.split(".")
    return parts[1] if len(parts) == 3 else c


def diff(p, t):
    out = [f"{a}{i + 1}{b}" for i, (a, b) in enumerate(zip(p, t)) if a != b]
    return ",".join(out) if out else "none"


RANK = {"tryptic": 0, "semi-tryptic": 1, "non-tryptic": 2}


def mimic_twins(p, ownIL):
    """kinds with >= 1 twin, and the representative twin: the first kind
    (oxidation before methylation), first position, then its most tryptic
    occurrence, ties broken by FASTA order"""
    q = p.replace("I", "L")
    kinds, rep = [], None
    for kind, table in MIMIC.items():
        for i, a in enumerate(q):
            hit = None
            for b in table.get(a, []):
                hits = find(q[:i] + b + q[i + 1:], ownIL)
                if hits:
                    hit = hits
                    break
            if hit:
                kinds.append(kind)
                if rep is None:
                    k, s0 = min(hit, key=lambda h: (RANK[tryp(refseqs[h[0]], h[1], h[1] + len(q))], h[0]))
                    rep = (kind, k, s0)
                break
    return kinds, rep


def process(job):
    """mimic twins of an entry's candidate (otherwise-unique) peptides"""
    gid, own, cands = job
    ownIL = own.replace("I", "L")
    out = []
    for p in cands:
        kinds, rep = mimic_twins(p, ownIL)
        if rep is None:
            continue
        kind, k, i = rep; j = i + len(p); s = refseqs[k]
        i0 = own.find(p)
        out.append(dict(kinds=kinds, entry=ctx(own, i0, i0 + len(p)) if i0 >= 0 else p, kind=kind,
                        twin=ctx(s, i, j), diff=diff(p, s[i:j]), prot=f"{refnames[k]}:{i + 1}-{j}",
                        tryp=tryp(s, i, j)))
    return gid, out


def L(x):
    try:
        return ast.literal_eval(x)
    except Exception:
        return []


if __name__ == "__main__":
    t0 = time.time()
    os.makedirs(args.outdir, exist_ok=True)
    print(f"reference sequences: {len(refseqs)}", flush=True)
    print("mimic pairs (other protein -> entry):",
          {k: [f"{y}->{x}" for x, ys in t.items() for y in ys] for k, t in MIMIC.items()}, flush=True)
    src = (zipfile.ZipFile(args.master).open("microprotein_master.csv")
           if args.master.endswith(".zip") else args.master)
    m = pd.read_csv(src, low_memory=False)
    U = m[m.Database.isin(["Salk", "TrEMBL"])].drop_duplicates("gene_id")
    fl = pd.read_csv(args.flags, dtype=str, keep_default_na=False).set_index("gene_id")

    entries, skipped = [], {"not in flag table": 0, "sequence differs": 0, "peptides differ": 0}
    for r in U.itertuples():
        peps = list(dict.fromkeys(L(r.peptide_sequence)))
        if not peps:
            continue
        own = str(r.sequence)
        if r.gene_id not in fl.index:
            skipped["not in flag table"] += 1; continue
        f = fl.loc[r.gene_id]
        if f.sequence != own:
            skipped["sequence differs"] += 1; continue
        if {bare(c.strip()) for c in f.entry_peptides.split(" | ") if c.strip()} != set(peps):
            skipped["peptides differ"] += 1; continue
        matched = {bare(c.strip()) for c in f.matched_entry_peptide.split(" | ") if c.strip()}
        entries.append((r.gene_id, r.gene_name, own, peps, [p for p in peps if p not in matched], f))
    if args.limit:
        entries = entries[:args.limit]
    print(f"entries with peptides: {len(entries)}  skipped: {skipped}", flush=True)

    with Pool(args.processes) as pool:
        res = dict(pool.map(process, [(g, own, c) for g, _, own, _, c, _ in entries], chunksize=10))

    rows = []
    for gid, gname, own, peps, cands, f in entries:
        tw = res[gid]
        before = f.interpretation
        kinds = {k for t in tw for k in t["kinds"]}
        if tw:
            base = before[:-len(PARTIAL)] if before.endswith(PARTIAL) else before
            new = V_OX if "oxidation" in kinds else V_ME
            v = new if SEVERITY[new] > SEVERITY[base] else base
            n_matched = len(peps) - len(cands) + len(tw)
            after = v + (PARTIAL if n_matched < len(peps) else "")
        else:
            after = before
        J = lambda key: " | ".join(t[key] for t in tw)
        rows.append(dict(
            gene_id=gid, gene_name=gname, sequence=own, n_peptides=len(peps),
            n_unique_before=len(cands),
            n_oxidation_mimic=sum("oxidation" in t["kinds"] for t in tw),
            n_methylation_mimic=sum("methylation" in t["kinds"] for t in tw),
            interpretation_before=before, interpretation=after, changed=after != before,
            mimic_entry_peptide=J("entry"), mimic_kind=J("kind"), mimic_twin_peptide=J("twin"),
            mimic_differences=J("diff"), mimic_twin_protein=J("prot"), mimic_twin_trypsin=J("tryp")))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(args.outdir, "peptide_mod_mimics.csv"), index=False)

    pd.DataFrame([
     ("gene_id", "Master gene_id (join key; one row per unreviewed Salk/TrEMBL entry with MS peptides in the flag table)"),
     ("gene_name", "Master gene name"),
     ("sequence", "Entry protein sequence (the dashboard ignores a row if it no longer matches the master)"),
     ("n_peptides", "Distinct detected peptides of the entry"),
     ("n_unique_before", "Peptides the flag table calls unique; only these are tested here"),
     ("n_oxidation_mimic", "Of those, peptides with an oxidation-like twin: one residue equals another protein's residue + O (+15.995 Da; A→S, F→Y)"),
     ("n_methylation_mimic", "Of those, peptides with a methylation-like twin: one residue equals another protein's residue + CH2 (+14.016 Da; G→A, S→T, V→I/L, N→Q, D→E)"),
     ("interpretation_before", "Peptide Specificity verdict in unreviewed_microproteins_peptide_flags.csv"),
     ("interpretation", "Verdict with the oxidation-/methylation-like rule added (identical to interpretation_before when no new twin)"),
     ("changed", "True if interpretation differs from interpretation_before"),
     ("mimic_entry_peptide", "Entry peptide(s) with a new twin, as previous.PEPTIDE.next residue within the entry (' | ' separates peptides; same order in the next columns)"),
     ("mimic_kind", "oxidation or methylation (kind of the representative twin; oxidation is reported first)"),
     ("mimic_twin_peptide", "The other protein's peptide, as previous.PEPTIDE.next residue in that protein; with the modification on the substituted residue it has the entry peptide's mass and b/y ions"),
     ("mimic_differences", "Residue differences entry→twin, e.g. Y5F (Y at position 5 is F in the twin, and F + O = Y); I/L differences are listed too"),
     ("mimic_twin_protein", "UniProt accession|gene of the protein carrying the twin, with residue positions"),
     ("mimic_twin_trypsin", "Whether trypsin releases the twin from that protein: tryptic, semi-tryptic (one non-trypsin cut needed), non-tryptic (two)"),
    ], columns=["column", "meaning"]).to_csv(
        os.path.join(args.outdir, "peptide_mod_mimics_data_dictionary.csv"), index=False)

    print(f"done: {len(out)} entries in {round(time.time() - t0)} s")
    print("verdict changes (before -> after):")
    ch = out[out.changed]
    print(ch.groupby(["interpretation_before", "interpretation"]).size().to_string() if len(ch) else "  none")
