# Peptide Specificity

Do the MS peptides of an unreviewed microprotein identify *that* entry, or could
the same spectra come from another human protein?

For the 4,814 unreviewed entries (Salk smORFs + TrEMBL), every detected peptide is
compared against all human UniProt proteins (UP000005640: Swiss-Prot + TrEMBL +
isoforms). A peptide is flagged when another protein contains the same peptide
(I = L), a same-mass rearrangement, or a deamidation-like variant, including
stretches trypsin would *not* release from that protein (possible proteolytic
fragments). Peptides that pass all of these are then checked for an
oxidation- or methylation-like twin (`peptide_mod_mimics.py`). Swiss-Prot entries
are intentionally not flagged.

This is an annotation layer only. It does not change the gold-standard filter or
any figure count.

## Overview

- **Input**: `Code/data/microprotein_master.zip` (`peptide_sequence`, `sequence`,
  `gene_name`) and the UniProt human proteome FASTA (not shipped; download below).
- **Output**: `Code/data/unreviewed_microproteins_peptide_flags.csv` (4,814 rows,
  joined to the master by `gene_id`, one-to-one) and
  `Code/data/peptide_mod_mimics.csv`, each with a data dictionary.
- **Consumer**: the dashboard's *Peptide specificity* facet, table column and
  entry-page twin table (`Results/microproteins_dashboard.py`).

| script | role |
|---|---|
| `make_peptide_flags.py` | Base flag table: per-entry verdict, match type, matching protein(s), trypsin status, distinguishing fragment ions. ~1.5 h, one core. |
| `add_twin_peptides.py` | Adds the side-by-side columns (`entry_peptides`, `matched_entry_peptide`, `twin_peptide`, `differences`, `twin_peptide_protein`, `twin_peptide_trypsin`). ~2 min, 8 processes. |
| `peptide_mod_mimics.py` | Oxidation-/methylation-like twins for peptides the flag table calls unique, and the resulting verdicts. ~3 min, 8 processes. |

## Usage

```bash
curl -L -o up5640_iso.fasta.gz \
  "https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000005640&format=fasta&includeIsoform=true&compressed=true"
python make_peptide_flags.py --fasta up5640_iso.fasta.gz        # --limit N for a test run
python add_twin_peptides.py  --fasta up5640_iso.fasta.gz        # updates the flag table in place
python peptide_mod_mimics.py --fasta up5640_iso.fasta.gz        # writes peptide_mod_mimics.csv
```

Outputs default to `../data/`; `--master`, `--outdir`, `--flags` and `--out` override paths.
Requires Python ≥3.9, pandas, numpy.

Matches depend on the UniProt copy. The tables in `../data/` were built from the
entries in `../data/uniprotkb_proteome_UP000005640_2026_07_13.tsv` plus Swiss-Prot isoforms.

## Verdicts (`interpretation`)

| verdict | all peptides | only some peptides |
|---|---|---|
| Supported: peptides unique to this entry | 1,917 | — |
| Ambiguous: could be a fragment of the full-length protein from the same gene | 627 | 17 |
| Ambiguous: same-mass peptide in another protein; fragment ions may separate them | 306 | 55 |
| Ambiguous: could be a fragment of a different protein | 191 | 32 |
| Ambiguous: peptide shared with another protein | 41 | 2 |
| Mostly supported: differs only by a deamidation-like mass match | 13 | 2 |
| No MS evidence | 1,611 | — |

Verdicts with only some matching peptides carry the suffix "(only some peptides; others unique)".

`peptide_mod_mimics.py` moves 57 Unique entries to two more verdicts, leaving
1,860 Unique:

| verdict | all peptides | only some peptides |
|---|---|---|
| Ambiguous: could be an oxidized peptide of another protein | 10 | 3 |
| Ambiguous: could be a methylated peptide of another protein | 32 | 12 |

**"Ambiguous" means unsupported by peptide specificity alone, not disproved.**

**How to read "could be a fragment".** The atlas search was fully tryptic. When a
peptide sits inside a larger protein at a position trypsin does not cut, the search
engine never generated it for that protein. The smORF's own start or stop supplies
the "tryptic" end, so the peptide was credited to the smORF.

- **Same gene** (mostly N-truncated isoform and TrEMBL fragments): the alternatives are
  a downstream-initiated proteoform or a proteolytic fragment of the full-length
  protein. N-terminal acetylation, Ribo-seq initiation or targeted MS can discriminate
  them.
- **Different protein**: the alternative is a non-specific cleavage product of an
  unrelated, often abundant protein (e.g. tubulin, actin, MIF, ALDOA).

## Rules

- An entry is never matched against itself. Matches identical to the entry's own
  sequence are excluded, so TrEMBL entries do not match their own UniProt record.
- **Same mass**: 1- and 2-residue units with identical elemental composition
  (C,H,N,O,S), plus I = L. N→D and Q→E deamidation are reported separately.
- **Oxidation / methylation**: the other protein's peptide differs by one residue
  that, oxidized (A→S, F→Y) or methylated (G→A, S→T, V→I/L, N→Q, D→E), becomes
  the entry's residue. Checked only for peptides that are otherwise unique.
- **Trypsin**: cleavage after K/R, with protein termini counting as cleavage sites.
  No proline rule is applied, which matches the atlas search.
- **Twin shown**: one representative twin per peptide, namely its most tryptic
  occurrence, with ties broken by FASTA order. `matching_protein` lists up to 8
  genes.

## Peptides on annotated CDS (`peptide_cds_overlap.py`)

Peptide specificity tests the peptide *sequence*. A peptide can be unique by
sequence and still be read from the nucleotides of an annotated CDS in another
frame, e.g. the part of a uoORF that overlaps the main ORF. `peptide_cds_overlap.py`
intersects each peptide's spliced genomic blocks
(`../data/browser_tracks/smorf_psm_genomic.bed`) with the merged annotated
same-strand CDS around its smORF (`annotated_cds` in
`../data/smorf_flank_structure.csv`, GENCODE v43). A peptide counts as
overlapping at ≥ 1 nt, in any frame.

- **Output**: `../data/peptide_cds_overlap.csv` (one row per Salk smORF with
  placed peptides, 2,668; `status` All / Some / No peptides) and
  `../data/peptide_cds_overlap_data_dictionary.csv`. Runs in ~2 s on shipped
  data (`run_all_analyses.sh` step 1.4).
- **Scope**: Salk smORFs only. A TrEMBL entry's own CDS is an annotated
  Ensembl CDS, so all of its peptides would overlap trivially. Opposite-strand
  CDS are not considered.
- **Consumer**: the dashboard's *Peptides on Annotated CDS* facet and two
  Proteomics-view columns.
- Overlap is expected for iORFs and in-frame isoforms. It never occurs for
  uORFs or dORFs clear of the CDS, which serves as a sanity check. Of the 79
  uoORFs with placed peptides, 37 have ≥ 1 peptide on the main-ORF CDS.

## Limitations

1. **Theoretical, not spectral.** Whether the distinguishing b/y ions
   (`n_fragment_ions_that_distinguish`) were actually observed needs per-PSM spectra,
   which are not in the public release.
2. **Reference-bound.** Only human UniProt proteins are considered. Other atlas
   smORFs and non-human contaminants are not.
3. **Fully-tryptic search assumption.** The direct test of the "fragment" categories
   is a semi-specific re-search against canonical proteins + contaminants.
