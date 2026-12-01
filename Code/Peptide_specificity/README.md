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
  `Code/data/peptide_flags_data_dictionary.csv` (column definitions), plus
  `Code/data/peptide_mod_mimics.csv` and its data dictionary (the
  oxidation-/methylation-like rule; the flag table itself is left unchanged).
- **Consumer**: the dashboard's *Peptide specificity* facet, table column and
  entry-page twin table (`Results/microproteins_dashboard.py`), which overlays
  the changed rows of `peptide_mod_mimics.csv` on the flag table.

| script | role |
|---|---|
| `make_peptide_flags.py` | Base flag table: per-entry verdict, match type, matching protein(s), trypsin status, distinguishing fragment ions. ~1.5 h, one core. |
| `add_twin_peptides.py` | Adds the side-by-side columns (`entry_peptides`, `matched_entry_peptide`, `twin_peptide`, `differences`, `twin_peptide_protein`, `twin_peptide_trypsin`). ~2 min, 8 processes. |
| `peptide_mod_mimics.py` | Oxidation-/methylation-like rule on the peptides the flag table calls unique: combined verdict per entry, plus the new twins. Reads the flag table, never writes it. 8 processes. |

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

**Reproducibility caveat.** The shipped CSV was produced by the original analysis
code, which these two scripts consolidate. `add_twin_peptides.py` reproduced the
shipped comparison columns. `make_peptide_flags.py` has not been rerun end-to-end
against the shipped table. Matches also depend on the UniProt release: the shipped
table used a copy with 169,651 sequences (169,217 distinct). Record the release
number when rerunning.

**Reference for `peptide_mod_mimics.csv`.** That copy matches the accessions of
`../data/uniprotkb_proteome_UP000005640_2026_07_13.tsv` (147,506 entries) plus
Swiss-Prot isoforms. The shipped mimic table was run against UniProt release
2026_04 restricted to those accessions and their isoforms (169,507 sequences,
169,076 distinct; 130 July entries no longer exist), so the new rule sees the
same proteins as the other rules. Against the whole 2026_04 proteome (286,017
sequences, twice the TrEMBL entries) it changes 60 verdicts instead of 57; the
3 extra twins are all in TrEMBL entries added after July.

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

With the oxidation-/methylation-like rule (`peptide_mod_mimics.csv`, as the
dashboard shows them), 57 entries change, all of them previously Unique, so
Unique drops to 1,860 and every other row above is unchanged:

| verdict | all peptides | only some peptides |
|---|---|---|
| Ambiguous: could be an oxidized peptide of another protein | 10 | 3 |
| Ambiguous: could be a methylated peptide of another protein | 32 | 12 |

Their 60 twins: 21 tryptic, 38 semi-tryptic and 1 non-tryptic in the other
protein. By substitution (other protein → entry): G→A 16, D→E 12, A→S 11,
S→T 9, V→I/L 10, F→Y 2. Most are mass matches, not modifications that are
common on that residue (D→E, a methyl-ester artifact, and F→Y, Phe
hydroxylation, are the chemically usual ones).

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
- **Modification mimics** (`peptide_mod_mimics.py`): one residue of the entry
  peptide equals the other protein's residue plus an oxidation (+15.995 Da:
  A→S, F→Y) or a methylation (+14.016 Da: G→A, S→T, V→I/L, N→Q, D→E), read as
  other protein → entry. That protein's peptide, carrying the modification on
  that residue, has the entry peptide's mass and identical b/y ions, so these
  verdicts are Ambiguous. Only this direction is checked, and only on peptides
  the flag table calls unique. Entry verdict = the most severe match, ranked
  shared / fragment > same-mass > oxidation-like > methylation-like >
  deamidation-like > unique; the "(only some peptides)" suffix is recomputed.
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
