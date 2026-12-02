# Frozen predictions

Written 2026-11-30, before the class-dense database (`dense_stage.sh`) or any search with a structure returned new homologs for these leads. The commit time on GitHub is the record of when they were frozen.

| Lead | Gene downstream | Sequences | Genomes | Base pairs (CaCoFold) | Significant | Expected to covary (R-scape power) |
|---|---|---|---|---|---|---|
| y01 q01321_2623386_2623550, *Edaphobacter paludis* (Terriglobia) | atpE | 49 | 49 | 39 in 5 helices | 2 (helix 4) | 12.6 |
| y14 q01540_3273249_3273356, *Coraliomargarita akajimensis* (Verrucomicrobiia) | rplL | 42 | 42 | 20 in 3 helices | 2 | 7.0 |
| y07 q01011_2192104_2192236_f, *Caldilinea aerophila* (Anaerolineae) | rpsF | 29 | 29 | 46 in 4 helices | 2 | 10.2 |

Per lead (`pipeline/prereg.py`):
- `<lead>.pairs.tsv`: every pair of the CaCoFold structure, as alignment columns and as positions and bases on the query genome, with its helix and, for the significant pairs, R-scape's E-value;
- `<lead>.seen.txt`: the genomes whose sequences made the prediction;
- `<lead>.cacofold.sto`: the alignment and structure.

## The test, fixed now

- **Held-out sequences:** homologs found by any later search (the class-dense database, the gene's leaders across the class and phylum, Infernal with the structure) from genomes not in `seen.txt`.
- **Alignment:** the held-out sequences and the query segment, aligned without a structure (a `cmbuild --noss` model of the frozen alignment, `cmalign --matchonly`, as `expand.py` does), so the frozen structure cannot shape the alignment. An alignment made with the structure is reported beside it, never instead of it.
- **Scoring:** the frozen pairs are mapped onto the new alignment through the query row's genome positions and given to R-scape 2.0.4.a as the structure (`rscape_run.py --mode given`). The query row is used to map columns and then left out, so only held-out sequences count.
- **Verdict per lead:**
  - *supported*: at least 2 frozen pairs covary significantly (E < 0.05), stacked in one frozen helix;
  - *not supported*: R-scape expects 3 or more frozen pairs to covary given the held-out sequences' variation, and at most 1 does;
  - *untested*: anything else, because the held-out sequences vary too little.
- **False-support rate:** coding-window controls get the same freeze and the same test (sparse gene families first, dense ones as the held-out set; `dense_controls.sh`). A lead's *supported* counts only if the controls rarely reach it.

## Notes added after freezing

These change neither the frozen pairs nor the verdict rule. One of them, dated before any control was run, adds a rule to the test's input for every run after it: held-out hits identical to a frozen row are dropped.

- 2026-11-30: y07's lead was frozen as the + strand (`_f`) of a divergent intergenic region. rpsF (S6) is on the − strand and starts at 2192123, inside the segment; the gene on the + strand (a PEP-utilizing enzyme, CLDAP_RS08875) starts 167 nt past the segment's end. All 29 homologs sit upstream of rpsF in the − orientation. In the + orientation, 20 have a gene downstream; the largest family among those covers 9 and does not include the query's PEP-utilizing enzyme. The RNA, if it is one, is most likely rpsF's leader, read on the − strand. The test is unchanged, because the frozen pairs are genome positions and R-scape's covariation statistic does not change when every base is complemented. CaCoFold's other pairs do change, because G·U on one strand is A·C on the other. The fold is therefore also reported in the rpsF-sense orientation, beside the frozen one and never in its place.
- 2026-11-30, before any control was run: the positive controls are the 2024 paper's narrowest motif with a drawn structure in each of its two gene-associated classes most likely to be real, among the genomes this repository holds a database for. These are RLC-53-1, a ribosomal leader candidate upstream of rpmI–rplT in *Akkermansia muciniphila* (Verrucomicrobiota, 14 sequences), and SRC-36-2, a strong riboswitch candidate upstream of a branched-chain amino acid transporter's binding protein in *Streptomyces avermitilis* (11 sequences). Each is frozen twice, as the paper drew it and as CaCoFold folds the paper's sequences, and then goes through the same held-out test as the leads, on the same gene's leaders from genomes the paper's alignment does not include. The negative controls are the coding windows already frozen by `dense_controls.sh`.
- 2026-11-30, still before any control was run: what checking the paper's files showed, and how the controls are frozen (`pipeline/prereg_external.py`, into `prereg/controls/`).
  - **SRC-36-2's gene is pntA** (NAD(P) transhydrogenase α), not the branched-chain amino acid binding protein named above. The file name gives IGR_78 at 7,477,907–7,478,289 of NC_003155.5, but no row or duplicate of the alignment comes from there. The *S. avermitilis* sequence in the alignment is a collapsed duplicate (`#=GF DUPLICATES`) of the row NZ_BAVY01000044.1/32451-32586, identical to NC_003155.5 483,044→482,909 on the − strand, which ends 4 nt into pntA (SAVERM_RS02520, 481,356–482,912, −). The ORFs that start just downstream of the alignment's rows translate to PntA's N-terminus (…ETRVAATP…). The test therefore uses pntA leaders. The query row is the NZ_BAVY01000044.1 row renamed `NC_003155.5|NC_003155.5|482909-483044/136-1`.
  - **RLC-53-1** is NC_010655.1 1,869,072–1,869,284 on the + strand, 304–516 nt upstream of rpmI in the 516-nt uvrB–rpmI intergenic region, so its rpmI leaders are collected with `leaders.py collect --up 600`. A leader still stops at the end of the gene before it. The query row is `NC_010655.1|NC_010655.1|1869072-1869284/1-213`.
  - **Seen genomes:** every assembly that NCBI links to a row's or duplicate's sequence record (`rows_to_assemblies.py`), the reference genome as the store names it, and every GTDB r232 genome of those assemblies' species. SRC-36-2 also includes *S. mirabilis*, for a suppressed record with no assembly (NZ_KN050750.1). This is broader than the leads' lists of genomes because many of the paper's rows, most of RLC-53-1's, are metagenome scaffolds that cannot be traced to a genome. RLC-53-1 lists 1,374 genomes of 1 species; SRC-36-2 lists 204 genomes of 11 species. None of the genomes the controls are tested on is in either list: 0 of the 150 in `recall/53-A_muciniphila/neighbors.tsv` and 0 of the 121 in `recall/36-S_avermitilis/neighbors.tsv`, both chosen for the recall benchmark before the controls were picked.
  - **A rule added to the test for every run from now on, leads and controls:** a held-out hit identical to a row of the frozen alignment is dropped, whatever its genome. A hit counts as identical when one sequence contains the other over at least 90% of the hit. Dropped hits go in `identical.txt` and the `identical` column of `results.tsv`. `pipeline/heldout_overlap.py` reports, per test, how many hits come from a seen genome's GTDB species and how close each hit is to its nearest frozen row. y01's dense Terriglobia result came before the rule and is unaffected by it: none of its 194 hits is identical to a frozen row, none comes from a seen genome's species, 2 are at least 95% identical to their nearest frozen row, 11 at least 90%, and the median is 80%.
- 2026-11-30, after y01's and y07's held-out results: **genome labels in `pairs.tsv`.** `prereg.py` labels residue k of the query row igr0−1+f+k·step. The pipeline aligns with `cmalign --matchonly` (`expand.py`), which leaves out residues in insert columns, so a query-genome residue that fell in an insert column is missing from the row. Every label after it is one too low.
  - y01's row lacks 2,623,516, which moves the labels of h5: its two pairs at 2,623,533–2,623,536, in atpE's first codons.
  - y07's row lacks one G of 2,192,197–2,192,198, which moves the labels of h4's 3′ strand and of h1.
  - y14's row is complete.
  - The test maps the frozen pairs through the same row with the same arithmetic, so the columns it tests are the frozen ones and no result changes. `pipeline/rowpos.py` gives each residue's true position; the CMfinder comparison uses it, and so does every genome position reported from now on.
- 2026-12-01: this section's opening sentence said the notes change neither the frozen pairs nor the test. The identical-hit rule changes the test's input, so the sentence now names the verdict rule instead. Nothing in the frozen design above the notes changed.
