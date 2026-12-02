# A frozen prediction from the archaeal genomes

Written 2026-12-01, after archaea wave 1 finished (`LOG.md`, "archaea wave 1 finished on another machine") and before any genome outside the archaea database was searched for this lead. The commit time on GitHub is the record of when it was frozen. The test is the one `../README.md` fixed for the bacterial leads; what differs is listed below.

| Lead | Gene before it, same strand | Sequences | Genomes | Base pairs (CaCoFold) | Significant | Expected to covary (R-scape power) |
|---|---|---|---|---|---|---|
| y24 q00303_623013_623118_f, *Acidianus sulfidivorans* JP7 (Sulfolobaceae) | DFR86_RS14875, hypothetical protein (WP_110379531.1) | 32 | 32 | 17 in 2 helices | 3: 2 in helix 1, 1 in helix 2 | 2.6 |

**Where it is.** GCF_003201765.2, NZ_CP029288.2, + strand. Helix 1 pairs 623,058–623,065 with 623,097–623,104 (8 bp). Helix 2 pairs 623,070–623,078 with 623,084–623,092 (9 bp), closing a 5-nt loop. The query row skips no genome position (`pipeline/rowpos.py`), so the positions in `pairs.tsv` are true ones.

**Its neighbours.**
- DFR86_RS14875 (622,730–623,029, +) ends 28 nt before the hairpin's first paired base. The hairpin lies in the stretch that would be that gene's 3′ untranslated region, outside the coding sequence.
- 85 nt past the hairpin is the convergent gene DFR86_RS14880 (623,190–623,420, −), an Lrp/AsnC ligand-binding domain protein.
- On the other side, DFR86_RS14870 (622,410–622,586, −), an aCcr1 family cell cycle regulator, starts 143 nt before DFR86_RS14875 and points away from it.
- In 28 of the 32 sequences, a gene on the hairpin's strand ends just before it, and an aCcr1-family gene lies beyond that gene on the other strand (`results/archaea_wave1/q00303_context.tsv`; the candidate table's reverse context).
- The segment matched no Rfam family and no motif in the references `novelty_archaea.tsv` searches.

**Files.** `pipeline/prereg.py` froze the CaCoFold structure of round 2 of `data/yield/y24-Acidianus_sulfidivorans_JP7/exp_archaea/q00303_623013_623118_f`:
- `y24_q00303_623013_623118_f.pairs.tsv`: the pairs, as alignment columns and genome positions, with helix and E-value;
- `y24_q00303_623013_623118_f.seen.txt`: the 32 genomes, all f__Sulfolobaceae, in 11 genera;
- `y24_q00303_623013_623118_f.cacofold.sto`: the alignment and structure;
- `leads.tsv`: R-scape's counts.

## Held-out genomes, fixed now

The archaea database holds 33 of GTDB r232's 48 species of f__Sulfolobaceae; 32 of them made the prediction. It also holds 58 genomes of o__Sulfolobales in 33 genera. Two lists are added. Each is fixed by this commit; the second one's species assignment runs after it.

1. **GTDB representatives (`added_gtdb.tsv`).** Every GTDB r232 species representative of o__Sulfolobales that is a medium-quality draft and is not in the archaea database. Medium quality means CheckM2 completeness ≥ 50% and contamination ≤ 10%. The list holds 268 genomes in 86 genera, 15 of them in f__Sulfolobaceae. It comes from `pipeline/dense_pick.py data/ref/gtdb-r232/reps.tsv o__Sulfolobales data/yield/tax.tsv data/yield/igrdb/archaea.fa.list <out> --per-genus 0 --quality medium`.
2. **Newer NCBI assemblies (`ncbi_sulfolobaceae_not_in_gtdb_r232.tsv`).** Every current NCBI assembly of the family Sulfolobaceae (taxonomy 118883) that GTDB r232 includes under neither its GCA nor its GCF accession. NCBI Datasets listed 669 current Sulfolobaceae assembly records on 2026-12-01, counting GCA and GCF records apart. 67 of them are missing from GTDB r232 once GCA/GCF pairs are merged. These have no GTDB species, so skani assigns them:
   - An assembly whose ANI to one of GTDB r232's 48 f__Sulfolobaceae species representatives is at least 95%, over at least 50% of the assembly, belongs to that species. It is not added, because that species is already in the database or in list 1.
   - The rest are clustered at the same threshold, most complete first. Completeness is CheckM's where NCBI reports it, else assembly length. Each cluster's first assembly is added, with a taxonomy of d__Archaea;p__Thermoproteota;c__Thermoprotei_A;o__Sulfolobales;f__Sulfolobaceae, the genus NCBI names (none for "Sulfolobaceae archaeon"), and the accession as its species. This is used only to count genera.

So no added genome shares a species with a genome in `seen.txt`, and each species counts once.

**The candidate sequences.** The candidates are the intergenic regions of the archaea database's 467 genomes and of the added genomes, each with 20 nt of its flanking genes (`pipeline/igr_db.py`). Genes are called with Prodigal 2.6.3, as for every other genome. As in `../README.md`, only sequences from genomes not in `seen.txt` are held out, and a hit identical to a row of the frozen alignment is dropped.

## The test

The test follows `../README.md`, through `pipeline/prereg_test.py`:
1. Search: a model of the frozen alignment built without its structure (`cmbuild --noss`), searched as a profile HMM only (`cmsearch --hmmonly`, E < 1e-5 at `-Z 353.2`), keeping the best hit per sequence.
2. Alignment: the same model, without the structure (`cmalign`, match columns kept).
3. Scoring: the frozen pairs are mapped through the query row, and the query row is then dropped. R-scape 2.0.4.a scores the pairs as the given structure.

## Verdict

- **The frozen rule**, as in `../README.md`:
  - *supported*: at least 2 frozen pairs covary significantly (E < 0.05), and 2 of them are stacked in one frozen helix;
  - *not supported*: R-scape expects 3 or more frozen pairs to covary, and at most 1 does;
  - *untested*: anything else.
- **The consistency rule.** Every significant pair that shares a column with another significant pair is dropped, and the frozen rule is then applied. The bacterial tests defined this rule after seeing their coding controls (`LOG.md`, 2026-11-30, night). Here it is fixed before the test.
- The lead counts as supported only if both rules call it supported.

## False-support rate

Coding-window controls of the same query get the same freeze and test, through `pipeline/coding_prereg.sh` with the name `sulfolobales`:
- **Freeze.** The first 60 windows of y24's fixed random order are expanded against the c__Thermoprotei_A genomes of the archaea database. They are frozen into `../controls/coding_y24_sulfolobales/`, and that freeze is committed before they are tested.
- **Test.** The windows are tested on the same class's genomes plus the added genomes.
- **Report.** The rate is reported over every frozen window, and over the windows that pass the lead's own selection: 2 significant pairs stacked in one helix before freezing.

## What each result would mean

- **Supported, with the controls rarely supported:** the hairpin is a conserved RNA structure in the 3′ untranslated region of DFR86_RS14875's homologs. It would be the archaeal wave's first new structured RNA with independent evidence.
- **Not supported:** the covariation at the freeze was chance, and the lead is dropped.
- **Untested:** the held-out species vary too little in the hairpin's columns, and it stays a lead.

## Reported beside the verdict, never instead of it

- `pipeline/heldout_overlap.py` and `pipeline/heldout_subset.py`, as for y01 and y07. They report each hit's identity to its nearest frozen row, and repeat the test with cuts at 0.90, 0.85 and 0.80.
- Where each held-out hit lies: its strand, and its distance past the end of a gene whose protein matches WP_110379531.1. A match means MMseqs2, E ≤ 1e-4, covering at least 50% of the protein, as `pipeline/leaders.py` finds genes.
