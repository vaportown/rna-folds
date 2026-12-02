# rpsF leader (Anaerolineae, Chloroflexota)

private id y07, segment q01011; reference genome *Caldilinea aerophila* NC_017079.1, − strand (rpsF's); helix 3 at 2,192,154–2,192,176 and helix 4 at 2,192,183–2,192,216. Frozen in commit 7d4e3e6.

## What it is

Two hairpins before rpsF, the gene for ribosomal protein S6. It is most likely the known S6:S18 ribosomal-protein leader, by its gene, layout and gene order; no binding test was done. Rfam's RpsF leader model (RF02893) detects none of the 312 Chloroflexota leaders searched. In 110 held-out sequences, 5 frozen pairs covary in two helices, where power predicted 13.6. The frozen prediction has 46 pairs; 3 of them pair a gap in the reference row and have no genome position, so 43 entered the test, and 35 of those could be placed in the held-out alignment. R-scape could score 28 of the 35: the 7 placed pairs of helix 1 were left out, because the alignment has gaps in the first strand of that helix for more than four in five of the held-out sequences.

## What would change the verdict

S6 and S18 proteins binding a *Caldilinea* leader in a test tube would confirm the identity; no binding would reopen it.

## Files

- `frozen/`: the prediction as committed before the test (alignment with CaCoFold's structure, pairs as genome positions, genomes it had seen). Byte-identical to the freeze commit; see `MANIFEST.tsv`.
- `heldout-test/`: the held-out alignment (`test.sto`), R-scape's outputs on it (`test.rscape.out`, `.power`, `.cov`, `.helixcov`, `.sorted.cov`), the identity subsets (`subset_90/85/80`), the registered result row (`registered_result.tsv`) and the column-rule check (`column_rule.txt`).
- `genomes/`: the assembly accessions of the genomes with held-out hits.
- `three-alignments/`: the same sequences aligned by the structure-blind model, by MAFFT L-INS-i and by the structure model (the last is shown, never counted).
- `heldout-test/saved/`: R-scape outputs as saved at the time of the test.
- `curated/`: the curated 24-pair structure on 110 sequences, its R2R drawing and power table. Chosen after seeing the sequences, so not independent evidence.
- `drawings/`: the structure and gene-context figures used in the article.
- `model/`: covariance models for Infernal. `frozen.noss.cm` is the structure-blind search model of the registered test (not calibrated; run it with `--hmmonly`). `rpsF-leader-chloroflexota.frozen.cm` is the frozen alignment's model with structure (29 sequences; calibrated).
- `MANIFEST.tsv`: every file, its SHA-256, where it came from, and any change made for publication.

The R-scape outputs in `heldout-test/` were rerun from the saved alignments with the registered command (`R-scape --nofigures --lancaster -s`, version 2.0.4.a); their counts match the registered results.

The article at the repository's `docs/index.html` explains the method and the evidence. Text and data here are under CC BY 4.0.
