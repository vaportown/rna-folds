# rplL leader (Opitutales, Verrucomicrobiota)

private id y14, segment q01540; reference genome *Coraliomargarita akajimensis* NC_014008.1, positions 3,273,272–3,273,317 (+ strand), in the 147-nt spacer between rplJ and rplL. Frozen in commit 7d4e3e6.

## What it is

A three-way junction of about 46 nt before rplL, the gene for ribosomal protein L7/L12. In 541 held-out sequences, 10 of the 20 frozen pairs covary (E < 0.05) in all three helices, where R-scape's power predicted 16.5. Verdict: supported; a new structured RNA. Its function is unknown, and nothing has been tested in a laboratory.

## What would change the verdict

A test-tube binding experiment with the L10–L12 stalk or with protein L11: binding would support the idea that the fold imitates the protein's site on ribosomal RNA; no binding would weaken it. Leaders from many more Verrucomicrobiales and Chthoniobacterales genomes would show whether it is confined to Opitutales.

## Files

- `frozen/`: the prediction as committed before the test (alignment with CaCoFold's structure, pairs as genome positions, genomes it had seen). Byte-identical to the freeze commit; see `MANIFEST.tsv`.
- `heldout-test/`: the held-out alignment (`test.sto`), R-scape's outputs on it (`test.rscape.out`, `.power`, `.cov`, `.helixcov`, `.sorted.cov`), the identity subsets (`subset_90/85/80`), the registered result row (`registered_result.tsv`) and the column-rule check (`column_rule.txt`).
- `genomes/`: the assembly accessions of the genomes with held-out hits.
- `three-alignments/`: the same sequences aligned by the structure-blind model, by MAFFT L-INS-i and by the structure model (the last is shown, never counted).
- `curated/`: the curated 15-pair structure on the 541 sequences, its R2R drawing and power table. Chosen after seeing the sequences, so not independent evidence.
- `checks/`: lineage tables, RNA-seq coverage (PRJNA890383), the rRNA comparison (`gac/`), the upstream check and the tRNA exclusions.
- `drawings/`: the structure and gene-context figures used in the article.
- `model/`: covariance models for Infernal. `frozen.noss.cm` is the structure-blind search model of the registered test (not calibrated; run it with `--hmmonly`). `rplL-leader.r3.cm` is the refined model with structure that ran the last search round; it was built from the 896 sequences the round before had found (calibrated).
- `MANIFEST.tsv`: every file, its SHA-256, where it came from, and any change made for publication.

The R-scape outputs in `heldout-test/` were rerun from the saved alignments with the registered command (`R-scape --nofigures --lancaster -s`, version 2.0.4.a); their counts match the registered results.

The article at the repository's `docs/index.html` explains the method and the evidence. Text and data here are under CC BY 4.0.
