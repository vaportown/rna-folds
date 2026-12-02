# atpE leader (Terriglobia, Acidobacteriota)

private id y01, segment q01321; reference genome *Edaphobacter paludis* NZ_CP121194.1, positions 2,623,450–2,623,502 on atpE's strand, in the 127-nt spacer between atpB and atpE. Frozen in commit 7d4e3e6.

## What it is

One irregular hairpin of about 50 nt before atpE, the gene for ATP synthase subunit c. In 194 held-out sequences, 5 of the 39 frozen pairs covary (E < 0.05), 4 of them stacked in one helix, where power predicted 13.3. R-scape could score 22 of the 39: the 17 pairs of helix 1 were left out, because the alignment has gaps in the first strand of that helix for more than nine in ten of the held-out sequences, so helix 1 is untested. The 13.3 counts scored pairs only, and 1.7 of it comes from two closely spaced pairs (128-131 and 129-130) that the test does not count. Verdict: supported; a new structured RNA. R-scape's own summary line in `test.rscape.out` reports 6: it includes a pair between adjacent columns (129-130), which the test does not count. Its function is unknown, and nothing has been tested in a laboratory.

## What would change the verdict

RNA 5′ ends mapped at the hairpin in a Terriglobia strain, or an effect on atpE's expression of mutating one side of helix 4 and restoring the pairs from the other, would give it a function.

## Files

- `frozen/`: the prediction as committed before the test (alignment with CaCoFold's structure, pairs as genome positions, genomes it had seen). Byte-identical to the freeze commit; see `MANIFEST.tsv`.
- `heldout-test/`: the held-out alignment (`test.sto`), R-scape's outputs on it (`test.rscape.out`, `.power`, `.cov`, `.helixcov`, `.sorted.cov`), the identity subsets (`subset_90/85/80`), the registered result row (`registered_result.tsv`) and the column-rule check (`column_rule.txt`).
- `genomes/`: the assembly accessions of the genomes with held-out hits.
- `three-alignments/`: the same sequences aligned by the structure-blind model, by MAFFT L-INS-i and by the structure model (the last is shown, never counted).
- `heldout-test/saved/`: R-scape outputs as saved at the time of the test.
- `curated/`: the curated 15-pair structure on 301 leaders, its R2R drawing and power table. Chosen after seeing the sequences, so not independent evidence.
- `checks/`: lineage tables and RNA-seq coverage (PRJNA635786, PRJNA559284).
- `drawings/`: the structure and gene-context figures used in the article.
- `model/`: covariance models for Infernal. `frozen.noss.cm` is the structure-blind search model of the registered test (not calibrated; run it with `--hmmonly`). `atpE-leader.r4.cm` is the refined model with structure that ran the last search round; it was built from the 399 sequences the round before had found (calibrated).
- `MANIFEST.tsv`: every file, its SHA-256, where it came from, and any change made for publication.

The R-scape outputs in `heldout-test/` were rerun from the saved alignments with the registered command (`R-scape --nofigures --lancaster -s`, version 2.0.4.a); their counts match the registered results.

The article at the repository's `docs/index.html` explains the method and the evidence. Text and data here are under CC BY 4.0.
