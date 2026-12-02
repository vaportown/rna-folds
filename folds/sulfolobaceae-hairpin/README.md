# Sulfolobaceae hairpin (archaea)

private id y24, segment q00303; reference genome *Acidianus sulfidivorans* JP7 NZ_CP029288.2 (+ strand): helix 1 pairs 623,058–623,065 with 623,097–623,104, helix 2 pairs 623,070–623,078 with 623,084–623,092. It lies 28 nt past the end of DFR86_RS14875, a 300-nt gene for a protein of unknown function. Frozen in commit 02988ed, with both verdict rules fixed in advance; coding-window controls frozen in 8377950.

## What it is

One hairpin of 17 bp in two helices, in the 3′ untranslated region of a small gene. In 26 held-out sequences from 25 genomes, 6 of the 17 frozen pairs covary (E < 0.05), in both helices, where power predicted 3.5. None of 10 Sulfolobales coding-window controls was supported. Verdict: supported by both rules; a new structured RNA, on narrower evidence than the two bacterial leaders. In *Sulfolobus acidocaldarius*, published Term-seq reads show the gene's message often ending just after the hairpin. A run of four U's follows only 12 of 58 sequences; that check was made after seeing the data. Its function is unknown, and nothing has been tested in a laboratory.

## What would change the verdict

RNA 3′ ends mapped in a genus without the U-run, such as *Acidianus* or *Metallosphaera*, would show whether the message ends at the hairpin there too. Breaking its pairs in *S. acidocaldarius*, then restoring them, would show whether the fold sets where the message ends or how long it lasts.

## Files

- `frozen/`: the prediction as committed before the test (alignment with CaCoFold's structure, pairs as genome positions, genomes it had seen). Byte-identical to the freeze commit; see `MANIFEST.tsv`.
- `heldout-test/`: the registered test's files as saved: the hits (`hits.tbl`, footer scrubbed; `hits.fa`), the held-out alignment (`test.sto`), R-scape's output on it (`test.rscape.out`, which includes the power table), the identity subsets (`subset.tsv`, `subset_90/85/80.rscape.out`), where each hit lies (`hits_report.tsv`, `overlap.tsv`), and the verdicts under both rules (`results.tsv`, `verdicts.tsv`, `report.txt`).
- `genomes/`: the assembly accessions of the genomes with held-out hits; the genomes searched (`db.list`), the family members and the genomes added for the test, with skani's species assignment.
- `three-alignments/`: the same sequences aligned by the structure-blind model, by MAFFT L-INS-i and by the structure model (the last is shown, never counted).
- `context/`: where each hit lies relative to the nearest gene.
- `checks/term-seq/`: the mapping of Dar et al. 2016 (ENA PRJEB14292) and the 3′-end counts (`report.txt`); `run_dar2016.sh` is a scrubbed copy (see `MANIFEST.tsv`).
- `checks/u-run/`: the post hoc U-run check.
- `controls/`: the 10 frozen Sulfolobales coding windows and their results.
- `drawings/`: the structure and gene-context figures used in the article.
- `model/`: covariance models for Infernal. `frozen.noss.cm` is the structure-blind model, built from the frozen alignment with the registered command (`cmbuild -F --noss`) for the three-alignments check (not calibrated; run it with `--hmmonly`). The copy that ran the registered test was built the same way on another machine and is not included; `heldout-test/hits.tbl` holds that search's output.
- `MANIFEST.tsv`: every file, its SHA-256, where it came from, and any change made for publication.

The R-scape outputs in `heldout-test/` are the ones saved by the registered run (R-scape 2.0.4.a, `--nofigures --lancaster -s`). A rerun of `test.sto` on this release's machine gives the same 6 significant frozen pairs and 3.5 expected.

The article at the repository's `docs/index.html` explains the method and the evidence. Text and data here are under CC BY 4.0.
