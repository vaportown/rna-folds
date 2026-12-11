# rna-folds

Do the gaps between genes in little-studied bacteria and archaea hold folded RNAs that nobody has described? This repository holds four answers to that question, with the evidence for each, in a form anyone can check.

The article, with figures and references, is at https://vaportown.github.io/rna-folds/ (the file `docs/index.html` in this repository). `TECHNICAL-SUMMARY.md` gives the same results in a denser form.

## What we found

A *structured RNA* is a stretch of RNA that folds back on itself into helices of base pairs. The usual evidence that a fold is real is *covariation*: across many genomes, when one letter of a pair changes, its partner changes too, so the pair survives. The program R-scape counts such pairs and says how many it would expect to see if every predicted pair were real (its *power*).

For each of four leads, we wrote down the predicted fold and committed it to version control **before** searching hundreds of genomes the prediction had never seen. A fold counted as *supported* if at least 2 of its frozen pairs covaried (R-scape E-value below 0.05) and were stacked in one helix. All four were supported.

| Fold | Where | The test that counts | Verdict |
|---|---|---|---|
| [rplL leader](folds/rplL-leader/) | before rplL (ribosomal protein L7/L12), Opitutales, Verrucomicrobiota | 10 of 20 frozen pairs covary in 541 unseen sequences; 16.5 expected | new RNA |
| [atpE leader](folds/atpE-leader/) | before atpE (ATP synthase subunit c), Terriglobia, Acidobacteriota | 5 of 39 frozen pairs covary, 4 stacked in one helix, in 194 unseen sequences; 13.3 expected | new RNA |
| [Sulfolobaceae hairpin](folds/sulfolobaceae-hairpin/) | after a small gene of unknown function, Sulfolobaceae (archaea) | 6 of 17 frozen pairs covary in 26 unseen sequences; 3.5 expected; 0 of 10 coding controls passed | new RNA, on narrower evidence |
| [rpsF leader](folds/rpsF-leader-chloroflexota/) | before rpsF (ribosomal protein S6), Anaerolineae, Chloroflexota | 5 of 35 frozen pairs covary, in two helices, in 110 unseen sequences; 13.6 expected | most likely the known S6:S18 leader, in a form that Rfam, the main database of RNA families, misses in all 312 Chloroflexota leaders searched (its model RF02893) |

In plain words: two leaders of bacterial housekeeping genes fold in a way that evolution has kept, and Rfam has no family that matches them. A hairpin after a small archaeal gene is new too; in the one species with published RNA-end data, *Sulfolobus acidocaldarius*, the gene's message often ends just after it. The fourth fold is most likely a known RNA family, the leader that binds ribosomal proteins S6 and S18, in a form that Rfam does not detect in these bacteria.

## What is not claimed

- **Function is unknown for all four.** None has been made, probed, mutated or bound in a laboratory.
- The rpsF leader's identity as the S6:S18 leader is the most likely reading of its gene, layout and gene order; there is no binding test.
- The hairpin's message ends near it in one species only. The check for a run of U's after it was made after seeing the data, and finds one after only 12 of 58 sequences.
- The rule that drops pairs sharing a column was written after seeing the bacterial controls, so it is post hoc for the three bacterial folds (it was fixed in advance for the hairpin).
- Part of two predictions could not be tested. R-scape did not score helix 1 of the atpE leader (17 of its 39 frozen pairs) or 7 pairs of the rpsF leader's helix 1, because the alignment has gaps on one side of them in more than four in five of the held-out sequences. "Expected" counts only the pairs R-scape scored.
- Each folder's README says which observation would change its verdict.

## How to check a claim

With Infernal 1.1.5 and R-scape 2.0.4.a installed:

```sh
git clone https://github.com/vaportown/rna-folds && cd rna-folds

# 1. The frozen files are the ones committed before the test
shasum -a 256 folds/*/frozen/*          # compare with each folder's MANIFEST.tsv

# 2. The frozen pairs covary on held-out sequences (registered command)
mkdir -p out
R-scape --nofigures --lancaster -s --outdir out --outname r folds/rplL-leader/heldout-test/test.sto
grep 'BPAIRS expected' out/r.power      # 16.5 +/- 1.2
grep -c '^\*' out/r.cov                # 10

# 3. A genome carries a fold (genome.fna: any genome in FASTA)
cmsearch --hmmonly -E 1e-5 -Z 353.2 folds/atpE-leader/model/frozen.noss.cm genome.fna
cmsearch -E 1e-5 folds/atpE-leader/model/atpE-leader.r4.cm genome.fna
```

Pairs fewer than 4 columns apart are not counted; that is why R-scape's own summary for the atpE leader says 6 where the registered count is 5. The `frozen.noss.cm` models are not calibrated (use `--hmmonly`); the refined models with structure (`*.r3.cm`, `*.r4.cm`, `*.frozen.cm`) are calibrated. The freeze commits (7d4e3e6 for the leaders, 02988ed for the hairpin) are in a private working repository; their ids and the SHA-256 of every frozen file are given here, but their dates cannot be checked from this repository.

## Layout

- `folds/<name>/`: one folder per fold: `frozen/`, `heldout-test/`, `genomes/`, `three-alignments/`, `curated/`, `checks/`, `drawings/`, `model/`, a README and a `MANIFEST.tsv` with SHA-256 and source of every file.
- `controls/`: frozen coding-window and positive controls (`frozen/`) and the registered result tables (`registered/`).
- `design/`: the frozen test designs, as committed before each test.
- `pipeline/`, `analysis/`: the code the project ran.
- `docs/`: the article (GitHub Pages).
- `TECHNICAL-SUMMARY.md`: the results in technical form.
- `LEFT-OUT.tsv`: files of the working repository not published here, and why.
- `tools/check_public.py`: the check run on this tree before publication.

## Tools and versions

Infernal 1.1.5, R-scape 2.0.4.a (with CaCoFold and R2R), ViennaRNA 2.8.0, Easel, CMfinder 0.4.1.9, BLAST+ 2.17.0, MAFFT 7.526 (L-INS-i), Prodigal 2.6.3, MMseqs2 20-ae60e, seqkit 2.14.0, HMMER 3.4 (nhmmer), RNAcode 0.3.1 and skani 0.4.0. Reference data: GTDB release 232 and Rfam 15.1. The bacterial work ran on an arm64 machine; the end of the archaeal screen and the hairpin's test ran on another machine, an x86_64 Linux server, with the same tool versions. Near-tied hits can come out slightly differently on the two (for example 118.2 against 118.8 bits for one hit).

## Running the code

The scripts in `pipeline/` and `analysis/` are the ones the project ran, exported from the private working repository at commit 649d5e5. Two kinds of change were made for publication: where tools and folders are found, and the wording of a few comments and messages that named machines. Nothing else in their behaviour changed. Each script states its usage in its first lines. Paths are taken from these environment variables; with none set, every tool is looked up on `PATH` and the data folder is `data/` at the repository root.

| Variable | Default | Meaning |
|---|---|---|
| `RNA_FOLDS_TOOLS` | the folder holding `cmsearch` on `PATH` (shell scripts); bare tool names on `PATH` (Python) | Folder with Infernal 1.1.5, R-scape 2.0.4.a, ViennaRNA 2.8.0 and the Easel `esl-*` tools |
| `RNA_FOLDS_X86_TOOLS` | the folder holding `cmfinder04.pl` on `PATH` | Folder with CMfinder 0.4.1.9 (used only by `pipeline/leader_cmfinder.py`) |
| `RNA_FOLDS_RNACODE` | `RNAcode` on `PATH` | The RNAcode 0.3.1 binary (used by `pipeline/triage.py`) |
| `RNA_FOLDS_BIN` | bare names on `PATH` | Optional folder for `blastn`, `mafft`, `mmseqs` and `nhmmer` |
| `RNA_FOLDS_ROOT` | the repository root, found from the script's own location | Root holding `pipeline/`, `analysis/` and `data/` |
| `RNA_FOLDS_DATA` | `$RNA_FOLDS_ROOT/data` | Working data: genomes, intergenic-region databases, Rfam, search outputs (not included in this repository; see each script's usage) |

Scripts call `/usr/bin/python3` (3.9 or later) directly, as they were run. Python scripts that take tool paths as options (for example `rscape_run.py --rscape`) still accept them. No source file was left out of the export.

The frozen design files, some saved reports and some code comments mention a file LOG.md, folders named results/ and prereg/, and "the commit time on GitHub". These point into the private working repository, which is not published. `TECHNICAL-SUMMARY.md` and each folder's `MANIFEST.tsv` say where a result is in this repository, and `LEFT-OUT.tsv` lists what was left out.

## Licences

- Code (`pipeline/`, `analysis/`, `tools/`): MIT (`LICENSE`).
- This project's text, figures, alignments, tables and models: CC BY 4.0 (`LICENSE-CC-BY-4.0`).

Material from others keeps its own terms:

- Latin Modern fonts in `docs/assets/fonts/`: GUST Font License (included there).
- Lineage names in the genome lists and lineage tables come from the Genome Taxonomy Database (GTDB), release 232, which is under CC BY-SA 4.0.
- RNA family names and accessions come from Rfam 15.1, which is CC0.
- Sequences in the alignments and FASTA files come from public genome records at NCBI and are named by accession. Genomes and sequencing data are public; their own terms apply.
- The two positive-control alignments in `controls/frozen/` (RLC-53-1 and SRC-36-2) are derived from the supplementary data of Narunsky et al., *Nucleic Acids Research* 52:5152–5165 (2024), doi:10.1093/nar/gkae248, published under CC BY 4.0.

## How to cite

See `CITATION.cff`: hraness, *rna-folds: four structured RNAs in bacteria and archaea, each predicted, frozen and tested on held-out genomes* (2026), https://github.com/vaportown/rna-folds.

## How this work was done

The screen was designed and run with AI coding agents (Claude, made by Anthropic) under a person's direction. The agents wrote the code, ran the searches and drafted the analysis and the text; the person set the questions and the standards of evidence. Every claim rests on saved outputs and on public genomes and sequencing data. The outputs behind the four folds' tests are in this repository; those behind the screen-wide counts and a few checks are not (`LEFT-OUT.tsv`). No claim has been tested in a laboratory. The commits that froze the predictions are in a repository that is not public, so nobody outside the project can check when they were made.

## Questions

Please open an issue on the repository's issue tracker.
