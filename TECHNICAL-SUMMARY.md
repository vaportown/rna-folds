<!-- Scrubbed copy of the private FINDINGS.md at commit 649d5e5. Changes: private paths mapped to this repository's paths, references to the private working log reworded, and the Files section rewritten for this repository's layout. No number or verdict was changed. The section "Notes added for this release" is new. -->

# Technical summary

This project looked for structured RNAs that nobody has described in the intergenic regions of bacterial and archaeal genomes. Its last stage was to take three of the screen's near misses, leaders of housekeeping genes with two covarying pairs each where a candidate needed three, and settle each the way a motif lab would before publishing. The archaea wave's one candidate without a flag, a hairpin in *Acidianus*, was then frozen and tested the same way. This file gives the verdicts and the evidence for them. The full working log stays in the private working repository; this file and the article (`docs/index.html`) give the record that this repository supports.

## Notes added for this release

These two notes are not in the private text this file was copied from.

- **Pairs R-scape did not score.** R-scape scores a pair only if each of its two columns holds a letter in more than a quarter of the sequences. In the held-out tests it scored all 20 placed pairs of y14 and all 17 of q00303, but 22 of y01's 39 (the 17 pairs of frozen helix 1 were left out) and 28 of y07's 35 (the 7 placed pairs of helix 1 were left out). "Power predicted" counts scored pairs only. y01's 13.3 includes 1.7 from two closely spaced pairs (columns 128-131 and 129-130) that the test does not count; its other 20 scored pairs have 11.6.
- **The RNA-seq ratios for y14.** Mean coverage in the three runs together is 2,700.6 over rplL, 262.1 over rplJ and 1,932.2 over y14 (`folds/rplL-leader/checks/rnaseq/all_three.txt`). So y14's coverage is 7.4 times rplJ's ("about seven times" below; 3.5 to 15.7 in the single runs), and rplL's is 10.3 times rplJ's ("about ten times" below; 4.8 to 20.1).

## The answer

Three of the four leads are new structured RNAs: two leaders of housekeeping genes in bacteria, and a hairpin in the tail of a small gene's message in archaea. The fourth is most likely a known RNA, in a form that Rfam misses.

| rank | lead | where | verdict | the test that counts |
|---|---|---|---|---|
| 1 | y14 | before rplL (ribosomal protein L7/L12) in Opitutales, Verrucomicrobiota | **new structured RNA**: a three-way junction of about 46 nt | 10 frozen pairs covary, in all three helices, in 541 sequences from genomes the prediction never saw; power predicted 16.5 |
| 2 | y01 | before atpE (ATP synthase subunit c) in Terriglobia, Acidobacteriota | **new structured RNA**: one irregular hairpin of about 50 nt | 5 frozen pairs covary, 4 of them stacked in one helix, in 194 such sequences; power predicted 13.3 |
| 3 | y24 q00303 | after a gene for a hypothetical protein (DFR86_RS14875 and its homologs) in Sulfolobaceae, Thermoproteota (archaea) | **new structured RNA**: one hairpin of 17 bp in two helices, just past the gene's end; in *Sulfolobus acidocaldarius* the gene's message often ends at it | 6 frozen pairs covary, in both helices, in 26 such sequences; power predicted 3.5 |
| 4 | y07 | before rpsF (ribosomal protein S6) in Anaerolineae, Chloroflexota | **known RNA in a new form**, most likely: the S6:S18 ribosomal-protein leader, by its gene, layout and gene order (no binding test), which Rfam's RpsF_leader (RF02893) detects in none of 312 Chloroflexota leaders | 5 frozen pairs covary in two helices in 110 such sequences; power predicted 13.6 |

y14 ranks above y01 on the evidence. It has three supported helices where y01 has one helix and one pair, and 541 held-out sequences where y01 has 194. y14 also holds in both sequence-only alignments, and in another lab's RNA-seq its coverage starts rising just before it and is about seven times rplJ's over it.

q00303 ranks third. It passed the same kind of frozen test, with both verdict rules fixed in advance: all three pairs that covaried at the freeze covaried again, 6 pairs covaried where power predicted 3.5, and none of its 10 coding-window controls was supported. Its evidence is narrower than y14's and y01's: 26 held-out sequences, all but one from one family, against their 541 and 194, and RNA data from one species. In that species, *S. acidocaldarius*, published Term-seq reads show the gene's message running through the hairpin and often ending at it, as at a terminator. But the U-run that follows it there follows only 12 of the 58 sequences, nearly all in *Sulfolobus* and *Saccharolobus*. The ranking puts the new RNAs first, ordered by the weight of their evidence, and then y07, which is most likely a known RNA. None of the three new RNAs has a known function.

Archaea, wave 1, finished on 2026-12-01, with 242 segments of four archaeal genomes expanded. Its five long segments are CRISPR arrays: 91 to 100% of their covarying pairs are spaced by the repeat's period, and none reached level 3. Of its 14 candidates, three are tRNA-derived, six are repeats and one is a terminator. Three of the four structured ones carry the boxes of an H/ACA guide RNA, and one of those is a known guide, sR-h45. The fourth, y24's q00303 in *Acidianus*, is the only candidate with no flag: one hairpin of 17 bp, in 32 sequences from 11 genera of one family (Sulfolobaceae), with three covarying pairs where power predicted 2.6. In 28 of the 32 it begins at the 3′ end of a small ORF on its own strand. Its structure and test were then frozen (`design/archaea/`), and it was tested on 713 held-out genomes. It passed by both rules fixed in advance, so it ranks third (working log, 2026-12-01, evening). Term-seq reads from one species and a check for a U-run after the hairpin followed (working log, 2026-12-01, night). The wave's other candidates were not tested this way.

## How each lead was judged

1. **Frozen first.** Each leader's structure, folded by CaCoFold from its first homologs, was committed in 7d4e3e6, before any search that could return new homologs (`design/bacteria/`, `folds/*/frozen/`). The test was committed with it (`design/bacteria/README.md`). q00303's structure and test were committed the same way, in 02988ed (`design/archaea/README.md`).
2. **Held-out sequences.** The gene's leaders were collected from far more genomes of the lineage than the screen held. A model of the frozen alignment, built without its structure (`cmbuild --noss`), found the leaders' homologs and aligned them, so the frozen structure could not shape the alignment. Only homologs from genomes the prediction never saw count. Hits identical to a frozen row are dropped. q00303 is not in a leader, so its model searched the intergenic regions of 745 archaeal genomes.
3. **The verdict rule**, fixed before any test:
   - *supported*: at least 2 frozen pairs covary (R-scape 2.0.4.a, E < 0.05), stacked in one frozen helix;
   - *not supported*: R-scape expects 3 or more to covary and at most 1 does;
   - *untested*: anything else.

   For q00303, the column rule (under Controls) was fixed in advance too, and the lead had to pass both rules.
4. **Robustness.** Each test was repeated without the hits closest to a frozen row (identity cuts at 90, 85 and 80%). The same sequences were realigned with MAFFT L-INS-i, a second sequence-only method. An alignment made with a structure model is reported beside these but never counted, because it can move residues to make pairs.
5. **Search to convergence.** Infernal searched the leaders again and again, rebuilding the model from each round's hits, until the set stopped growing (`pipeline/refine.py`). The lineage tables come from the last round.
6. **Curation.** The final structure keeps the pairs that the frozen test, both sequence-only alignments and CaCoFold's own fold agree on. It drops pairs that most sequences cannot form. R-scape then drew it (R2R) and gave its power table. These curated counts are not independent evidence, since the structure was chosen after seeing the sequences; the frozen tests are.
7. **Controls.** Coding windows were frozen and tested the same way and should fail. The 2024 paper's narrow motifs were meant to pass.
8. **Exclusions and biology.**
   - Coding: RNAcode.
   - tRNA, tmRNA and tRNA-Sec: their Rfam models without the HMM filter stages (`cmsearch --nohmm`).
   - Copies elsewhere: BLAST against the whole genome.
   - Known RNAs: all of Rfam 15.1, and nhmmer with the 6,812 searchable of 6,814 published motifs and Rfam's families.
   - Biology: the Shine–Dalgarno, any terminator, mimicry of rRNA, and public RNA-seq from other labs.

## Controls

| tests | how many | supported by the frozen rule | supported by the column rule (post hoc for the bacteria) |
|---|---|---|---|
| coding windows, Terriglobia | 9 | 1 (c00068) | 0 |
| coding windows, Caldilineales | 8 | 0 | 0 |
| coding windows, Sulfolobales (archaea) | 10 | 0 | 0 |
| the four leads | 4 | 4 | 4 |
| the 2024 paper's motifs RLC-53-1 and SRC-36-2 (4 freezes) | 4 | untested | untested |

The column rule was defined after the Terriglobia controls had been seen, and is labelled post hoc wherever it is used for the bacteria. For the archaeal lead and its controls, it was fixed before the test. It drops every significant pair that shares a column with another significant pair, since a column in a real helix pairs only once. c00068's four pairs use two columns on each side. The leads' pairs never share a column: y01's 5 significant pairs use 10 columns, y07's 5 use 10 and y14's 10 use 20 (`analysis/posthoc_columns.py`, `controls/registered/posthoc_columns.txt`). q00303's 6 use 12 (`folds/sulfolobaceae-hairpin/heldout-test/verdicts.tsv`). The Caldilineales windows were fresh controls for the rule, and none came close. The Sulfolobales windows were frozen and committed before they were tested (8377950), and none was supported by either rule. None of the 60 expanded windows had passed the lead's own selection at its freeze, 2 significant pairs stacked in one helix. No Opitutales coding windows were run.

The positive controls could not be tested. RLC-53-1 has no homologs among 133 held-out rpmI leaders. SRC-36-2 has 5 among 118, too few for any pair to be expected to covary. The working positive control is y07: it was frozen before we suspected it was the known S6:S18 leader, and it passes. Like y01 and y14, it shows fewer covarying pairs than power predicts: 5 against 13.6.

The registered results tables are in `controls/registered/`: `heldout_leads.tsv`, `heldout_coding.tsv` and `heldout_positive.tsv`.

## y14: a three-way junction before rplL in Opitutales

**Where.** In *Coraliomargarita akajimensis* (NC_014008.1, + strand), y14 spans 3,273,272–3,273,317. That is in the 147-nt spacer between rplJ (it ends at 3,273,189) and rplL (it starts at 3,273,337).

**Structure** (15 pairs; `folds/rplL-leader/curated/`):
- helix 1: 6 bp, running straight into helix 2;
- helix 2: 4 bp, loop ACGAU;
- J2/3: a 6-nt junction, UUAAAU;
- helix 3: 5 bp, loop CAAC;
- J3/1: a single G.

**Evidence from outside us.**
- *The registered test.* 1,040 rplL leaders were searched: 938 from Opitutales and 102 from other orders of Verrucomicrobiota. 998 of them come from genomes the prediction never saw. The test found 541 hits in 541 genomes, and all 20 frozen pairs mapped. 10 covary (E 1.9e-10 to 0.018): 4 in helix 1, 3 in helix 2 and 3 in helix 3. Power predicted 16.5. Without the hits within 80% identity of a frozen row, 418 sequences remain and 12 pairs covary (16.0 expected).
- *Alignment methods.* The sequence-only model's alignment gives 10 and MAFFT's gives 12. The structure model's gives 16, which is not counted. Helix 1's outer five frozen pairs have power 0.94–1.00 and covary in neither sequence-only alignment, so the curated structure drops them.
- *R-scape's own fold.* Given no structure, CaCoFold folds both sequence-only alignments into the same three-way junction.
- *Public RNA-seq* from another lab, of *Termitidicoccus mucosus* TSB47 (PRJNA890383; 3 runs, stranded). y14 is read at 0.72 of rplL's mean coverage and rplJ at 0.10. Coverage starts to climb about 30 nt before y14 and keeps rising into rplL. The piles of read 5′ ends just before y14 are no taller, relative to their neighbours, than piles inside genes (6.8 at most, against 6.7 at the coding background's 99th percentile and 8.5 at its 99.9th), and a read's 5′ end cannot tell a transcription start from a processing cut or a reverse-transcription stop. So y14 lies near the 5′ end of an RNA that covers rplL and is about ten times as abundant as rplJ's, whether a promoter or processing makes that end.

**Where it is found.** The search converged in three rounds: 888, then 896, then 886 hits, with no new hit in round 3. y14 is in 885 of the 938 Opitutales leaders (94%), in 39 of the 40 Opitutales families and 167 of the 176 genera that have leaders in the set. It is in 1 of the 2 leaders of CAZIPW01, an order known only by its GTDB code, and in none of 100 leaders from 22 other orders. Verrucomicrobiales and Chthoniobacterales have only 3 leaders each in the set, so "only in Opitutales" is provisional.

**Ruled out.**
- *Coding:* RNAcode's best p is 0.78 over the core.
- *tRNA and relatives:* no tRNA hit; tmRNA hits on part of its model at E ≥ 0.31.
- *Copies:* BLAST finds y14 only in its own place in the genome.
- *Known RNAs:* all of Rfam, run on the query segment, matches only ceN115, at E 4. L10_leader, the known rplJ–rplL regulator, gives a best E of 0.32 on the 152 rplL leaders. Among the published motifs, two weak hits fall on y14's 42 first homologs (HMP2_4895, E 0.003; Rfam's serC, E 0.007). Neither motif hits y14's place in the leaders.

**Biology.** The fold ends 5 nt before rplL's Shine–Dalgarno and leaves it free, and no U-tract follows it. Leaders of ribosomal-protein genes often copy the protein's binding site on rRNA. L7/L12 binds L10, and the L10–L12 stalk sits on the rRNA's GTPase-associated centre, a three-way junction. y14 is also a three-way junction, with junction strands of 0, 6 and 1 nt. RNAfold folds *C. akajimensis*'s GTPase-centre copy alone into a three-way junction with strands of 0, 4 and 1 nt, but that copy was found with an *E. coli* 58-mer written from memory, and the fold of a 58-nt piece is not the centre's solved structure, so the comparison is weak. The two share no sequence. Mimicry is the leading hypothesis, and an in vitro binding test of y14 with the L10–L12 stalk, or with L11, would decide it. Helix 3 folds in two registers across the order (168 and 151 of the 541 sequences). Covariation supports the frozen register with three pairs (48-63, 51-60 and 52-59) and the other with one (50-62).

## y01: a hairpin before atpE in Terriglobia

**Where.** In *Edaphobacter paludis* (NZ_CP121194.1, atpE's strand), y01 spans 2,623,450–2,623,502. That is in the 127-nt spacer between atpB and atpE.

**Structure** (15 pairs; `folds/atpE-leader/curated/`). It is one irregular hairpin. Helix 2 is its base, helix 3 its middle and helix 4 its tip. Helix 3 (G-C, U-A, G-C) is invariant, so it is conserved but cannot be tested by covariation.

**Evidence from outside us.**
- *The registered test.* It searched the class-dense Terriglobia database: 1.6 million intergenic sequences from 657 Acidobacteriota genomes, 466 of them Terriglobia, with 1.47 million sequences from genomes the prediction never saw. It found 194 hits in 192 genomes. 5 frozen pairs covary: 4 stacked in helix 4 (E 1.8e-9 to 1.6e-4) and 1 in helix 2 (E 0.0016). Power predicted 13.3. Without the hits within 80% identity of a frozen row, 94 sequences remain and 6 pairs covary, 4 in helix 4 and 2 in helix 2.
- *Alignment methods.* In both sequence-only alignments of the 301 unseen-genome leaders that the structure search found, helix 4's outer pairs and helix 2's pair 53-92 covary. The search that found these 301 used the structure, but both alignments were made without it. They come from 301 genomes, all 192 of the registered test's among them. The structure model makes all of helix 2 covary by moving residues in 125 sequences, and that is not counted.
- *Public RNA-seq* from other labs, of three strains that carry y01: *Terriglobus roseus* and Acidobacteriaceae KBS 83 (PRJNA635786) and *Granulicella* sp. WH15 (PRJNA559284). The region is transcribed as part of atpE's message. In the two stranded libraries, coverage rises 2.2- and 2.6-fold from atpB's end to y01's helix 2. *Acidobacterium capsulatum* lacks y01 and shows a similar step, so the step does not need y01. These data neither show nor exclude a separate y01 RNA.

**Where it is found.** The search found 350, 395, 399 and then 400 hits in four rounds, so it has all but stopped growing. The last round's 400 hits come from 374 genera. y01 is in 400 of the 418 Terriglobia leaders (96%) and in none of the 131 leaders from the phylum's other four classes. *Acidobacterium* is among the five genera without it.

**Ruled out.**
- *Coding:* RNAcode's p is 0.85 over the core. atpE's frame upstream of the start codon is open across y01 in 23% of the leaders that carry it, against 35% of those without it. An in-frame start codon in helix 4's loop is in frame and open in only 23 of 301 leaders.
- *tRNA and relatives:* no tRNA hit among the last round's 400 hits; tmRNA hits on short parts of its model at E ≥ 0.16, and tRNA-Sec at E ≥ 3.3.
- *Copies and rRNA:* BLAST against the whole genome, rRNA operons included, finds only y01 itself.
- *Known RNAs:* Rfam's ATP synthase element ATPC gives a best E of 4.8 on the 549 atpE leaders. All of Rfam, run on the query segment, matches only unrelated families, the closest at E 0.32. The published motifs give no hit on y01's homologs. The 2024 paper's motifs that hit atpE leaders lie 5′ of y01 and overlap it by at most 9 nt.

**Biology.** y01 ends 9 nt before atpE's nearer candidate Shine–Dalgarno and leaves it free. No terminator follows it, and it copies no rRNA. Its function is unknown, and the fold suggests no mechanism. Two experiments would test it. Mapping RNA 5′ ends in a Terriglobia strain would show whether the message is cut at y01. Mutating one side of helix 4, then restoring the pairs on the other, would show whether the fold matters for atpE's expression.

## q00303: a hairpin after a small gene in Sulfolobaceae

**Where.** In *Acidianus sulfidivorans* JP7 (NZ_CP029288.2, + strand), helix 1 pairs 623,058–623,065 with 623,097–623,104, and helix 2 pairs 623,070–623,078 with 623,084–623,092. That is in the 160-nt spacer between two convergent genes. DFR86_RS14875, a 300-nt gene for a hypothetical protein (WP_110379531.1) on the hairpin's strand, ends 28 nt before it. DFR86_RS14880, for an Lrp/AsnC ligand-binding domain protein, ends 85 nt after it.

**Structure** (frozen, not curated; `folds/sulfolobaceae-hairpin/frozen/`). It is one hairpin of 17 bp: helix 1 (8 bp) and helix 2 (9 bp, closing a 5-nt loop), separated by a 4 × 4 internal loop.

**Evidence from outside us.**
- *The registered test.* The model searched the intergenic regions of 745 archaeal genomes: 336 of the order Sulfolobales, 278 of them added for this test, and 409 from 35 other orders. 713 of them are outside the prediction's 32.
  - It found 26 hits in 25 genomes, and all 17 frozen pairs mapped.
  - 6 pairs covary (E 6.6e-7 to 0.018), 2 in helix 1 and 4 in helix 2, where power predicted 3.5. The three pairs that covaried at the freeze are among them.
  - Without the hits within 80% identity of a frozen row, 13 sequences remain and 4 pairs covary, 2 in each helix (1.6 expected).
- *Alignment methods.* MAFFT's alignment gives 5 pairs, in both helices. The structure model's gives 6, which is not counted.
- *Controls.* None of the 10 coding windows frozen and tested the same way was supported, by either rule.

**Where it is found.**
- It is in 56 of the 58 Sulfolobaceae genomes searched, one genome per species: all 32 seen ones and 24 of the 26 held out. The two without it are the smallest and third-smallest of the 25 added Sulfolobaceae assemblies (0.80 and 1.20 Mb, against a median of 1.86 Mb), so they may lack it only because they are incomplete.
- Outside the family, it is in 1 of 687 held-out genomes. That hit is in a *Caldisphaera* genome (Acidilobaceae) derived from a metagenome, on a contig without the gene.
- 20 of the 26 held-out hits start between 19 nt inside a homolog of DFR86_RS14875 and 11 nt past its end, on its strand.

**Ruled out.**
- *Coding:* RNAcode's p is 0.16 on its first homologs.
- *tRNA and relatives:* none of the screen's hits lies on a tRNA, tRNA-Sec or tmRNA gene.
- *Copies:* the genome has one.
- *Known RNAs:* all of Rfam, run on the segment with 40 nt on each side, matches only unrelated families; the closest is at E 0.39, outside the hairpin. nhmmer finds none of the published motifs or Rfam's families in its 32 first homologs.

**Biology.** It sits in the gene's 3′ untranslated region, where the message often ends in the one species measured. Covariation alone cannot tell an RNA hairpin from a DNA inverted repeat, such as a protein's binding site. The pair types lean towards an RNA on the gene's strand. Read on that strand, the held-out sequences have 43 G·U pairs and 9 A·C mismatches, which would read as 9 G·U and 43 A·C on the other strand. That check is post hoc, and it is biased, because CaCoFold chose the pairs on the gene's strand. The gene's protein is of unknown function.

**RNA ends in one species** (`folds/sulfolobaceae-hairpin/checks/term-seq/`). Dar et al. (2016) mapped RNA 3′ ends by Term-seq in *Sulfolobus acidocaldarius* (GCF_000012285.1), one of the 32 seen genomes. We mapped their three libraries (ENA PRJEB14292) to its genome and counted 3′ ends on the gene's strand.
- The message runs through the hairpin. The 9 nt between the gene's stop codon and the hairpin hold 11, 3 and 9 ends in the three libraries, and the hairpin's paired span 46, 10 and 23.
- Up to 75 nt past the stem, most ends fall in the 9 nt right after it (1,400, 684 and 666) and in a UUUU 10–13 nt after it (1,547, 525 and 680). 99% of the fragments that end there begin before the hairpin, so they carry all of it.
- A second, larger cluster of ends lies 76–111 nt past the stem. 42–64% of the fragments that end there begin before the hairpin, and most of the rest begin near one point, about 20 nt after the UUUU.

So in this species the hairpin is at a 3′ end of the gene's message, where an intrinsic terminator would be, and part of the transcription carries on past it. Term-seq cannot tell termination there from a longer RNA trimmed back to the hairpin.

**A U-run in some sequences only** (post hoc; `folds/sulfolobaceae-hairpin/checks/u-run/`). A UUUU within 9–20 nt after the stem, where it lies in *S. acidocaldarius*, follows 12 of the 58 sequences (32 seen, 26 held out), against 6.2 expected by chance. 10 of the 12 are in *Sulfolobus* and *Saccharolobus*, 10 of their 13 sequences. None of the 9 *Acidianus*, 6 *Metallosphaera* or 3 *Stygiolobus* sequences has one. So a terminator's U-run cannot explain why the hairpin and its pairs are conserved across the family. Whether the message ends at it outside *S. acidocaldarius* is unknown. A hairpin at a message's 3′ end can also protect the message from decay from that end.

*Correction (2026-12-01).* This section said earlier that no U-tract follows the hairpin in any of the 58 sequences, so it does not look like an intrinsic terminator. That test read only the 8 nt after the stem, and missed the UUUU 10 nt after it in *S. acidocaldarius*.

## y07: most likely the S6:S18 leader, in a form Rfam misses

**Where.** In *Caldilinea aerophila* it lies on the − strand, rpsF's. Helix 3 (2,192,154–2,192,176) is a 9-bp hairpin ending about 30 nt before rpsF's start codon. Helix 4 (2,192,183–2,192,216) is a 14-bp hairpin 60–93 nt upstream of it.

**Structure** (24 pairs on rpsF's strand; `folds/rpsF-leader-chloroflexota/curated/`):
- helix 4: an extra hairpin on the 5′ side;
- P1: an invariant CUUUCU:AGAAAG helix;
- helix 3, inside P1;
- an 8-nt bulge, NUCUCCAK.

R-scape expects 6.3 of the 24 pairs to covary and finds 5. The aggregated E-values are 3.9e-14 for helix 3, 7.6e-11 for helix 4 and 1.7 for P1, which cannot covary because it never varies.

**Evidence from outside us.**
- *The registered tests.* The first searched the chloro group database's 167 rpsF leaders, 138 of them from genomes the prediction never saw, and found no hits, so it was untested. The second searched 312 rpsF leaders from Chloroflexota genomes, 145 of them Caldilineales, 283 of them from genomes the prediction never saw. It found 110 hits. 5 frozen pairs covary: 3 in helix 3 and 2 in helix 4. Power predicted 13.6. Helix 3's three pairs hold in both sequence-only alignments; helix 4's two hold in one.

**Why it is most likely the known leader.**
- *Layout.* y07's layout is the one Fu et al. 2014 drew for the Bacillota and Actinomycetota form: the extra hairpin, then P1 enclosing P2 and a bulge with the CC.
- *Gene order.* The genes run rpsF–ssb–rpsR, the arrangement in those phyla.
- *Cross-recognition.* A structure model of y07 also recognizes 8 of the 13 *Chloroflexus* leaders, which carry the canonical hallmark.
- *Rfam misses it.* Rfam's RF02893 finds none of the 312 Chloroflexota leaders at 10 bits or more (its gathering threshold is 37).

What this lead adds is a form of a known family that Rfam misses in the Chloroflexota leaders searched, with a structure tested on held-out sequences. Eckert and Weinberg (2020) reported the same kind of result for the Chlorobi. No binding test was done.

## Limits

- **Genome coverage.** "Every genome of the class" was approximated:
  - y01: Terriglobia topped up to two quality-filtered genomes per genus, in a database of 657 Acidobacteriota genomes (466 of them Terriglobia);
  - y14: every GTDB r232 species representative of Opitutales at medium quality (1,077 added);
  - y07: every such representative of Caldilineales and nearby orders (154 added);
  - q00303: every such representative of Sulfolobales that the archaea database lacked (268 added), and the most complete assembly of each new species-level cluster among the 67 NCBI Sulfolobaceae assemblies that GTDB r232 lacks (10 added, assigned by skani).

  Metagenome contigs entered only as the MAGs that GTDB holds. No search of raw metagenome assemblies was made.
- **Controls.**
  - No Opitutales coding windows were run.
  - The 2024 paper's motifs had too few homologs to test.
  - The column rule was defined after seeing the bacterial controls, so it is post hoc for the bacterial leads.
- **Curated structures.** Their covariation counts are not independent, and y14's helix 3 was not curated sequence by sequence across its two registers.
- **q00303.** Its evidence comes from 26 held-out sequences, all but one from one family. Its search was not run to convergence, and its structure was not curated. Its RNA data come from one species, *S. acidocaldarius*, where Term-seq cannot tell termination from a 3′ end trimmed back to the hairpin. The U-run check is post hoc, and the sequences are relatives, so its comparison with chance is optimistic.
- **RNA-seq.** It shows only that each region is transcribed. No 5′-end mapping, probing or binding was done, and y07's own RNA-seq (one *C. aerophila* run) was not mapped.
- **Biology.** Function is unknown for all three new RNAs. Only experiments can test the y14 mimicry hypothesis and y01's role.

## What would change a verdict

- **y14:** the L10–L12 stalk or L11 binding it in vitro would support the mimicry hypothesis, and no binding would weaken it. Leaders from many more Verrucomicrobiales and Chthoniobacterales would settle whether it is confined to Opitutales.
- **y01:** a 5′ end mapped at the hairpin, or a compensatory-mutation effect on atpE's expression, would give it a function.
- **y07:** S6 and S18 binding a *Caldilinea* leader would confirm the identity.
- **q00303:** Term-seq or RNA-seq of a strain that carries it, such as *S. acidocaldarius*, would show whether the gene's message runs through the hairpin, as a 3′ untranslated region would. A message that ends before it would leave open that the hairpin is a DNA element, and weaken the verdict. *Done for S. acidocaldarius (2026-12-01): the message runs through it and often ends at its base and at the U-run after it, and part of it runs on.* Two tests remain. RNA 3′ ends mapped in a genus without the U-run, such as *Acidianus* or *Metallosphaera*, would show whether the message ends at the hairpin there too. Breaking the pairs in *S. acidocaldarius*, then restoring them, would show whether the fold sets where the message ends or how long it lasts.

## Files

| | rplL leader (y14) | atpE leader (y01) | rpsF leader (y07) | hairpin (q00303) |
|---|---|---|---|---|
| folder | `folds/rplL-leader/` | `folds/atpE-leader/` | `folds/rpsF-leader-chloroflexota/` | `folds/sulfolobaceae-hairpin/` |
| frozen structure | `frozen/` | `frozen/` | `frozen/` | `frozen/` |
| registered result | `heldout-test/registered_result.tsv` | the same | the same | `heldout-test/verdicts.tsv` |
| held-out alignment, R-scape | `heldout-test/` | the same | the same | the same |
| curated alignment, R2R drawing, power | `curated/` | `curated/` | `curated/` | not curated |
| three alignments | `three-alignments/` | the same | the same | the same |
| lineage | `checks/lineage/` | `checks/lineage/` | not saved as a file | `genomes/`, `context/` |
| RNA data | `checks/rnaseq/` | `checks/rnaseq/` | not mapped | `checks/term-seq/`, `checks/u-run/` |

The coding-window and positive controls are in `controls/` and, for the hairpin, `folds/sulfolobaceae-hairpin/controls/`. The frozen test designs are in `design/`. The code is in `pipeline/` and `analysis/`. Some files were left out or scrubbed; `LEFT-OUT.tsv` and each folder's `MANIFEST.tsv` list them. The archaeal screen's group tables, its CRISPR spacing check and the comparison of the two machines are not included in this release.
