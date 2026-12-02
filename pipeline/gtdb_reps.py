#!/usr/bin/env python3
"""Extract GTDB species representatives (and a genome -> representative map).

Usage: gtdb_reps.py <out_reps.tsv> <out_members.tsv> <metadata.tsv.gz> [...]

reps.tsv keeps one row per species representative with the columns we use to
pick genomes. members.tsv maps every GTDB genome to its species representative,
so a query genome that is not itself a representative can still be placed.
"""
import csv
import gzip
import sys

KEEP = [
    "accession", "gtdb_taxonomy", "checkm2_completeness", "checkm2_contamination",
    "contig_count", "n50_contigs", "gc_percentage", "genome_size",
    "ncbi_assembly_level", "ncbi_assembly_name", "ncbi_genome_category",
    "ncbi_refseq_category", "ncbi_organism_name", "ncbi_isolation_source",
    "ncbi_genbank_assembly_accession", "mimag_high_quality", "ncbi_translation_table",
]


def main():
    out_reps, out_members, inputs = sys.argv[1], sys.argv[2], sys.argv[3:]
    csv.field_size_limit(10**9)
    n_all = n_rep = 0
    with open(out_reps, "w", encoding="utf-8", newline="") as fr, \
         open(out_members, "w", encoding="utf-8", newline="") as fm:
        wr = csv.writer(fr, delimiter="\t", lineterminator="\n")
        wm = csv.writer(fm, delimiter="\t", lineterminator="\n")
        wr.writerow(KEEP)
        wm.writerow(["accession", "species_rep", "gtdb_taxonomy"])
        for path in inputs:
            with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                for row in rd:
                    n_all += 1
                    wm.writerow([row["accession"], row["gtdb_genome_representative"],
                                 row["gtdb_taxonomy"]])
                    if row["gtdb_representative"] == "t":
                        n_rep += 1
                        wr.writerow([row.get(k, "") for k in KEEP])
    print(f"{n_all} genomes, {n_rep} species representatives", file=sys.stderr)


if __name__ == "__main__":
    main()
