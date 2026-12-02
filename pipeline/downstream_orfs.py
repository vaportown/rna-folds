#!/usr/bin/env python3
"""downstream_orfs.py <rows.tsv> <alignment tag> <out.faa>
For each row of a published alignment whose motif ends at a start codon (the
paper's drawing shows ...AUG U at the 3' end), fetch the sequence after it from
NCBI (efetch, the row's strand) and translate the ORF that starts within the
last 12 nt of the row, up to 400 codons. Writes the proteins to out.faa."""
import csv, os, re, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncbi  # noqa: E402
import cds_family  # noqa: E402

rows, tag, out = sys.argv[1], sys.argv[2], sys.argv[3]
done = set()
with open(out, "w") as fh:
    for r in csv.DictReader(open(rows), delimiter="\t"):
        if r["alignment"] != tag or not r["row"].startswith(("NZ_", "NC_")):
            continue
        m = re.match(r"(.+)/(\d+)-(\d+)$", r["row"])
        acc, s, e = m.group(1), int(m.group(2)), int(m.group(3))
        if (acc, e) in done:
            continue
        done.add((acc, e))
        if s < e:
            a, b, strand = e - 30, e + 1250, 1
        else:
            a, b, strand = max(1, e - 1250), e + 30, 2
        txt = ncbi.eutil("efetch", db="nuccore", id=acc, seq_start=a, seq_stop=b, strand=strand,
                         rettype="fasta", retmode="text")
        time.sleep(0.4)
        txt = txt.decode() if isinstance(txt, bytes) else txt
        seq = "".join(l.strip() for l in txt.splitlines() if not l.startswith(">")).upper()
        # the row ends at position 31 of seq; look for a start codon ending there or shortly before
        best = None
        for k in range(14, 34):
            if seq[k:k + 3] in ("ATG", "GTG", "TTG"):
                p = cds_family.translate(seq[k:k + 1200])
                p = p.split("*")[0]
                if not best or len(p) > len(best[1]):
                    best = (k, p)
        k, p = best if best else (None, "")
        print(f"{r['row']}\t{r['assembly']}\tstart_offset={None if k is None else k - 30}\taa={len(p)}\t{p[:40]}")
        if len(p) >= 60:
            fh.write(f">{r['row']}|{r['assembly']}\n{p}\n")
