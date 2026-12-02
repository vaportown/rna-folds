#!/usr/bin/env python3
"""Print the text of a .docx (paragraphs) or .xlsx (rows, tab-separated) given as argv[1]."""
import re, sys, zipfile
p = sys.argv[1]
z = zipfile.ZipFile(p)
if p.endswith(".docx"):
    xml = z.read("word/document.xml").decode("utf-8", "replace")
    for para in re.findall(r"<w:p[ >].*?</w:p>", xml, flags=re.S):
        s = re.sub(r"<[^>]+>", "", para).strip()
        if s:
            print(s)
else:
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        sx = z.read("xl/sharedStrings.xml").decode("utf-8", "replace")
        shared = [re.sub(r"<[^>]+>", "", si) for si in re.findall(r"<si>(.*?)</si>", sx, flags=re.S)]
    for name in sorted(n for n in z.namelist() if n.startswith("xl/worksheets/sheet")):
        print("## " + name)
        x = z.read(name).decode("utf-8", "replace")
        for row in re.findall(r"<row[^>]*>(.*?)</row>", x, flags=re.S):
            cells = []
            for attrs, body in re.findall(r"<c([^>]*)>(.*?)</c>", row, flags=re.S):
                v = re.search(r"<v>(.*?)</v>", body, flags=re.S)
                v = v.group(1) if v else re.sub(r"<[^>]+>", "", body)
                if 't="s"' in attrs and v.isdigit():
                    v = shared[int(v)]
                cells.append(v.strip())
            print("\t".join(cells))
