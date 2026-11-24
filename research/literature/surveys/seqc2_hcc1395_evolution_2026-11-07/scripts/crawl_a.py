#!/usr/bin/env python3
"""List the SEQC2 FTP HTTP index recursively. Prints size, last-modified and path."""
import re
import sys
import urllib.request

ROOT = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/"
ROW = re.compile(r'<a href="([^"?/][^"]*)">[^<]*</a>\s*(?:</td>\s*<td[^>]*>)?\s*(\d{4}-\d\d-\d\d \d\d:\d\d)?\s*(?:</td>\s*<td[^>]*>)?\s*([\d.]+[KMGT]?|-)?')


def walk(rel, out):
    try:
        html = urllib.request.urlopen(ROOT + rel, timeout=60).read().decode("utf8", "ignore")
    except Exception as e:  # keep going; a failed directory is reported, not hidden
        print(f"ERR\t-\t{rel}\t{e}", file=out, flush=True)
        return
    for m in ROW.finditer(html):
        name, date, size = m.groups()
        if name.startswith(("http", "/", "mailto")):
            continue
        if name.endswith("/"):
            walk(rel + name, out)
        else:
            print(f"{size}\t{date}\t{rel}{name}", file=out, flush=True)


if __name__ == "__main__":
    with open(sys.argv[1], "w") as fh:
        for start in sys.argv[2:]:
            walk(start, fh)
