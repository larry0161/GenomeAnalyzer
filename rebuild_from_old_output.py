#!/usr/bin/env python3
"""
Build a reduced GenomeReport.html from the ORIGINAL script's output, for when
the raw 23andMe file is no longer available.

The original script wrote "RSID  GENE  POSSIBLE_TRAITS" files without
genotypes, so this report has no highlights, APOE type, ClinVar flags or copy
counts. If you still have the raw data, run 23&MeGenomeAnalyzer.py instead.

Usage:
  python3 rebuild_from_old_output.py CleanedAnalysis.txt

Pass the old "cleaned" file (only SNPs with traits). Its RSIDs are looked up
again on Ensembl to get positions and evidence; only RSIDs are sent.
"""

import argparse
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import genome_report  # noqa: E402

# The main script's name contains "&", so load it by path.
_spec = importlib.util.spec_from_file_location(
    "analyzer", os.path.join(HERE, "23&MeGenomeAnalyzer.py"))
analyzer = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(analyzer)


def read_old_output(path):
    found = []
    with open(path, "r") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3 or not parts[0].startswith("rs"):
                continue  # header, internal IDs, malformed lines
            rsid, _gene, traits = parts[0], parts[1], "\t".join(parts[2:])
            if traits.strip() and traits.strip() != "N/A":
                found.append((rsid, traits))
    return found


def main():
    ap = argparse.ArgumentParser(
        description="Rebuild a (reduced) HTML report from the original "
                    "script's output file.")
    ap.add_argument("old_output",
                    help="the old CleanedAnalysis.txt (or the full file)")
    ap.add_argument("-o", "--out-dir", default=".",
                    help="where to write GenomeReport.html (default: here)")
    ap.add_argument("-w", "--workers", type=int, default=4,
                    help="parallel requests to Ensembl (default: 4)")
    ap.add_argument("--cache", default=".ensembl_cache.jsonl",
                    help="lookup cache file (default: .ensembl_cache.jsonl)")
    ap.add_argument("--share", action="store_true",
                    help="also write GenomeReport-shareable.html")
    args = ap.parse_args()

    found = read_old_output(args.old_output)
    print(f"Read {len(found):,} SNPs with traits from {args.old_output}",
          file=sys.stderr)

    cache = analyzer.load_cache(args.cache)
    # Older cache entries don't have chromosome positions; fetch those again.
    for rsid, _ in found:
        if cache.get(rsid) and "chrom" not in cache[rsid]:
            del cache[rsid]
    analyzer.lookup_all([r for r, _ in found], cache,
                        analyzer.CacheWriter(args.cache), args.workers)

    os.makedirs(args.out_dir, exist_ok=True)
    out = os.path.join(args.out_dir, "GenomeReport.html")
    share = os.path.join(args.out_dir, "GenomeReport-shareable.html") if args.share else None
    n = genome_report.write_reduced_report(found, cache, out, share)
    print(f"Done: {n:,} trait associations.\n  {out}  <- open this in your browser",
          file=sys.stderr)
    if share:
        print(f"  {share}  <- the version to share", file=sys.stderr)


if __name__ == "__main__":
    main()
