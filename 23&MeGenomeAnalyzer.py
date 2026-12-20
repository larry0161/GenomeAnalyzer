#!/usr/bin/env python3
"""
23&Me Genome Analyzer

Reads your raw genetic data from 23andMe and cross-references each SNP with
the Ensembl (GRCh37) variation database for documented phenotype associations.

Privacy: only RSIDs (public SNP identifiers, identical for every 23andMe
customer) are sent to Ensembl. Your genotypes never leave your machine; the
matching against risk alleles happens locally.

Outputs:
  GenomeReport.html   - readable, interactive report; open it in a browser
                        (built by genome_report.py + report_template.html)
  AnalyzedGenome.txt  - every RSID looked up, including ones with no traits
  CleanedAnalysis.txt - only RSIDs where your genotype carries a documented
                        risk allele

Usage:
  python3 "23&MeGenomeAnalyzer.py" YOUR_23ANDME_RAW_DATA.txt

Uses only the Python standard library - nothing to install. Keep the three
files (this script, genome_report.py, report_template.html) together.
"""

import argparse
import json
import os
import ssl
import sys
import threading
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

# genome_report.py lives next to this script
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_report  # noqa: E402

ENSEMBL_URL = "https://grch37.rest.ensembl.org/variation/homo_sapiens?phenotypes=1"
MAX_BATCH = 200            # Ensembl's limit for this POST endpoint
MAX_REQUESTS_PER_SEC = 12  # Ensembl allows 15/s; stay a little under
MAX_RETRIES = 6

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------

def read_genome(path):
    """Return a list of (rsid, chromosome, position, genotype) tuples.

    Skips 23andMe header comments, internal IDs (i1234...) that Ensembl
    doesn't know, and no-calls ('--').
    """
    rows = []
    skipped = 0
    with open(path, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 4:
                skipped += 1
                continue
            rsid, chrom, pos, genotype = parts[:4]
            if not rsid.startswith("rs") or genotype == "--":
                skipped += 1
                continue
            rows.append((rsid, chrom, pos, genotype.upper()))
    return rows, skipped


# --------------------------------------------------------------------------
# Cache: one JSON object per line, so interrupted runs can resume and
# reruns are instant.
# --------------------------------------------------------------------------

CACHE_VERSION = 3  # bump when summarize() starts keeping new fields


def load_cache(path):
    cache = {}
    if path and os.path.exists(path):
        with open(path, "r") as f:
            for line in f:
                try:
                    entry = json.loads(line)
                    data = entry["data"]
                    # Entries from an older version lack fields the report
                    # needs; leave them out so they're fetched again.
                    # (None = "not in Ensembl", which is still valid.)
                    if data is not None and data.get("v") != CACHE_VERSION:
                        # v2 entries without phenotypes gain nothing from the
                        # new fields, so keep them; that saves re-fetching
                        # the ~95% of SNPs with no known traits.
                        if not (data.get("v") == 2 and not data.get("phenotypes")):
                            continue
                    cache[entry["rsid"]] = data
                except (ValueError, KeyError, AttributeError):
                    continue  # tolerate a partial last line from a crash
    return cache


class CacheWriter:
    def __init__(self, path):
        self.path = path
        self.lock = threading.Lock()

    def append(self, entries):
        if not self.path:
            return
        with self.lock, open(self.path, "a") as f:
            for rsid, data in entries.items():
                f.write(json.dumps({"rsid": rsid, "data": data}) + "\n")


# --------------------------------------------------------------------------
# Ensembl lookups
# --------------------------------------------------------------------------

class RateLimiter:
    """Spaces requests out so all threads together stay under the limit."""

    def __init__(self, per_second):
        self.interval = 1.0 / per_second
        self.lock = threading.Lock()
        self.next_time = 0.0

    def wait(self):
        with self.lock:
            now = time.monotonic()
            wait_for = self.next_time - now
            self.next_time = max(now, self.next_time) + self.interval
        if wait_for > 0:
            time.sleep(wait_for)


def summarize(record):
    """Keep only the fields we need from an Ensembl variation record."""
    alleles = set()
    ref = chrom = pos = None
    for m in record.get("mappings") or []:
        if m.get("assembly_name", "GRCh37") == "GRCh37" and m.get("allele_string"):
            parts = m["allele_string"].split("/")
            if ref is None:  # Ensembl lists the reference allele first
                ref = parts[0]
                chrom, pos = m.get("seq_region_name"), m.get("start")
            alleles.update(parts)
    phenotypes = []
    for p in record.get("phenotypes") or []:
        trait = p.get("trait")
        if trait:
            phenotypes.append({
                "trait": trait,
                "risk_allele": p.get("risk_allele"),
                "genes": p.get("genes"),
                "source": p.get("source"),
                "study": p.get("study"),
                "pvalue": p.get("pvalue"),
                "beta": p.get("beta_coefficient"),
            })
    return {
        "v": CACHE_VERSION,
        "consequence": record.get("most_severe_consequence"),
        "ref": ref,
        "chrom": chrom,
        "pos": pos,
        "clinical_significance": record.get("clinical_significance") or [],
        "maf": record.get("MAF"),
        "minor": record.get("minor_allele"),
        "alleles": sorted(alleles),
        "phenotypes": phenotypes,
    }


def make_ssl_context():
    """Use certifi's certificates if installed, else the system defaults."""
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


SSL_CONTEXT = make_ssl_context()

SSL_HELP = """
Python couldn't verify Ensembl's HTTPS certificate. This usually means
Python was installed from python.org and its certificates were never set up.
Fix it once by running (adjust the version number to yours):

    open "/Applications/Python 3.13/Install Certificates.command"

or install certifi:  python3 -m pip install certifi
"""


class FatalLookupError(Exception):
    """An error that retrying won't fix; stop the whole run."""


def fetch_batch(rsids, limiter):
    """POST up to 200 RSIDs; returns {rsid: summary or None if not found}."""
    body = json.dumps({"ids": rsids}).encode()
    last_error = None
    for attempt in range(MAX_RETRIES):
        limiter.wait()
        req = urllib.request.Request(
            ENSEMBL_URL, data=body, method="POST",
            headers={"Content-Type": "application/json",
                     "Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=120,
                                        context=SSL_CONTEXT) as resp:
                decoded = json.load(resp)
            break
        except urllib.error.HTTPError as e:
            last_error = e
            if e.code == 429 or e.code >= 500:
                retry_after = e.headers.get("Retry-After")
                delay = float(retry_after) if retry_after else 2 ** attempt
                time.sleep(delay)
                continue
            raise
        except urllib.error.URLError as e:
            if isinstance(e.reason, ssl.SSLCertVerificationError):
                raise FatalLookupError(SSL_HELP) from e
            last_error = e
            time.sleep(2 ** attempt)
        except TimeoutError as e:
            last_error = e
            time.sleep(2 ** attempt)
    else:
        raise RuntimeError(
            f"Ensembl request failed after {MAX_RETRIES} tries: {last_error}")

    results = {rsid: None for rsid in rsids}
    wanted = set(rsids)
    for key, record in decoded.items():
        # Ensembl usually keys by the requested ID, but merged RSIDs can come
        # back under their current name with the old one listed as a synonym.
        names = {key, record.get("name")} | set(record.get("synonyms") or [])
        for name in names & wanted:
            results[name] = summarize(record)
    return results


def lookup_all(rsids, cache, cache_writer, workers):
    todo = [r for r in rsids if r not in cache]
    if not todo:
        return
    batches = [todo[i:i + MAX_BATCH] for i in range(0, len(todo), MAX_BATCH)]
    limiter = RateLimiter(MAX_REQUESTS_PER_SEC)
    done = 0
    failed = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(fetch_batch, b, limiter): b for b in batches}
        for fut in as_completed(futures):
            batch = futures[fut]
            try:
                results = fut.result()
            except FatalLookupError as e:
                for f in futures:
                    f.cancel()
                print(file=sys.stderr)
                sys.exit(str(e))
            except Exception as e:  # leave uncached so a rerun retries it
                failed += len(batch)
                print(f"\n  batch failed ({e}); rerun to retry", file=sys.stderr)
            else:
                cache.update(results)
                cache_writer.append(results)
            done += len(batch)
            print(f"\r  looked up {done:,}/{len(todo):,} SNPs", end="",
                  file=sys.stderr, flush=True)
    print(file=sys.stderr)
    if failed:
        print(f"  {failed:,} SNPs could not be fetched; run again to retry "
              "just those.", file=sys.stderr)


# --------------------------------------------------------------------------
# Matching (done locally)
# --------------------------------------------------------------------------

def orient(risk_allele, variant_alleles):
    """Put a reported risk allele on the forward (+) strand, like 23andMe.

    Some sources report risk alleles on the reverse strand. If the allele
    isn't one of the variant's forward-strand alleles but its complement is,
    flip it. A/T and C/G SNPs can't be resolved this way and are left as is.
    """
    if risk_allele in variant_alleles or not variant_alleles:
        return risk_allele
    flipped = COMPLEMENT.get(risk_allele)
    if flipped and flipped in variant_alleles:
        return flipped
    return risk_allele


def analyze(genotype, data):
    """Return (genes, consequence, matched_traits) for one SNP."""
    if not data:
        return "N/A", "N/A", []
    alleles = set(data["alleles"])
    genes = set()
    matched = {}
    for p in data["phenotypes"]:
        for g in (p.get("genes") or "").split(","):
            g = g.strip()
            if g and g.lower() not in ("intergenic", "na", "n/a"):
                genes.add(g)
        risk = (p.get("risk_allele") or "").upper()
        if len(risk) != 1 or risk not in "ACGT":
            continue  # indels or unknown risk alleles can't be matched
        copies = genotype.count(orient(risk, alleles))
        if copies:
            prev = matched.get(p["trait"], 0)
            matched[p["trait"]] = max(prev, copies)
    traits = [f"{t} ({c} {'copy' if c == 1 else 'copies'})"
              for t, c in sorted(matched.items())]
    return (", ".join(sorted(genes)) or "N/A",
            data.get("consequence") or "N/A",
            traits)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

HEADER = "RSID\tGENOTYPE\tGENE\tCONSEQUENCE\tPOSSIBLE_TRAITS\n"


def main():
    ap = argparse.ArgumentParser(
        description="Analyze 23andMe raw data against Ensembl phenotypes.")
    ap.add_argument("genome", help="your 23andMe raw data file")
    ap.add_argument("-o", "--out-dir", default=".",
                    help="where to write the results (default: here)")
    ap.add_argument("-w", "--workers", type=int, default=12,
                    help="parallel requests to Ensembl (default: 12)")
    ap.add_argument("--cache", default=".ensembl_cache.jsonl",
                    help="lookup cache file (default: .ensembl_cache.jsonl)")
    ap.add_argument("--no-report", action="store_true",
                    help="skip the HTML report")
    ap.add_argument("--share", action="store_true",
                    help="also write GenomeReport-shareable.html, without "
                         "genotypes, APOE type or ClinVar flags")
    ap.add_argument("--no-cache", action="store_true",
                    help="don't read or write the lookup cache")
    args = ap.parse_args()

    rows, skipped = read_genome(args.genome)
    print(f"Read {len(rows):,} SNPs ({skipped:,} internal IDs/no-calls skipped)",
          file=sys.stderr)

    cache_path = None if args.no_cache else args.cache
    cache = load_cache(cache_path)
    if cache:
        print(f"  {len(cache):,} SNPs already in cache", file=sys.stderr)
    lookup_all([r[0] for r in rows], cache, CacheWriter(cache_path),
               args.workers)

    os.makedirs(args.out_dir, exist_ok=True)
    full_path = os.path.join(args.out_dir, "AnalyzedGenome.txt")
    clean_path = os.path.join(args.out_dir, "CleanedAnalysis.txt")
    matches = 0
    with open(full_path, "w") as full, open(clean_path, "w") as clean:
        full.write(HEADER)
        clean.write(HEADER)
        for rsid, _chrom, _pos, genotype in rows:
            if rsid not in cache:
                line = f"{rsid}\t{genotype}\tN/A\tN/A\tLOOKUP FAILED\n"
                full.write(line)
                continue
            genes, consequence, traits = analyze(genotype, cache[rsid])
            line = (f"{rsid}\t{genotype}\t{genes}\t{consequence}\t"
                    f"{'; '.join(traits) or 'N/A'}\n")
            full.write(line)
            if traits:
                clean.write(line)
                matches += 1

    print(f"Done: {matches:,} SNPs matched a documented trait.\n"
          f"  {full_path}\n  {clean_path}", file=sys.stderr)

    if not args.no_report:
        report_path = os.path.join(args.out_dir, "GenomeReport.html")
        share_path = (os.path.join(args.out_dir, "GenomeReport-shareable.html")
                      if args.share else None)
        genome_report.write_report(rows, cache, report_path, share_path)
        print(f"  {report_path}  <- open this in your browser",
              file=sys.stderr)
        if share_path:
            print(f"  {share_path}  <- the version to share", file=sys.stderr)


if __name__ == "__main__":
    main()
