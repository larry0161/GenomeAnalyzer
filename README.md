# GenomeAnalyzer 2
23&amp;Me Genome Analysis

Motivation behind this script was the lack of services providing free genome analysis without having to divulge your private genetic profile. This script allows users to analyze their own genome without having to give up such sensitive information.

**What gets sent where:** only RSIDs (public SNP identifiers, the same list for every 23andMe customer) are sent to the [Ensembl](https://rest.ensembl.org) database. Your actual genotypes never leave your computer; matching them against documented risk alleles happens locally.

## How to use

1. Download your raw data from 23andMe.
2. Download `23&MeGenomeAnalyzer.py`. It only needs Python 3.8+; there's nothing to install.
3. Run it with your file:

   ```bash
   python3 "23&MeGenomeAnalyzer.py" YOUR_23ANDME_RAW_DATA.txt
   ```

A full genome (~600k SNPs) is looked up in batches of 200 and takes a few minutes. Results are cached in `.ensembl_cache.jsonl`, so if a run is interrupted, running it again picks up where it left off, and reruns are instant.

Options:

| Option | Meaning |
|---|---|
| `-o DIR` | write the results to `DIR` (default: current folder) |
| `-w N` | parallel requests to Ensembl (default: 4) |
| `--cache FILE` / `--no-cache` | change or turn off the lookup cache |

### "certificate verify failed" on a Mac

If you installed Python from python.org, run its certificate installer once (adjust the version number):

```bash
open "/Applications/Python 3.13/Install Certificates.command"
```

## Output

Two tab-separated files are produced:

- **AnalyzedGenome.txt**: every RSID looked up, including ones missing from the database or without any associated traits.
- **CleanedAnalysis.txt**: only the RSIDs where your genotype carries a documented risk allele.

Columns: `RSID  GENOTYPE  GENE  CONSEQUENCE  POSSIBLE_TRAITS`

Each trait shows how many copies of the risk allele you carry, e.g. `Brown vs. black hair color (2 copies)`.

## Caveats

- This is for curiosity, not medical advice. A trait association means a study linked the allele to the trait, often with a small effect.
- Risk alleles reported on the opposite DNA strand are flipped to match 23andMe's orientation. A/T and C/G SNPs can't be resolved this way and are matched as reported.
- Internal 23andMe IDs (starting with `i`) and no-calls (`--`) are skipped, as Ensembl has no data for them.

I hope you find the script useful. Have fun!
