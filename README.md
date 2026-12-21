# GenomeAnalyzer

Analyze your own 23andMe raw data on your own computer.

> **For education and curiosity only. Not medical advice, and not a diagnostic tool.** See the [Disclaimer](#disclaimer) before using it.

Motivation behind this script was the lack of services providing free genome analysis without having to divulge your private genetic profile. This script allows users to analyze their own genome without having to give up such sensitive information.

**What gets sent where:** only RSIDs (public SNP identifiers, the same list for every 23andMe customer) are sent to the [Ensembl](https://rest.ensembl.org) database. Your actual genotypes never leave your computer; matching them against documented risk alleles happens locally.

## How to use

1. Download your raw data from 23andMe.
2. Download this repository (green **Code** button → **Download ZIP**, or `git clone`). The three files `23&MeGenomeAnalyzer.py`, `genome_report.py` and `report_template.html` need to stay together. It only needs Python 3.8+; there's nothing to install.
3. Run it with your file:

   ```bash
   python3 "23&MeGenomeAnalyzer.py" YOUR_23ANDME_RAW_DATA.txt
   ```

A full genome (~600k SNPs) is looked up in batches of 200 and takes roughly 20–30 minutes, depending on how busy Ensembl is. Results are cached in `.ensembl_cache.jsonl`, so if a run is interrupted, running it again picks up where it left off, and reruns are instant.

Options:

| Option | Meaning |
|---|---|
| `-o DIR` | write the results to `DIR` (default: current folder) |
| `-w N` | parallel requests to Ensembl (default: 12) |
| `--cache FILE` / `--no-cache` | change or turn off the lookup cache |
| `--no-report` | skip the HTML report |
| `--share` | also write `GenomeReport-shareable.html` (see *Sharing* below) |

### "certificate verify failed" on a Mac

If you installed Python from python.org, run its certificate installer once (adjust the version number):

```bash
open "/Applications/Python 3.13/Install Certificates.command"
```

## Output

### GenomeReport.html

Open this in your browser. It's a single file that works offline, and it holds:

- **Highlights**: well-studied variants with plain-English explanations, such as lactose tolerance, eye color, caffeine metabolism and alcohol flush.
- **Topics**: what your matches are about (heart, metabolism, brain…), split by how well established each link is. Click a topic to explore it.
- **Chromosome map**: where your strong and moderate matches sit in your genome.
- **Trait explorer**: every association you match, explained in plain language, searchable and sortable (most established, biggest effect, least common), with links to dbSNP.
- **Sensitive health results**: APOE type and rare ClinVar pathogenic variants. These stay hidden until you click.

To get a PDF, use the report's **Save as PDF / Print** button.

Each row in the trait explorer explains in plain language:
- **Effect**: which way the allele pushes the trait and how much (Tiny / Small / Moderate / Large compared with normal variation between people, with real units like "+0.27 cm per copy" where available). Disease studies usually don't include effect sizes in this database, so those show the direction only.
- **How common**: the share of people carrying the allele (1000 Genomes worldwide sample).
- **How well established**: *Well established* means 3+ studies or p ≤ 10⁻²⁰; *Likely* means 2 studies or p ≤ 5×10⁻⁸; *Preliminary* is everything else. This is about confidence that the link exists, not about how much it matters.

### Text files

Two tab-separated files are also produced:

- **AnalyzedGenome.txt**: every RSID looked up, including ones missing from the database or without any associated traits.
- **CleanedAnalysis.txt**: only the RSIDs where your genotype carries a documented risk allele.

Columns: `RSID  GENOTYPE  GENE  CONSEQUENCE  POSSIBLE_TRAITS`

Each trait shows how many copies of the risk allele you carry, e.g. `Brown vs. black hair color (2 copies)`.

## Sharing your report

`GenomeReport.html` contains your genotypes for thousands of SNPs, your APOE type and any ClinVar flags. Treat it like a medical record. Genetic data can't be changed if it leaks, and it says something about your relatives too.

To send results to someone, run with `--share`. It writes `GenomeReport-shareable.html`, which leaves out:

- exact genotypes and copy counts
- APOE type and ClinVar flags (the whole sensitive section)

It still shows which trait-linked alleles you carry, plus the highlight explanations. That's less, but it's still personal genetic information, so send it only to people you trust. Neither report includes your input file's name (23andMe names exports after the account holder).

## Caveats

- This is for curiosity, not medical advice. A trait association means a study linked the allele to the trait, often with a small effect.
- Risk alleles reported on the opposite DNA strand are flipped to match 23andMe's orientation. A/T and C/G SNPs can't be resolved this way and are matched as reported.
- Chip tests are unreliable for *very rare* variants: studies have found that most such calls are false positives. Confirm any clinical finding with a clinical-grade test before acting on it.
- Topics are assigned automatically from trait names, so some will be off.
- Internal 23andMe IDs (starting with `i`) and no-calls (`--`) are skipped, as Ensembl has no data for them.
- The report and text files contain your genetic data. The included `.gitignore` keeps them out of git; take care if you share them.

## Disclaimer

- **Not medical advice.** GenomeAnalyzer is a hobby project for education and curiosity. It is not a medical device and is not intended to diagnose, treat, prevent or assess the risk of any disease. Don't make health, lifestyle, family-planning or treatment decisions based on it. Talk to a doctor or a certified genetic counselor, and confirm any finding with a clinical-grade test.
- **Results may be wrong.** The tool relies on third-party databases (Ensembl, the GWAS Catalog, ClinVar, 1000 Genomes) that contain errors and change over time, and on automated interpretation that simplifies complex research. Consumer genotyping chips also miscall some variants, especially rare ones.
- **No warranty.** The software is provided "as is", without warranty of any kind. The author is not liable for any decisions made or consequences arising from its use or from the results it produces.
- **Your data is your responsibility.** The tool runs locally and never uploads your genotypes; only SNP IDs are sent to Ensembl to look up public information. The files it creates contain sensitive genetic information, so store and share them carefully.
- **Not affiliated with 23andMe.** This project is independent and is not endorsed by or affiliated with 23andMe, Inc. "23andMe" is a trademark of its owner and is used here only to describe the file format the tool reads.

## License

[MIT](LICENSE)

I hope you find the script useful. Have fun!
