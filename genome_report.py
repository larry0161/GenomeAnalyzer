"""
Builds GenomeReport.html: a single, self-contained, offline HTML report.

Turns the raw lookup results into something readable:
  * Highlights - a short, hand-picked list of well-studied SNPs with
    plain-English explanations.
  * Clinical flags - variants ClinVar lists as (likely) pathogenic where you
    carry a non-reference allele. Hidden behind a click.
  * Trait explorer - every matched association, grouped into categories and
    ranked by strength of evidence.

All data is embedded in the HTML file; nothing is uploaded anywhere.
"""

import datetime
import json
import os
import re

TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "report_template.html")

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

# --------------------------------------------------------------------------
# Highlights: well-established SNPs, explained per genotype.
# Genotypes are on the forward (+) strand of GRCh37, as 23andMe reports them,
# and are written with letters sorted alphabetically.
# --------------------------------------------------------------------------

HIGHLIGHTS = [
    {
        "id": "lactose", "title": "Lactose tolerance", "icon": "🥛",
        "category": "Diet & metabolism", "gene": "LCT / MCM6",
        "rsid": "rs4988235",
        "calls": {
            "AA": "Likely lactase persistent: you probably digest milk easily as an adult.",
            "AG": "Likely lactase persistent: one copy of the persistence allele is usually enough.",
            "GG": "Likely lactase non-persistent: lactose intolerance in adulthood is more likely.",
        },
        "note": "This SNP predicts lactase persistence best in people of "
                "European ancestry; other populations have different variants.",
    },
    {
        "id": "eyes", "title": "Eye color", "icon": "👁️",
        "category": "Physical traits", "gene": "HERC2 / OCA2",
        "rsid": "rs12913832",
        "calls": {
            "GG": "Most often associated with blue eyes.",
            "AG": "Usually brown or hazel eyes; sometimes green.",
            "AA": "Most often associated with brown eyes.",
        },
        "note": "The strongest single predictor of blue vs. brown eyes, but "
                "several other genes also contribute.",
    },
    {
        "id": "caffeine", "title": "Caffeine metabolism", "icon": "☕",
        "category": "Diet & metabolism", "gene": "CYP1A2",
        "rsid": "rs762551",
        "calls": {
            "AA": "Likely a fast caffeine metabolizer.",
            "AC": "Likely a slower caffeine metabolizer.",
            "CC": "Likely a slow caffeine metabolizer.",
        },
        "note": "Smoking and some medications also change how fast CYP1A2 "
                "clears caffeine.",
    },
    {
        "id": "alcohol", "title": "Alcohol flush", "icon": "🍷",
        "category": "Diet & metabolism", "gene": "ALDH2",
        "rsid": "rs671",
        "calls": {
            "GG": "Typical ALDH2 activity: no alcohol flush from this variant.",
            "AG": "One copy of ALDH2*2: facial flushing after alcohol is likely. "
                  "Drinking with this variant is linked to higher esophageal cancer risk.",
            "AA": "Two copies of ALDH2*2: strong flushing and very low alcohol tolerance.",
        },
        "note": "ALDH2*2 is common in East Asian populations and rare elsewhere.",
    },
    {
        "id": "muscle", "title": "Muscle fiber type", "icon": "🏃",
        "category": "Physical traits", "gene": "ACTN3",
        "rsid": "rs1815739",
        "calls": {
            "CC": "Two working copies of ACTN3 (RR), common among sprint and power athletes.",
            "CT": "One working copy of ACTN3 (RX), the most common combination.",
            "TT": "No working alpha-actinin-3 (XX). Relatively more common among "
                  "endurance athletes; harmless otherwise.",
        },
        "note": "A real but small effect; training matters far more.",
    },
    {
        "id": "earwax", "title": "Earwax type", "icon": "👂",
        "category": "Physical traits", "gene": "ABCC11",
        "rsid": "rs17822931",
        "calls": {
            "CC": "Wet earwax (the most common type worldwide).",
            "CT": "Wet earwax.",
            "TT": "Dry earwax, usually with less underarm odor.",
        },
        "note": "Dry earwax is common in East Asian populations.",
    },
    {
        "id": "redhair", "title": "Red hair (MC1R R151C)", "icon": "🧑‍🦰",
        "category": "Physical traits", "gene": "MC1R",
        "rsid": "rs1805007",
        "calls": {
            "CC": "No R151C variant.",
            "CT": "One copy of R151C: more likely to have freckles; red hair is "
                  "possible if you carry other MC1R variants.",
            "TT": "Two copies of R151C: strongly associated with red hair and fair, "
                  "sun-sensitive skin.",
        },
        "note": "MC1R has several red-hair variants; this is only one of them.",
    },
    {
        "id": "fto", "title": "Weight tendency (FTO)", "icon": "⚖️",
        "category": "Diet & metabolism", "gene": "FTO",
        "rsid": "rs9939609",
        "calls": {
            "TT": "No copies of the higher-weight allele.",
            "AT": "One copy of the higher-weight allele: about 1.2 kg heavier on average.",
            "AA": "Two copies of the higher-weight allele: about 3 kg heavier on average.",
        },
        "note": "These are population averages; diet and activity matter far "
                "more than this variant.",
    },
    {
        "id": "comt", "title": "COMT Val158Met", "icon": "🧠",
        "category": "Brain & behavior", "gene": "COMT",
        "rsid": "rs4680",
        "calls": {
            "GG": "Val/Val: higher COMT activity, so dopamine is cleared faster.",
            "AG": "Val/Met: intermediate COMT activity.",
            "AA": "Met/Met: lower COMT activity, so dopamine is cleared slower.",
        },
        "note": "Popular online, but its effects on mood and thinking are "
                "small and inconsistent between studies.",
    },
    {
        "id": "mthfr", "title": "MTHFR C677T", "icon": "🧬",
        "category": "Diet & metabolism", "gene": "MTHFR",
        "rsid": "rs1801133",
        "calls": {
            "GG": "No copies of 677T: typical MTHFR enzyme activity.",
            "AG": "One copy of 677T: mildly reduced enzyme activity (about 65%).",
            "AA": "Two copies of 677T: reduced enzyme activity (about 30%), "
                  "which can raise homocysteine if folate intake is low.",
        },
        "note": "Very common and widely discussed online, but medical guidelines "
                "don't recommend testing for it or acting on it.",
    },
]

APOE = {
    "id": "apoe", "title": "APOE type", "icon": "🧠",
    "category": "Sensitive", "gene": "APOE",
    "rsids": ["rs429358", "rs7412"],
}
# (rs429358, rs7412) forward-strand allele -> APOE allele
APOE_ALLELE = {("T", "T"): "ε2", ("T", "C"): "ε3", ("C", "C"): "ε4", ("C", "T"): "ε1"}
APOE_TEXT = {
    "ε2/ε2": "Lower than average Alzheimer's risk. ε2/ε2 is linked to a "
             "cholesterol disorder (type III hyperlipoproteinemia) in a minority of carriers.",
    "ε2/ε3": "Somewhat lower than average Alzheimer's risk.",
    "ε3/ε3": "The most common type: average Alzheimer's risk.",
    "ε2/ε4": "Roughly average to slightly higher Alzheimer's risk.",
    "ε3/ε4": "One copy of ε4: about 2–3× the average risk of late-onset "
             "Alzheimer's. Many ε4 carriers never develop it.",
    "ε4/ε4": "Two copies of ε4: substantially higher risk of late-onset "
             "Alzheimer's (roughly 8–12× average). Many still never develop it; "
             "a genetic counselor can help put this in context.",
}


def norm_genotype(g):
    return "".join(sorted(g.upper()))


def build_highlights(genotypes):
    out = []
    for h in HIGHLIGHTS:
        g = genotypes.get(h["rsid"])
        call = h["calls"].get(norm_genotype(g)) if g else None
        out.append({
            "id": h["id"], "title": h["title"], "icon": h["icon"],
            "category": h["category"], "gene": h["gene"], "rsids": [h["rsid"]],
            "genotype": g or "not tested",
            "call": call or ("Not on your chip." if not g else
                             "Uncommon genotype; no standard interpretation."),
            "note": h["note"], "found": bool(call),
        })
    return out


def build_apoe(genotypes):
    a, b = (genotypes.get(r) for r in APOE["rsids"])
    item = dict(APOE, genotype=f"{a or '--'} / {b or '--'}", found=False,
                note="Read from rs429358 + rs7412. The two SNPs can't be phased "
                     "from chip data, so ε1/ε3 and ε2/ε4 can't be told apart; "
                     "ε1 is very rare, so ε2/ε4 is assumed.")
    if not (a and b and len(a) == 2 and len(b) == 2):
        item["call"] = "Not determinable from your file."
        return item
    a, b = sorted(a), sorted(b)
    # Pair alleles: with one heterozygous SNP the pairing is unambiguous.
    hap1 = APOE_ALLELE.get((a[0], b[0])) or APOE_ALLELE.get((a[0], b[1]))
    hap2 = APOE_ALLELE.get((a[1], b[1])) or APOE_ALLELE.get((a[1], b[0]))
    if a[0] != a[1] and b[0] != b[1]:   # double heterozygote: ε2/ε4 (or ε1/ε3)
        hap1, hap2 = "ε2", "ε4"
    if not (hap1 and hap2):
        item["call"] = "Unusual genotype; can't determine APOE type."
        return item
    pair = "/".join(sorted([hap1, hap2]))
    item["apoe"] = pair
    item["call"] = f"{pair}: {APOE_TEXT.get(pair, '')}"
    item["found"] = True
    return item


# --------------------------------------------------------------------------
# Categories: first match wins, so specific groups come before broad ones.
# --------------------------------------------------------------------------

CATEGORIES = [
    ("Cancer", ["cancer", "carcinoma", "tumor", "tumour", "melanoma", "lymphoma",
                "leukemia", "leukaemia", "glioma", "neoplasm", "sarcoma", "myeloma",
                "neuroblastoma"]),
    ("Medication response", ["response to", " response", "medication", "drug",
                             "warfarin", "statin", "tramadol", "analgesia",
                             "toxicity", "clopidogrel", "opioid", "metabolizer"]),
    ("Blood & iron", ["anemia", "anaemia", "thalass", "hemochromatosis",
                      "haemochromatosis", "hb ss", "sickle", "porphyria", "hbb",
                      "hfe", "hemophilia", "factor v", "coagulation", "bleeding"]),
    ("Immune & inflammatory", ["asthma", "allerg", "crohn", "colitis",
                               "inflammatory bowel", "lupus", "rheumatoid",
                               "psoria", "celiac", "coeliac", "multiple sclerosis",
                               "eczema", "dermatitis", "immun", "vitiligo",
                               "ankylosing", "type 1 diabetes", "hay fever", "igg",
                               "iga ", "graves", "kawasaki", "alopecia areata",
                               "systemic sclerosis", "mouth ulcer", "infection",
                               "leprosy", "periodontitis"]),
    ("Heart & blood vessels", ["heart", "cardi", "coronary", "blood pressure",
                               "hypertension", "atrial", "stroke", "cholesterol",
                               "lipid", "ldl", "hdl", "triglycer", "aort",
                               "vascular", "myocard", "arter", "thrombo",
                               "venous", "lipoprotein", "qt interval",
                               "pulse pressure", "angina", "aneurysm", "pr interval",
                               "fibrinogen", "qrs", "long qt"]),
    ("Diet & metabolism", ["diabet", "glucose", "insulin", "body mass", "bmi",
                           "obes", "weight", "waist", "adipos", "fat ", "thyroid",
                           "metabol", "urate", "uric", "gout", "hba1c", "lactase",
                           "lactose", "vitamin", "homocysteine", "folate", "iron",
                           "liking", "intake", "consumption", "eat ", "sugar",
                           "drinks", "tea ", "fatty acid", "food", "diet",
                           "visceral"]),
    ("Brain & behavior", ["alzheimer", "dementia", "parkinson", "schizophren",
                          "bipolar", "depress", "autism", "adhd", "attention deficit",
                          "migraine", "epilep", "cognit", "intellig", "educational",
                          "anxiety", "neuro", "sleep", "insomnia", "chronotype",
                          "smok", "alcohol", "caffeine", "coffee", "nicotine",
                          "risk-taking", "risk taking", "personality", "mood",
                          "brain", "cortical", "cortex", "hippocamp", "amygdala",
                          "memory", "cerebr", "white matter", "amyloid", "plaque",
                          "lewy", "idp ", "behaviour", "behavior", "risk tolerance",
                          "mental health", "physical activity", "math", "education",
                          "income", "well-being", "worry", "nervous", "affect",
                          "adventurous", "morning", "satisfaction", "self-harm",
                          "trauma", "processing speed", "sexual partners",
                          "nucleus volume", "political", "preferences",
                          "amyotrophic", "ataxia", "loneliness", "neurotic"]),
    ("Physical traits", ["height", "hair", "eye colo", "skin", "pigment", "freckl",
                         "tanning", "sunburn", "bald", "face", "facial", "earwax",
                         "taste", "nose", "chin", "dental", "teeth", "voice",
                         "handedness", "muscle", "grip", "body size",
                         "hip circumference", "appearance", "odor", "odour",
                         "albinism", "lean mass", "breast size", "birth length",
                         "birth weight", "head circumference", "infant length",
                         "mosquito", "motion sickness", "snoring"]),
    ("Bones & joints", ["bmd", "bone", "osteopor", "spine", "scoliosis",
                        "osteoarthritis", "arthroplasty", "fracture", "dupuytren",
                        "joint", "carpal tunnel", "back pain"]),
    ("Kidney & liver", ["kidney", "renal", "glomerular", "liver", "hepat",
                        "bilirubin", "creatinine", "gallstone", "cirrhosis",
                        "cholangitis", "biliary", "nephropathy"]),
    ("Lungs & breathing", ["lung", "pulmonary", "copd", "fev1", "fvc", "bronch",
                           "covid", "respiratory"]),
    ("Hormones & reproduction", ["menarche", "menopause", "puberty", "testosterone",
                                 "estrogen", "oestrogen", "fertility", "endometriosis",
                                 "polycystic", "pregnan", "sex hormone", "uterine"]),
    ("Longevity & aging", ["longevity", "lifespan", "mortality", "aging", "ageing"]),
    ("Eyes & ears", ["glaucoma", "macular", "myopia", "refractive", "cataract",
                     "retin", "hearing", "tinnitus", "intraocular", "hyperopia",
                     "spherical equivalent", "drusen", "cornea", "optic",
                     "astigmatism", "axial length", "iris", "usher"]),
    ("Lab values & biomarkers", ["level", "count", "concentration", "measurement",
                                 "protein", "hemoglobin", "haemoglobin", "platelet",
                                 "white blood", "red blood", "cell", "plasma",
                                 "serum", "ratio", "abundance", "metabolite",
                                 "hematocrit", "haematocrit", "hemat", "corpuscular",
                                 "reticulocyte", "transferase", "transpeptidase",
                                 "methylation", "quantitative trait", "telomere",
                                 "eosinophil", "neutrophil", "lymphocyte",
                                 "monocyte", "glycosylation"]),
    ("Rare inherited conditions", ["syndrome", "dystrophy", "deficiency",
                                   "autosomal", "congenital", "recessive",
                                   "dominant", "hereditary", "familial",
                                   "myopathy", "dysplasia", "inherited"]),
]
OTHER = "Other"
CATEGORY_NAMES = [c for c, _ in CATEGORIES] + [OTHER]


def categorize(trait):
    t = trait.lower()
    found = next((name for name, words in CATEGORIES if any(w in t for w in words)), OTHER)
    # "Serum cancer antigen 19.9 levels", "p53-inducible protein levels":
    # a measurement that mentions a disease is a lab value.
    if ("level" in t or "antigen" in t) and found in (
            "Cancer", "Immune & inflammatory", "Rare inherited conditions", OTHER):
        return "Lab values & biomarkers"
    return found


JUNK_TRAITS = ("not specified", "not provided", "see cases",
               "inborn genetic diseases", "abnormality of the")


def is_junk(trait):
    t = trait.lower()
    return any(j in t for j in JUNK_TRAITS)


def pretty_trait(t):
    return t.capitalize() if t.isupper() else t


# --------------------------------------------------------------------------
# Matching and evidence
# --------------------------------------------------------------------------

def orient(allele, variant_alleles):
    if allele in variant_alleles or not variant_alleles:
        return allele
    flipped = COMPLEMENT.get(allele)
    return flipped if flipped and flipped in variant_alleles else allele


def parse_p(p):
    try:
        return float(p)
    except (TypeError, ValueError):
        return None


def evidence_tier(n_studies, best_p, clinvar=False):
    """2 = strong, 1 = moderate, 0 = limited.

    A ClinVar listing counts as one source, not as strong evidence: ClinVar
    attaches conditions to variants it rates benign or uncertain too.
    Pathogenic ClinVar variants are handled by clinical_flag() instead.
    """
    if n_studies >= 3 or (best_p is not None and best_p <= 1e-20):
        return 2
    if n_studies >= 2 or (best_p is not None and best_p <= 5e-8):
        return 1
    return 0


# --------------------------------------------------------------------------
# Effect direction and size
#
# The GWAS Catalog reports a beta for measured traits ("0.3 mmHg increase"),
# per copy of the risk allele. Disease traits usually come without an effect
# size in Ensembl, so for those only the direction ("more likely") is known.
# --------------------------------------------------------------------------

# Rough population standard deviations, to turn a beta in physical units into
# "how big is this compared with normal variation between people".
UNIT_SD = {"kg/m2": 4.5, "kg/m²": 4.5, "cm": 7.0, "mmhg": 15.0, "kg": 15.0,
           "years": 5.0, "year": 5.0, "bpm": 11.0, "beats per minute": 11.0}
SD_UNITS = {"unit", "units", "sd", "s.d.", "sd units", "standard deviation",
            "standard deviations", "unit sd"}
SIZE_CUTS = (0.05, 0.15, 0.4)   # in SDs: tiny < 0.05 <= small < 0.15 <= moderate < 0.4 <= large

_BETA = re.compile(r"^\s*([0-9.]+(?:[eE][-+]?[0-9]+)?)\s*(.*?)\s*(increase|decrease)\s*$", re.I)


MEASURED = re.compile(
    r"level|height|index|pressure|count|volume|density|rate\b|size|thickness|length|"
    r"circumference|concentration|ratio|measurement|age at|bmi|mass|weight|width|"
    r"percentage|duration|score|intake|consumption|interval|distribution|abundance|"
    r"cholesterol|triglyceride|glucose|lipid|hba1c|insulin\b|bilirubin|urate|"
    r"creatinine|vitamin|traits?$", re.I)


def is_measured(trait):
    """Measured traits (height, levels...) vs. conditions (diabetes...).

    The report page uses this flag too, so wording ("higher" vs "more
    likely to have") always matches how the direction was worked out.
    """
    return bool(MEASURED.search(trait)) or categorize(trait) == "Lab values & biomarkers"


def parse_beta(text):
    """'0.0273 kg/m2 decrease' -> (0.0273, 'kg/m2', -1), or None."""
    m = _BETA.match(text or "")
    if not m:
        return None
    try:
        value = float(m.group(1))
    except ValueError:
        return None
    return value, m.group(2).strip(), 1 if m.group(3).lower() == "increase" else -1


def in_sds(value, unit):
    u = unit.lower()
    if u in SD_UNITS:
        return value
    if u in UNIT_SD:
        return value / UNIT_SD[u]
    return None  # z-scores, percentages, unknown units: size can't be judged


def fix_units(trait, betas):
    """Blood/pulse pressure studies often report mmHg labelled as plain 'unit'."""
    if "pressure" in trait.lower():  # blood / pulse pressure
        return [(v, "mmHg" if u.lower() in SD_UNITS else u, d) for v, u, d in betas]
    return betas


def effect_summary(betas, implied=()):
    """Return (direction, size, detail, dissent) for one trait.

    betas: (value, unit, ±1) per study that reported an effect.
    implied: ±1 per disease study without an effect size (the GWAS Catalog
    names the risk-raising allele, so its direction is implied).
    direction: 1 higher, -1 lower, 0 not reported, 2 studies disagree.
    size: 0 tiny, 1 small, 2 moderate, 3 large, -1 unknown.
    dissent: how many studies point the other way (when not "disagree").
    """
    dirs = [b[2] for b in betas] + list(implied)
    if not dirs:
        return 0, -1, "", 0
    n_up = sum(d > 0 for d in dirs)
    n_down = len(dirs) - n_up
    if n_up and n_down and min(n_up, n_down) / len(dirs) > 0.25:
        return 2, -1, "", 0
    direction = 1 if n_up >= n_down else -1
    dissent = n_down if direction > 0 else n_up
    main = [b for b in betas if b[2] == direction]
    # Prefer real-world units (mmHg, cm...): "unit" is sometimes a mislabelled
    # raw value, and a single SNP shifting a trait by > 1 SD essentially never
    # happens, so treat such "unit" values as unknown.
    real = [v / UNIT_SD[u.lower()] for v, u, _ in main if u.lower() in UNIT_SD]
    sds = sorted(real or [x for x in (in_sds(v, u) for v, u, _ in main)
                          if x is not None and x <= 1.0])
    size = -1
    if sds:
        mid = sds[len(sds) // 2]
        size = sum(mid >= c for c in SIZE_CUTS)
    # Show the actual number only for real-world units people recognise.
    detail = ""
    physical = sorted((v, u) for v, u, _ in main if u.lower() in UNIT_SD)
    if physical:
        v, u = physical[len(physical) // 2]
        u = "kg/m²" if u.lower() == "kg/m2" else u
        detail = f"{'+' if direction > 0 else '−'}{v:.2g} {u} per copy"
    return direction, size, detail, dissent


def carrier_fraction(risk_fwd, data):
    """Share of people with at least one copy of the risk allele (or None)."""
    maf, minor = data.get("maf"), data.get("minor")
    if maf is None or not minor:
        return None
    if risk_fwd == minor:
        f = maf
    elif risk_fwd in (data.get("alleles") or []):
        f = 1 - maf   # assumes two alleles; close enough for common SNPs
    else:
        return None
    return round(1 - (1 - f) ** 2, 3)


# --------------------------------------------------------------------------
# Collecting matches
# --------------------------------------------------------------------------

def _new_match(trait):
    return {"trait": pretty_trait(trait), "copies": None, "studies": set(),
            "best_p": None, "clinvar": False, "genes": set(), "entries": [],
            "betas": [], "risk": None}


def _add(m, p, risk_fwd):
    m["studies"].add(p.get("study") or f"{p.get('source')}:{len(m['studies'])}")
    m["clinvar"] |= p.get("source") == "ClinVar"
    m["entries"].append((risk_fwd, parse_beta(p.get("beta"))))
    pv = parse_p(p.get("pvalue"))
    if pv is not None and (m["best_p"] is None or pv < m["best_p"]):
        m["best_p"] = pv
    for g in (p.get("genes") or "").split(","):
        g = g.strip()
        if g and g.lower() not in ("intergenic", "na", "n/a"):
            m["genes"].add(g)


def usable_risk(p, alleles):
    """The risk allele on the forward strand, or None if it can't be used."""
    if is_junk(p["trait"]):
        return None
    risk = (p.get("risk_allele") or "").upper()
    if len(risk) != 1 or risk not in "ACGT":
        return None
    return orient(risk, alleles)


def _finish(m, carried=None):
    """Pick one allele per trait and express every study's effect for it.

    Studies sometimes report the same SNP from opposite alleles ("A raises
    height" vs "G lowers height"). Prefer an allele the person carries (so
    protective alleles show up too), else the one most studies name, and
    flip the direction of effects reported for the other allele.
    """
    votes = {}
    for risk, _ in m["entries"]:
        votes[risk] = votes.get(risk, 0) + 1
    pool = [a for a in votes if carried and a in carried] or list(votes)
    m["risk"] = max(pool, key=lambda a: votes[a])
    same = lambda risk: 1 if risk == m["risk"] else -1
    m["betas"] = [(v, u, d * same(risk))
                  for risk, b in m["entries"] if b for v, u, d in [b]]
    # Disease studies without an effect size: the named allele raises risk.
    m["implied"] = [] if is_measured(m["trait"]) else \
        [same(risk) for risk, b in m["entries"] if not b]
    return m


def collect(data, keep, carried=None):
    """Group usable phenotype entries by trait; keep(p) filters entries."""
    alleles = set(data.get("alleles") or [])
    by_trait = {}
    for p in data.get("phenotypes") or []:
        risk = usable_risk(p, alleles)
        if risk and keep(p):
            _add(by_trait.setdefault(p["trait"].lower(), _new_match(p["trait"])), p, risk)
    return [_finish(m, carried) for m in by_trait.values()]


def trait_matches(genotype, data):
    """One dict per trait where the genotype carries the trait's risk allele."""
    out = []
    for m in collect(data, lambda p: True, carried=set(genotype)):
        m["copies"] = genotype.count(m["risk"])
        if m["copies"]:
            out.append(m)
    return out


def match_row(rsid, chrom, pos, genotype, data, m, cat_index):
    n = len(m["studies"])
    direction, size, detail, dissent = effect_summary(
        fix_units(m["trait"], m["betas"]), m["implied"])
    return [
        rsid, chrom, pos, genotype,
        ", ".join(sorted(m["genes"])), data.get("consequence") or "",
        m["trait"], m["copies"] or None, cat_index[categorize(m["trait"])],
        evidence_tier(n, m["best_p"], m["clinvar"]), n, m["best_p"],
        direction, size, detail, carrier_fraction(m["risk"], data), dissent,
        int(is_measured(m["trait"])),
    ]


PATHOGENIC = {"pathogenic", "likely pathogenic"}
# Many common SNPs carry a "pathogenic" label from some ClinVar submitter.
# Genuinely pathogenic variants are rare, so ignore anything common.
MAX_CLINICAL_MAF = 0.05
# Explained (with context) in the highlights / APOE sections instead.
NOT_FLAGGED = {h["rsid"] for h in HIGHLIGHTS} | set(APOE["rsids"])


def clinical_flag(genotype, data):
    """ClinVar-pathogenic variant where you carry a non-reference allele."""
    sig = set(data.get("clinical_significance") or [])
    if not sig & PATHOGENIC or not data.get("ref"):
        return None
    maf = data.get("maf")
    if maf is not None and maf >= MAX_CLINICAL_MAF:
        return None
    alleles = set(data.get("alleles") or [])
    ref = data["ref"]
    if any(b not in "ACGT" for b in genotype) or len(ref) != 1:
        return None  # indels (I/D calls) can't be compared reliably
    called = [orient(b, alleles) for b in genotype]
    alt_copies = sum(1 for b in called if b != ref and b in alleles)
    if not alt_copies:
        return None
    traits = sorted({pretty_trait(p["trait"]) for p in data.get("phenotypes") or []
                     if p.get("source") == "ClinVar" and not is_junk(p["trait"])})
    return {"copies": alt_copies, "significance": sorted(sig), "traits": traits}


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------

def write_report(rows, cache, out_path, share_path=None):
    """Write the full report, and optionally a shareable copy (see shareable())."""
    genotypes = {r[0]: r[3] for r in rows}
    cat_index = {c: i for i, c in enumerate(CATEGORY_NAMES)}
    matches, clinical = [], []
    found = matched_snps = 0
    for rsid, chrom, pos, genotype in rows:
        data = cache.get(rsid)
        if not data:
            continue
        found += 1
        any_match = False
        for m in trait_matches(genotype, data):
            any_match = True
            matches.append(match_row(rsid, chrom, int(pos) if pos.isdigit() else 0,
                                     genotype, data, m, cat_index))
        matched_snps += any_match
        flag = None if rsid in NOT_FLAGGED else clinical_flag(genotype, data)
        if flag:
            # ClinVar names the gene the variant affects; GWAS entries often
            # list every gene nearby, so use ClinVar's only.
            genes = sorted({g.strip() for p in data.get("phenotypes") or []
                            if p.get("source") == "ClinVar"
                            for g in (p.get("genes") or "").split(",")
                            if g.strip() and g.strip().lower() != "intergenic"})[:5]
            clinical.append(dict(flag, rsid=rsid, chrom=chrom, pos=pos,
                                 genotype=genotype, genes=", ".join(genes),
                                 consequence=data.get("consequence") or ""))

    report = {
        # No input filename: 23andMe names exports after the customer.
        "meta": {
            "generated": datetime.date.today().isoformat(),
            "snps": len(rows), "found": found, "matched_snps": matched_snps,
        },
        "categories": CATEGORY_NAMES,
        "highlights": build_highlights(genotypes),
        "apoe": build_apoe(genotypes),
        "clinical": clinical,
        # rsid, chrom, pos, genotype, genes, consequence, trait, copies,
        # category index, tier, n studies, best p, direction, size,
        # effect detail, carrier fraction, studies disagreeing, measured (1/0)
        "matches": matches,
    }
    render(report, out_path)
    if share_path:
        render(shareable(report), share_path)
    return len(matches), len(clinical)


def shareable(report):
    """A copy without the most sensitive parts, for sending to someone.

    Removes: exact genotypes and copy counts, the APOE type, ClinVar
    flags, and genotype letters on the highlight cards. Still shows which
    trait-linked alleles the person carries (that's what the report is
    about), and the highlight explanations.
    """
    share = json.loads(json.dumps(report))   # deep copy
    for m in share["matches"]:
        m[3] = None   # genotype
        m[7] = None   # copies
    for h in share["highlights"]:
        h["genotype"] = None
    share["apoe"] = None
    share["clinical"] = None
    share["meta"]["shareable"] = True
    return share


def render(report, out_path):
    with open(TEMPLATE, "r", encoding="utf-8") as f:
        template = f.read()
    # Escape "</" so trait text can never close the <script> tag early.
    payload = json.dumps(report, separators=(",", ":")).replace("</", "<\\/")
    page = template.replace("/*__REPORT_DATA__*/null", payload)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(page)


def write_reduced_report(found, cache, out_path, share_path=None):
    """Report from the original script's output, which has no genotypes.

    `found` is a list of (rsid, old_traits_text). A trait counts as matched
    if its Ensembl name appears in the text the old script wrote. Without
    genotypes there are no highlights, APOE type, ClinVar flags or copy
    counts.
    """
    cat_index = {c: i for i, c in enumerate(CATEGORY_NAMES)}
    matches = []
    matched_snps = 0
    for rsid, old_text in found:
        data = cache.get(rsid)
        if not data:
            continue
        # Same rule as the full report: entries that don't say which allele
        # carries the risk can't be matched (collect() skips them).
        ms = collect(data, lambda p: p["trait"] in old_text)
        matched_snps += bool(ms)
        for m in ms:
            matches.append(match_row(rsid, data.get("chrom") or "", data.get("pos") or 0,
                                     None, data, m, cat_index))
    report = {
        "meta": {
            "generated": datetime.date.today().isoformat(),
            "snps": None, "found": len(found), "matched_snps": matched_snps,
            "reduced": True,
        },
        "categories": CATEGORY_NAMES,
        "highlights": [], "apoe": None, "clinical": None,
        "matches": matches,
    }
    render(report, out_path)
    if share_path:
        render(shareable(report), share_path)
    return len(matches)
