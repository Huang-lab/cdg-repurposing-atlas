"""Collect every literature identifier that the CDG atlas or deck shows or will show (atlas tool, run by the owner of the build tree).

usage: python -I collect_literature_ids.py <package root or build tree root> <atlas.json> <out ids csv> [--ledger PATH] [--bibliography PATH]

Why: a PubMed id that is copied into a page must be the right paper.
This script only lists identifiers and says where each one comes from; code/fetch_literature.py resolves them online and checks them.
Run it with python -I (the script does not import its neighbours).

The column `source` of the output starts with one of these names:
  shortlist   validation_package/inputs/shortlist.csv: the columns pmids and nct_ids and every id named in its text columns (45 pairs P01 to P45), and the same ids as the atlas carries them in the short record of a lead (source shortlist:atlas_*)
  validation  validation_package/sources.csv: the sources S01 to S57 of the bench-validation plan
  lit         the blinded literature check: atlas.json leads that carry a lit record (lit.pmid is dirty, for example 'nan' or '38063077.0')
  truth       the sources of the 33-row CDG truth set: the numbered references [@N] of shared/cdg_benchmarks.csv (B01 to B09) and shared/cdg_candidates_ranked.csv (C01 to C16), resolved through the reference ledger of the portable release
  slc35a2     the studies behind the claims that the SLC35A2 slides cite (reviews/slc35a2_review/inputs)
  patch       the PubMed ids of the rows of methods/metabolic_v2/extension/patch.tsv that cite papers (rows MCX_GPRT_* are machine-made from UniProt and are skipped)
  methods     ids named in the text of the Other methods data (data/other_methods.json) and of atlas.json
  benchmarks  the papers (PubMed ids) that inputs/benchmarks/published_benchmarks.csv names as the source of a published benchmark; the rows that cite a source of references.csv are not collected here
  deck        ids named in the text of the deck slides (deck/slides/*.html) and in inputs/*.csv
  notes       PubMed ids named in the hand-written notes on single papers (inputs/sources/literature_cautions.csv); the notes on pairs (pair_notes.csv) may name only papers that the shortlist already has

The columns of the output are id_type (pmid, pmcid, doi, ppr, nct), id, source, linked_to, context and expect_title, expect_doi.
`context` says what a paper linked at this place must be about: G=<gene terms>|I=<intervention terms>|D=<disease terms>, terms separated by ';'.
`expect_title` and `expect_doi` hold what the source table says the paper is called, so that the fetch step can compare it with PubMed or Crossref.
The reference ledger (numbered references [@N] of the first program) is read from --ledger (the portable release zip or the json), else from ../archive/2_bundles_and_audit/cdg_portable_software_v1.zip next to the root, else from reference_ledger_subset.csv next to the output (the rows that this script wrote on an earlier run).
A ledger entry that has neither a DOI nor a DOI in its URL gets the DOI of the reference of the integrated assessment (--bibliography, else ../archive/1_stage1-3_reports_2026-11-12/cdg_integrated_assessment_v1.md) that contains its title; the fetch step then checks the title against Crossref.
The default paths into ../archive name the authors' archive of the earlier stages, which is not part of the repository; pass --ledger and --bibliography when it is absent.
Note: the numbered list at the end of that assessment is a different, shorter list (107 entries) than the ledger; [@N] always means the ledger.
"""
from __future__ import annotations

import csv
import html
import io
import json
import re
import sys
import zipfile
from pathlib import Path

ZIP_LEDGER = "cdg_portable_software_v1/reference_ledger.json"

# ---------------------------------------------------------------- identifier patterns
PMID_RE = re.compile(r"(?:PubMed|PMIDs?)\s*:?\s*((?:PMID\s*:?\s*)?\d{4,9}(?:\s*(?:,|;|&|/|and|or)?\s*(?:PMID\s*:?\s*)?\d{5,9})*)", re.I)
NCT_RE = re.compile(r"\bNCT\d{8}\b")
PMC_RE = re.compile(r"\bPMC\d{5,9}\b")
PPR_RE = re.compile(r"\bPPR\d{4,9}\b")
DOI_RE = re.compile(r"\b10\.\d{4,9}/[^\s\"'<>\\,;]+")


def clean_doi(s: str) -> str:
    s = html.unescape(s).strip()
    s = re.sub(r"[?#].*$", "", s)
    s = re.sub(r"/(?:full|abstract|pdf|epdf|fulltext|figures|references|suppinfo)$", "", s)
    s = re.sub(r"&[a-z]+;?$", "", s)
    while s and (s[-1] in ".,;:]}'\"" or (s[-1] == ")" and s.count("(") < s.count(")"))):
        s = s[:-1]
    return s


def scan_text(text: str) -> list[tuple[str, str]]:
    """Every identifier named in a free text, in order of appearance, without duplicates."""
    text = html.unescape(text or "")
    found: list[tuple[int, str, str]] = []
    for m in PMID_RE.finditer(text):
        for n in re.findall(r"\d{4,9}", m.group(1)):
            found.append((m.start(), "pmid", str(int(n))))
    for m in NCT_RE.finditer(text):
        found.append((m.start(), "nct", m.group(0)))
    for m in PMC_RE.finditer(text):
        found.append((m.start(), "pmcid", m.group(0)))
    for m in PPR_RE.finditer(text):
        found.append((m.start(), "ppr", m.group(0)))
    for m in DOI_RE.finditer(text):
        d = clean_doi(m.group(0))
        if d:
            found.append((m.start(), "doi", d))
    seen, out = set(), []
    for _, t, i in sorted(found):
        if (t, i.lower()) not in seen:
            seen.add((t, i.lower()))
            out.append((t, i))
    return out


def norm_pmid(x: str) -> str | None:
    """'38063077.0' -> '38063077'; 'nan' and empty -> None."""
    x = str(x or "").strip()
    if not x or x.lower() in ("nan", "none", "null"):
        return None
    m = re.fullmatch(r"(\d{4,9})(?:\.0+)?", x)
    return str(int(m.group(1))) if m else None


# ---------------------------------------------------------------- context terms (what a paper linked to a pair must mention)
GENE_ALIASES = {
    "CAD": ["carbamoyl-phosphate synthetase 2", "aspartate transcarbamylase", "aspartate transcarbamoylase", "dihydroorotase", "CAD deficiency", "de novo pyrimidine", "pyrimidine biosynthesis"],
    "MPI": ["phosphomannose isomerase", "mannose phosphate isomerase", "mannose-6-phosphate isomerase", "MPI-CDG", "CDG-Ib"],
    "PGM1": ["phosphoglucomutase", "PGM1-CDG"],
    "PMM2": ["phosphomannomutase", "PMM2-CDG", "CDG-Ia"],
    "SLC39A8": ["ZIP8", "SLC39A8-CDG", "CDG-IIn", "manganese transporter"],
    "SLC35A2": ["UDP-galactose transporter", "SLC35A2-CDG", "MOGHE"],
    "GFUS": ["GDP-L-fucose synthase", "GDP-4-keto-6-deoxymannose", "TSTA3", "GFUS-CDG"],
    "TMEM165": ["TPARL", "TMEM165-CDG", "CDG-IIk"],
    "SLC35C1": ["GDP-fucose transporter", "leukocyte adhesion deficiency", "SLC35C1-CDG", "CDG-IIc"],
    "GFPT1": ["GFAT1", "glutamine-fructose-6-phosphate", "glutamine:fructose-6-phosphate", "hexosamine biosynthe", "congenital myasthenic"],
    "GNPNAT1": ["glucosamine-6-phosphate N-acetyltransferase", "glucosamine-phosphate N-acetyltransferase", "GNA1", "hexosamine biosynthe"],
    "ST3GAL5": ["GM3 synthase", "Amish infantile epilepsy", "SIAT9"],
    "PRKCSH": ["glucosidase II", "hepatocystin", "polycystic liver"],
    "DPM1": ["dolichol-phosphate mannose", "dolichol phosphate mannose"],
    "ATP6V1A": ["V-ATPase", "vacuolar ATPase", "vacuolar H+-ATPase"],
    "ATP6AP2": ["prorenin receptor", "V-ATPase", "vacuolar ATPase"],
    "CAMLG": ["GET2", "calcium-modulating cyclophilin ligand"],
    "VPS51": ["GARP complex", "VPS51"],
    "PIGV": ["GPI anchor", "glycosylphosphatidylinositol", "hyperphosphatasia"],
    "PIGP": ["GPI anchor", "glycosylphosphatidylinositol", "hyperphosphatasia"],
    "ALG5": ["dolichyl-phosphate beta-glucosyltransferase", "dolichol"],
    "GALE": ["UDP-galactose 4-epimerase", "galactosemia", "epimerase deficiency"],
    "UGDH": ["UDP-glucose 6-dehydrogenase", "UDP-glucose dehydrogenase"],
    "B4GALT1": ["beta-1,4-galactosyltransferase", "galactosyltransferase"],
    "B4GALT7": ["xylosylprotein", "Ehlers-Danlos", "galactosyltransferase I"],
    "LARGE1": ["LARGE", "dystroglycan"],
    "MGAT2": ["N-acetylglucosaminyltransferase II", "GlcNAc-transferase II", "MGAT2-CDG"],
    "GALNT2": ["polypeptide N-acetylgalactosaminyltransferase", "GALNT2-CDG", "O-glycosylation"],
    "ALDOB": ["aldolase B", "fructose-bisphosphate aldolase", "fructose intolerance"],
}
INTERVENTION_TERMS = {
    "uridine": ["uridine"], "uracil": ["uracil"], "cytidine": ["cytidine"],
    "d-mannose": ["mannose"], "d-galactose": ["galactose"], "l-fucose": ["fucose"],
    "manganese": ["manganese", "Mn2+", "Mn(2+)"], "lactose": ["lactose"],
    "d-glucosamine": ["glucosamine"], "n-acetyl-d-glucosamine": ["acetylglucosamine", "GlcNAc", "glucosamine"],
    "n-acetylneuraminic acid (sialic acid)": ["sialic", "neuraminic"], "zinc": ["zinc", "Zn"],
    "glucose-1,6-bisphosphate": ["glucose 1,6-bisphosphate", "glucose-1,6-bisphosphate", "glucose 1,6-diphosphate", "bisphosphate"],
    "efavirenz": ["efavirenz"], "quercetin": ["quercetin"], "miglustat": ["miglustat", "N-butyldeoxynojirimycin"],
    "carglumic acid": ["carglumic", "N-carbamylglutamate"], "cantharidin": ["cantharidin"], "midostaurin": ["midostaurin"],
    "hdac inhibitors": ["HDAC", "histone deacetylase", "valproic", "vorinostat", "butyrate", "trichostatin"],
    "mtor inhibitors": ["mTOR", "rapamycin", "sirolimus", "everolimus"],
    "gsk3 inhibitor": ["GSK3", "GSK-3", "glycogen synthase kinase", "lithium"],
}
DISEASE_TERMS = ["congenital disorder of glycosylation", "congenital disorders of glycosylation", "CDG", "glycosylation"]


def ctx(genes: list[str], ints: list[str], dis: list[str]) -> str:
    def j(ts: list[str]) -> str:
        return ";".join(t.replace(";", ",").replace("|", "/") for t in ts if t)
    parts = []
    for k, ts in (("G", genes), ("I", ints), ("D", dis)):
        if j(ts):
            parts.append(f"{k}={j(ts)}")
    return "|".join(parts)


def intervention_terms(name: str) -> list[str]:
    key = name.strip().lower()
    if key in INTERVENTION_TERMS:
        return INTERVENTION_TERMS[key]
    base = re.sub(r"^(?:[dl]-|n-acetyl-[dl]-)", "", key)
    return [base]


def pair_context(gene: str, intervention: str) -> str:
    return ctx([gene] + GENE_ALIASES.get(gene, []), intervention_terms(intervention), DISEASE_TERMS)


# ---------------------------------------------------------------- reference ledger of the first program
def clean_title(t: str) -> str:
    """Drop site decoration such as 'Frontiers | ' or ' | Nature Medicine' and the retrieval note that the ledger may carry; an em dash becomes ' - '."""
    t = " ".join(html.unescape(t or "").replace(chr(0x2014), " - ").split())
    t = re.sub(r"\s*\[cited [^\]]*\].*$", "", t)
    parts = [p.strip() for p in re.split(r"\s+\|\s+", t) if p.strip()]
    return max(parts, key=len) if parts else ""


def ledger_authors(a) -> str:
    if not a:
        return ""
    names = []
    for x in a:
        if isinstance(x, dict):
            names.append(x.get("literal") or (str(x.get("family", "")) + (" " + str(x.get("given", ""))[:1] if x.get("given") else "")).strip())
    names = [n for n in names if n]
    return ", ".join(names[:3]) + (", et al." if len(names) > 3 else "")


def load_ledger(root: Path, out: Path, arg: str | None) -> tuple[dict[int, dict], str]:
    cands = []
    if arg:
        cands.append(Path(arg))
    cands.append(root.parent / "archive" / "2_bundles_and_audit" / "cdg_portable_software_v1.zip")
    for p in cands:
        if p.is_file():
            if p.suffix == ".zip":
                with zipfile.ZipFile(p) as z:
                    data = json.loads(z.read(ZIP_LEDGER).decode("utf-8"))
            else:
                data = json.loads(p.read_text(encoding="utf-8"))
            return {int(e["index"]): e for e in data}, f"ledger read from {p.name}"
    snap = out.parent / "reference_ledger_subset.csv"
    if snap.is_file():
        rows = list(csv.DictReader(snap.open(encoding="utf-8")))
        led = {int(r["index"]): {"index": int(r["index"]), "title": r["title"], "authors": [{"literal": r["authors"]}] if r["authors"] else None, "year": r["year"], "journal": r["journal"], "doi": r["doi"], "url": r["url"], "_resolved": (r["id_type"], r["id"]) if r["id"] else None} for r in rows}
        return led, f"ledger read from the snapshot {snap.name}"
    raise SystemExit("no reference ledger: pass --ledger <portable release zip or reference_ledger.json>, or keep reference_ledger_subset.csv next to the output")


def norm_alnum(t: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", html.unescape(t or "").lower())


def md_bibliography(path: Path | None) -> list[tuple[str, str]]:
    """(normalised text, doi) of every reference of the integrated assessment that carries a DOI."""
    if not path or not path.is_file():
        return []
    md = path.read_text(encoding="utf-8")
    i = md.find("\n## References")
    out = []
    for line in (md[i:].split("\n") if i >= 0 else []):
        if re.match(r"^\d+\.\s", line):
            m = re.search(r"doi:\s*(10\.\S+)", line, re.I)
            if m:
                out.append((norm_alnum(line), clean_doi(m.group(1))))
    return out


def recover_doi(title: str, bib: list[tuple[str, str]]) -> str | None:
    t = norm_alnum(clean_title(title))
    if len(t) < 30:
        return None
    hits = {d for text, d in bib if t in text}
    return next(iter(hits)) if len(hits) == 1 else None


def ledger_identifier(e: dict) -> tuple[str, str] | None:
    if "_resolved" in e:
        return e["_resolved"]
    doi = str(e.get("doi") or "").strip()
    if doi:
        return "doi", doi
    url = str(e.get("url") or "")
    blob = url + " " + str(e.get("title") or "")
    m = DOI_RE.search(url)
    if m:
        return "doi", clean_doi(m.group(0))
    m = re.search(r"nature\.com/articles/(s\d{5}-\d{3}-\d{5}-\w)", url)
    if m:
        return "doi", "10.1038/" + m.group(1)
    m = NCT_RE.search(blob)
    if m:
        return "nct", m.group(0)
    m = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", url)
    if m:
        return "pmid", str(int(m.group(1)))
    m = PMC_RE.search(url)
    if m:
        return "pmcid", m.group(0)
    m = PPR_RE.search(url)
    if m:
        return "ppr", m.group(0)
    return None


# ---------------------------------------------------------------- collector
class Collector:
    def __init__(self) -> None:
        self.rows: dict[tuple, dict] = {}

    def add(self, id_type: str, ident: str, source: str, linked_to: str, context: str = "", expect_title: str = "", expect_doi: str = "") -> None:
        expect_title = " ".join(expect_title.replace(chr(0x2014), " - ").split())
        key = (id_type, ident.lower() if id_type in ("doi", "pmcid", "ppr", "nct") else ident, source, linked_to)
        if key not in self.rows:
            self.rows[key] = {"id_type": id_type, "id": ident, "source": source, "linked_to": linked_to, "context": context, "expect_title": expect_title, "expect_doi": expect_doi}

    def add_text(self, text: str, source: str, linked_to: str, context: str = "") -> None:
        for t, i in scan_text(text):
            self.add(t, i, source, linked_to, context)


def read_csv(path: Path, delimiter: str = ",") -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def find_first(cands: list[Path]) -> Path | None:
    for c in cands:
        if c.is_file():
            return c
    return None


def split_ids(cell: str) -> list[str]:
    return [x.strip() for x in re.split(r"[;|,]", cell or "") if x.strip()]


def add_id_cell(c: Collector, cell: str, source: str, linked_to: str, context: str, expect_title: str = "") -> None:
    for tok in split_ids(cell):
        if re.fullmatch(r"\d{4,9}", tok):
            c.add("pmid", str(int(tok)), source, linked_to, context, expect_title)
        elif PPR_RE.fullmatch(tok):
            c.add("ppr", tok, source, linked_to, context, expect_title)
        elif PMC_RE.fullmatch(tok):
            c.add("pmcid", tok, source, linked_to, context, expect_title)
        elif NCT_RE.fullmatch(tok):
            c.add("nct", tok, source, linked_to, context, expect_title)
        elif DOI_RE.fullmatch(tok):
            c.add("doi", clean_doi(tok), source, linked_to, context, expect_title)


def main() -> None:
    args = [a for a in sys.argv[1:]]
    ledger_arg = bib_arg = None
    if "--ledger" in args:
        k = args.index("--ledger")
        ledger_arg = args[k + 1]
        del args[k:k + 2]
    if "--bibliography" in args:
        k = args.index("--bibliography")
        bib_arg = args[k + 1]
        del args[k:k + 2]
    if len(args) != 3:
        raise SystemExit(__doc__)
    root, atlas_json, out = Path(args[0]), Path(args[1]), Path(args[2])
    atlas_dir = atlas_json.resolve().parent.parent
    c = Collector()
    stats: dict[str, int] = {}

    # (a) shortlist
    sl = read_csv(root / "validation_package" / "inputs" / "shortlist.csv")
    for r in sl:
        pair, context = r["pair_id"], pair_context(r["gene"], r["intervention"])
        add_id_cell(c, r.get("pmids", ""), "shortlist:pmids", pair, context)
        add_id_cell(c, r.get("nct_ids", ""), "shortlist:nct_ids", pair, context)
        for col in ("one_line_summary", "contra_evidence", "caveats", "next_experiment", "source_note"):
            c.add_text(r.get(col, ""), f"shortlist:{col}", pair, context)

    # (b) validation plan sources
    for r in read_csv(root / "validation_package" / "sources.csv"):
        sid, title = r["source_id"], r["title"].replace("|", "/")
        pm = norm_pmid(r.get("pmid", ""))
        if pm:
            c.add("pmid", pm, "validation:sources", sid, "", title, r.get("doi", "").strip())
        if re.match(r"10\.\d{4,9}/", r.get("doi", "").strip()):  # S57 is a PubChem record, not literature
            c.add("doi", r["doi"].strip(), "validation:sources", sid, "", title, "")

    # (c) blinded literature check: atlas leads with a lit record
    atlas = json.loads(atlas_json.read_text(encoding="utf-8"))
    for l in atlas["leads"]:
        lit = l.get("lit")
        if not lit:
            continue
        link = f"lit:{l['g']}|{l['item']}"
        context = ctx([l["g"]] + GENE_ALIASES.get(l["g"], []), [l["item"]] + list(l.get("syn") or [])[:6], [])
        raw = str(lit.get("pmid") or "").strip()
        pm = norm_pmid(raw)
        if pm:
            c.add("pmid", pm, "lit:pmid", link, context)
        for cand in (raw, str(lit.get("pmcid") or "").strip()):
            if PMC_RE.fullmatch(cand):
                c.add("pmcid", cand, "lit:pmid", link, context)
        c.add_text(lit.get("note", ""), "lit:note", link, context)

    # (d) truth-set references through the ledger
    led, led_msg = load_ledger(root, out, ledger_arg)
    truth = read_csv(root / "shared" / "truth_set.csv")
    tids = sorted({r["source_table_id"] for r in truth if re.fullmatch(r"[BC]\d\d", r["source_table_id"])})
    used_by: dict[int, list[str]] = {}
    pairs: list[tuple[str, str, int]] = []
    for r in read_csv(root / "shared" / "cdg_benchmarks.csv"):
        if r["benchmark_id"] in tids:
            for tok in split_ids(r["source_indices"]):
                if tok.isdigit():
                    pairs.append((r["benchmark_id"], "truth:benchmarks", int(tok)))
    for r in read_csv(root / "shared" / "cdg_candidates_ranked.csv"):
        if r["id"] in tids:
            for tok in split_ids(r["refs"]):
                if tok.isdigit():
                    pairs.append((r["id"], "truth:candidates", int(tok)))
    bib = md_bibliography(Path(bib_arg) if bib_arg else root.parent / "archive" / "1_stage1-3_reports_2026-11-12" / "cdg_integrated_assessment_v1.md")
    resolved: dict[int, tuple[str, str] | None] = {}
    recovered = 0
    for n in sorted({n for _, _, n in pairs}):
        e = led.get(n)
        ident = ledger_identifier(e) if e else None
        if not ident and e:
            d = recover_doi(e.get("title", ""), bib)
            if d:
                ident, recovered = ("doi", d), recovered + 1
        resolved[n] = ident
    skipped_truth = 0
    for tid, src, n in pairs:
        used_by.setdefault(n, []).append(tid)
        e, ident = led.get(n), resolved.get(n)
        if not ident:
            skipped_truth += 1
            continue
        c.add(ident[0], ident[1], src, tid, "", "" if ident[0] == "nct" else clean_title(e.get("title", "")), "")  # a registry record is not called by the title of its protocol document
    stats["truth_reference_links"] = len(pairs)
    stats["truth_dois_recovered_from_assessment"] = recovered
    stats["truth_links_without_identifier"] = skipped_truth

    # (e) SLC35A2 studies behind the claims cited on the slides
    sdirs = [root / "reviews" / "slc35a2_review" / "inputs", root / "slc35a2_review" / "inputs", root / "slc35a2_review", root.parent / "archive" / "1_stage1-3_reports_2026-11-12" / "slc35a2_ledger"]
    claims_p = find_first([d / "slc35a2_claim_evidence_v1.csv" for d in sdirs])
    studies_p = find_first([d / "slc35a2_studies_v1.csv" for d in sdirs])
    if not (claims_p and studies_p):
        raise SystemExit("SLC35A2 ledger (slc35a2_claim_evidence_v1.csv, slc35a2_studies_v1.csv) not found")
    claim_src = {r["claim_id"]: split_ids(r["source_indices"]) for r in read_csv(claims_p)}
    studies = {r["source_index"]: r for r in read_csv(studies_p)}
    for sp in sorted((atlas_dir / "deck" / "slides").glob("slc-*.html")):
        text = re.sub(r"<[^>]+>", " ", html.unescape(sp.read_text(encoding="utf-8")))
        cited: list[str] = []
        for m in re.finditer(r"claims?\s+(C\d{2}(?:(?:\s*,\s*|\s+to\s+|\s+and\s+)C\d{2})*)", text):
            toks = re.findall(r"C\d{2}|\bto\b", m.group(1))
            k = 0
            while k < len(toks):
                if k + 2 < len(toks) and toks[k + 1] == "to":
                    a, b = int(toks[k][1:]), int(toks[k + 2][1:])
                    cited += [f"C{x:02d}" for x in range(a, b + 1)]
                    k += 3
                else:
                    if toks[k] != "to":
                        cited.append(toks[k])
                    k += 1
        for cid in sorted(set(cited)):
            for idx in claim_src.get(cid, []):
                s = studies.get(idx)
                if s and s.get("doi", "").strip():
                    c.add("doi", s["doi"].strip(), "slc35a2:claims", sp.stem, "", clean_title(s["title"]), "")
    # (g) patch rows of the extended Human-GEM that cite papers
    patch_p = find_first([root / "methods" / "metabolic_v2" / "extension" / "patch.tsv", root / "metabolic_v2" / "extension" / "patch.tsv"])
    n_patch_rows = 0
    if patch_p:
        for r in read_csv(patch_p, "\t"):
            if r["id"].startswith("MCX_GPRT_"):
                continue
            ids = [(t, i) for t, i in scan_text(r.get("evidence", "")) if t in ("pmid", "doi", "pmcid", "nct")]
            if ids:
                n_patch_rows += 1
            context = patch_context(r)
            for t, i in ids:
                c.add(t, i, "patch:evidence", f"patch:{r['id']}", context)
    stats["patch_rows_with_ids"] = n_patch_rows

    # (f) other texts of the atlas and the deck
    om_p = atlas_dir / "data" / "other_methods.json"
    if om_p.is_file():
        om = json.loads(om_p.read_text(encoding="utf-8"))
        for m in om["methods"]:
            gi = next((i for i, col in enumerate(m["cols"]) if col[0] == "gene"), 0)
            for row in m["rows"]:
                for cell in row:
                    if isinstance(cell, str):
                        c.add_text(cell, "methods:other_methods", f"om:{m['key']}|{row[gi]}")
            rest = {k: v for k, v in m.items() if k != "rows"}
            c.add_text(json.dumps(rest, ensure_ascii=False), "methods:other_methods", f"om:{m['key']}")
    atl = {k: v for k, v in atlas.items() if k not in ("svgs", "map_css")}
    pair_ctx = {r["pair_id"]: pair_context(r["gene"], r["intervention"]) for r in sl}
    for l in atl["leads"]:
        link = f"atlas:{l['g']}|{l['item']}"
        sh = l.get("short") or {}
        if sh:  # the record of the earlier prior-art check that the atlas shows with the lead (derived from shortlist.csv)
            context = pair_ctx.get(sh.get("pair"), "")
            for pm in sh.get("pmids") or []:
                if norm_pmid(pm):
                    c.add("pmid", str(norm_pmid(pm)), "shortlist:atlas_ids", link, context)
            for t, key in (("ppr", "pprs"), ("nct", "ncts")):
                for i in sh.get(key) or []:
                    c.add(t, str(i), "shortlist:atlas_ids", link, context)
            for field in ("line", "contra"):
                c.add_text(str(sh.get(field) or ""), f"shortlist:atlas_{field}", link, context)
        body = {k: v for k, v in l.items() if k not in ("lit", "short")}
        c.add_text(json.dumps(body, ensure_ascii=False), "methods:atlas", link)
    for key in ("genes", "themes", "library", "nutrients", "meta"):
        c.add_text(json.dumps(atl.get(key), ensure_ascii=False), "methods:atlas", f"atlas:{key}")
    for sp in sorted((atlas_dir / "deck" / "slides").glob("*.html")):
        txt = re.sub(r"<style.*?</style>", " ", sp.read_text(encoding="utf-8"), flags=re.S)
        c.add_text(re.sub(r"<[^>]+>", " ", txt), "deck:slides", sp.stem)
    for ip in sorted((atlas_dir / "inputs").glob("*.csv")):
        c.add_text(ip.read_text(encoding="utf-8"), "deck:inputs", ip.name)
    cautions = atlas_dir / "inputs" / "sources" / "literature_cautions.csv"
    if cautions.exists():
        for r in read_csv(cautions):
            c.add_text(r["caution"], "notes:cautions", f"caution:{r['key']}")
    bench = atlas_dir / "inputs" / "benchmarks" / "published_benchmarks.csv"
    if bench.exists():
        for r in read_csv(bench):
            m = re.fullmatch(r"pmid:(\d{5,9})", r["source"])
            if m:
                c.add("pmid", m.group(1), "benchmarks:published", f"bench:{r['claim_id']}", "", r["source_title"])

    # ---- write
    order = {"pmid": 0, "pmcid": 1, "doi": 2, "ppr": 3, "nct": 4}

    def sort_key(r: dict) -> tuple:
        n = int(r["id"]) if r["id_type"] == "pmid" else 0
        return (order[r["id_type"]], n, r["id"].lower(), r["source"], r["linked_to"])

    rows = sorted(c.rows.values(), key=sort_key)
    if not out.parent.is_dir():
        raise SystemExit(f"the folder of the output file does not exist: {out.parent}")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    cols = ["id_type", "id", "source", "linked_to", "context", "expect_title", "expect_doi"]
    w.writerow(cols)
    for r in rows:
        w.writerow([r[k] for k in cols])
    out.write_text(buf.getvalue(), encoding="utf-8")

    # the ledger rows that were used, so that the package can rebuild the id list without the archive
    if not led_msg.startswith("ledger read from the snapshot"):
        snap = out.parent / "reference_ledger_subset.csv"
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(["index", "title", "authors", "year", "journal", "doi", "url", "id_type", "id", "used_by"])
        for n in sorted(used_by):
            e = led.get(n, {})
            ident = resolved.get(n)
            w.writerow([n, clean_title(e.get("title", "")), ledger_authors(e.get("authors")).replace(chr(0x2014), " - "), e.get("year") or "", (e.get("journal") or "").replace(chr(0x2014), " - "), e.get("doi") or "", e.get("url") or "", ident[0] if ident else "", ident[1] if ident else "", ";".join(sorted(set(used_by[n])))])
        snap.write_text(buf.getvalue(), encoding="utf-8")

    by_source: dict[str, int] = {}
    for r in rows:
        by_source[r["source"].split(":")[0]] = by_source.get(r["source"].split(":")[0], 0) + 1
    print(json.dumps({"rows": len(rows), "unique_ids": len({(r["id_type"], r["id"].lower()) for r in rows}), "rows_by_source": by_source, "ledger": led_msg, **stats}, sort_keys=True))


def patch_context(r: dict) -> str:
    """Terms that a paper cited by a patch row should mention: the genes of the row and the topic of its group."""
    rid, ev = r["id"], r.get("evidence", "")
    stop = {"RHEA", "PMID", "UNIPROTKB", "PUBMED", "GDP", "GMP", "GTP", "CTP", "ATP", "ADP", "NAD", "CDP", "DNA", "RNA", "EC", "AG6P"}
    genes = [g for g in re.split(r"\s+(?:or|and)\s+|[,;()\s]+", r.get("gpr", "")) if re.fullmatch(r"[A-Z][A-Z0-9]{2,}", g)]
    genes += [g for g in re.findall(r"\b[A-Z][A-Z0-9]{2,}[0-9]*\b", ev) if g not in stop and not g.startswith("MCX") and not g.isdigit()]
    genes = sorted(set(genes))
    topic: list[str] = []
    if "15ag" in rid:
        topic = ["1,5-anhydroglucitol", "anhydroglucitol", "1,5AG", "1,5-AG"]
    elif any(k in rid for k in ("CRPPA", "FKRP", "FKTN", "rbo")):
        topic = ["ribitol", "CDP-ribitol", "dystroglycan"]
    elif "MN" in rid:
        topic = ["manganese", "Mn"]
    elif rid.startswith("MCX_TR_"):
        topic = ["transporter", "transport", "nucleotide sugar", "carrier"]
    return ctx(genes, topic, ["glycosylation"])


if __name__ == "__main__":
    main()
