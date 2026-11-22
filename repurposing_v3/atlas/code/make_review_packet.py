"""Draw a packet of atlas records for a review by a person or a model (atlas tool).

usage: python -I make_review_packet.py <atlas.json> <out.json> [--seed N] [--a N] [--a-metal N] [--b N] [--c N] [--d N] [--e N]
                                       [--exclude packet.json ...] [--recheck 'GENE:item;GENE:item']

A random sample of the gene-specific records of each tier (A without minerals, A of minerals, B, C, D) and of the generic list (E), drawn with a fixed seed,
without the records of earlier packets (--exclude), plus the records named in --recheck.
Each record carries what a reviewer needs and nothing else: gene and its function text, item, tier, role, route, explanation, caveats and evidence records.
It holds no truth label, rank score or file path.
"""
import argparse
import json
import random
import sys
from pathlib import Path


def record(l: dict, genes: dict, flag: str) -> dict:
    fn = str(genes[l["g"]].get("function") or "")
    if fn in ("", "nan", "None"):
        fn = "(no function text in the table)"
    return {"id": l["id"], "set": flag, "gene": l["g"], "gene_function": fn[:300], "nutrient": l["item"], "item_class": l["cat"], "tier": l["tier"], "mechanism": l["role"],
            "route": l["route"], "explanation": l["explain"], "caveats": l["caveats"], "evidence_records": l["atoms"][:4], "model_species": l["species"]}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("atlas")
    ap.add_argument("out")
    ap.add_argument("--seed", type=int, default=20261122)
    for k, d in (("a", 8), ("a-metal", 5), ("b", 14), ("c", 16), ("d", 8), ("e", 6)):
        ap.add_argument(f"--{k}", type=int, default=d)
    ap.add_argument("--exclude", nargs="*", default=[])
    ap.add_argument("--recheck", default="")
    args = ap.parse_args()
    atlas = json.loads(Path(args.atlas).read_text(encoding="utf-8"))
    leads, genes = atlas["leads"], {g["g"]: g for g in atlas["genes"]}
    by = {(l["g"], l["item"]): l for l in leads}
    seen = set()
    for p in args.exclude:
        for o in json.loads(Path(p).read_text(encoding="utf-8")):
            seen.add((o["gene"], o["nutrient"]))
    recheck = [tuple(x.split(":", 1)) for x in args.recheck.split(";") if x]
    missing = [k for k in recheck if k not in by]
    if missing:
        sys.exit(f"unknown records in --recheck: {missing}")
    out = [record(by[k], genes, "recheck") for k in recheck]
    rng = random.Random(args.seed)

    def pick(f, n):
        c = [l for l in leads if f(l) and (l["g"], l["item"]) not in seen and (l["g"], l["item"]) not in set(recheck)]
        rng.shuffle(c)
        return c[:n]

    fresh = (pick(lambda l: l["tier"] == "A" and l["cat"] != "metal", args.a) + pick(lambda l: l["tier"] == "A" and l["cat"] == "metal", args.a_metal)
             + pick(lambda l: l["tier"] == "B", args.b) + pick(lambda l: l["tier"] == "C", args.c) + pick(lambda l: l["tier"] == "D", args.d) + pick(lambda l: l["tier"] == "E", args.e))
    ids = {o["id"] for o in out}
    for l in fresh:
        if l["id"] not in ids:
            ids.add(l["id"])
            out.append(record(l, genes, "fresh"))
    Path(args.out).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"{len(out)} records: {sum(o['set'] == 'fresh' for o in out)} fresh, {sum(o['set'] == 'recheck' for o in out)} re-check")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
