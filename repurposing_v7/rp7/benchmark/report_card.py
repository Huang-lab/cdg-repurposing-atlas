#!/usr/bin/env python3
"""One card per method, in counts a reader can check, and one line per kind of lead.

This is what "see the benchmark clearly" means in practice. A scorecard with 38 columns is not clear, and in version 6 twenty-three of its columns were empty in every row
because the writer read keys the scorer never wrote, which nobody noticed because nobody could read it anyway.

So a card says, for one method, the same few things in the same order, in sentences with the counts in them:

- what it does;
- how many of the 198 genes it speaks for;
- how it did on other genetic diseases, as counts, beside what picking at random would find and what simply knowing the common treatments would find;
- how many treatments it found that no other disease uses, which is the part that cannot be got by knowing common treatments;
- how often a lead of each of its kinds turned out to be a known treatment, as first published and counting every lead (see `rate_audit.py` for why there are two);
- how many pairs known to be harmful or to have failed it put in front of a reader;
- how it was tested, and what that cannot tell anyone.

Every number here is a count or a share of counts. Nothing is a score on a scale nobody can picture.
"""
from __future__ import annotations

import json

from .. import io, library, nominate, paths
from ..universe import cdg_genes
from . import rate_audit, score

# What each method is, in a sentence, for a reader who has never seen the package.
WHAT_IT_DOES = {
    "supply": "Gives the cell what the broken step would have made: the product of its reaction, a cofactor it needs, or something it carries.",
    "bypass": "Feeds a route around the blocked step, so the cell reaches the same end another way.",
    "donor": "Raises the sugar donor that a weakened transferase or carrier is short of, so the enzyme that is left can work harder.",
    "borrowed": "Takes a treatment that is established for a gene close by: a partner in the same complex, one running the same reaction, or one on the same short pathway.",
    "transcription": "Raises the amount of the broken gene in cells, or of a gene that can cover for it, using measurements made in cancer cell lines.",
}
LABELS = {
    "tested": "has a track record",
    "weak": "has a weak track record",
    "none": "has no track record",
    "untestable": "cannot be tested here",
    "few": "too few cases to judge",
}
# What a kind of lead has when no test gene was shown one.
NO_LEADS = {"leads": 0, "known_treatments": 0, "disease_groups": 0, "about_one_in": None, "expected_by_chance": 0.0, "by_chance_about_one_in": None, "times_chance": None}


def _label(method: str, measured: dict, bins: dict) -> str:
    module = nominate.BY_NAME[method]
    if not module.CAN_BE_TESTED:
        return "untestable"
    if measured["leads_shown"] < 30 or measured["groups_tested"] < 15:
        return "few"
    mine = {name: found for name, found in bins.items() if name.startswith(method + "/") and found["enough_to_tell"]}
    rates = [found["about_one_in"] for found in mine.values() if found["about_one_in"]]
    if not rates:
        return "none"
    return "tested" if min(rates) <= 20 else "weak"


def build() -> dict:
    results = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))
    bins = results["how_often_a_lead_of_each_kind_is_right"]
    genes = list(cdg_genes())
    speaks_for = nominate.summary(genes)["genes_per_method"]
    # The same leads counted with nothing dropped. A kind is judged "enough to tell" on exactly the leads it was published on, so that the two figures answer for the same kinds.
    counted = rate_audit.build()["kinds"]
    counting_every_lead = {name: {"about_one_in": found["about_one_in"], "enough_to_tell": bins[name]["enough_to_tell"]} for name, found in counted.items()}

    cards = []
    for module in nominate.METHODS:
        method = module.METHOD
        per_track = {}
        for track, found in results["tracks"].items():
            measured = found["entries"].get(method)
            if measured is None:
                continue
            per_track[track] = {
                "genes_tested": measured["genes_tested"],
                "disease_groups": measured["groups_tested"],
                "known_treatments": measured["known_treatments"],
                "genes_with_a_lead": measured["genes_with_a_lead"],
                "leads_shown": measured["leads_shown"],
                "leads_that_are_known_treatments": measured["leads_that_are_known"],
                "genes_with_one_in_the_first_ten": measured["genes_hit_top"],
                "share_of_genes": round(measured["top_rate"], 4),
                "share_low": round(measured["top_low"], 4),
                "share_high": round(measured["top_high"], 4),
                "share_by_chance": found["expected_by_chance"],
                "share_for_the_common_treatments": round(found["entries"]["the treatments other diseases use"]["top_rate"], 4),
                "treatments_no_other_disease_uses": measured["particular_hits"],
                "genes_with_such_a_treatment": measured["particular_genes"],
                "harmful_pairs": measured["harmful_pairs"],
                "harmful_pairs_shown": measured["harmful_shown"],
            }
        widest = max(per_track.values(), key=lambda t: t["leads_shown"], default={"leads_shown": 0, "groups_tested": 0, "disease_groups": 0})
        measured = {"leads_shown": widest.get("leads_shown", 0), "groups_tested": widest.get("disease_groups", 0)}
        label = _label(method, measured, bins)
        cards.append({
            "method": method,
            "what_it_does": WHAT_IT_DOES[method],
            "speaks_for_cdg_genes": speaks_for.get(method, 0),
            "of_cdg_genes": len(genes),
            "label": label,
            "label_says": LABELS[label],
            "label_counting_every_lead": _label(method, measured, counting_every_lead),
            "can_be_tested": module.CAN_BE_TESTED,
            "why_not": "" if module.CAN_BE_TESTED else "The table this method reads was built for the 198 CDG genes and for no others, so there is no other disease to test it on.",
            "by_track": per_track,
            "kinds_of_lead": [
                {
                    "grade": grade, "means": module.MEANING[grade],
                    **bins.get(f"{method}/{grade}", {"leads": 0, "known_treatments_among_them": 0, "disease_groups": 0, "about_one_in": None, "enough_to_tell": False}),
                    "every_lead": counted.get(f"{method}/{grade}", NO_LEADS),
                }
                for grade in module.GRADES
            ],
        })

    if any(card["label"] != card["label_counting_every_lead"] for card in cards):
        raise RuntimeError("counting every lead changes the track-record label of a method, but the correction below says it does not: rewrite the correction before publishing")
    correction = {
        "most_leads_counted_from_one_disease_as_published": rate_audit.CAP,
        "what_happened": (
            f"When this release was first published, the figure for a kind of lead counted no more than {rate_audit.CAP} leads from any one disease, and where a disease had more "
            "it kept the ones that turned out right and dropped the rest. A kind that shows many leads for each disease therefore looked better than it is, "
            "and the kinds that show by far the most leads were flattered the most."
        ),
        "what_to_read": "Every kind of lead now has a second figure that counts every lead it showed for those diseases, and that second figure is the one to read.",
        "what_does_not_change": (
            "The test that was written down in advance, and every count of genes with a known treatment in the first ten leads, never used that limit, "
            "so none of those results change, and no method's track-record label changes either."
        ),
        "now_counts_every_lead": (
            f"These figures count every lead a kind showed. When they were first published they counted no more than {rate_audit.CAP} leads from any one disease, "
            "which flattered the kinds that show many leads; the page on how well this works shows both."
        ),
    }
    limits = [
        "No answer key contains a CDG gene, so nothing measured here is about CDG itself; every figure comes from other genetic diseases.",
        "Every list of answers had been opened before this version was designed, so every figure is an upper limit and none of it is blind.",
        "An answer key lists what somebody has written down, so a lead that is not in it is not known to be wrong. Every share of leads that turned out right is therefore a lower bound.",
        "Most known treatments are used by more than one disease, so a list that simply knows which treatments are common does well. That list, and not chance, is what every method is compared with.",
    ]
    report = {
        "cards": cards,
        "registered_test": {track: found["registered_test"] for track, found in results["tracks"].items()},
        "how_each_list_of_answers_was_used": results["blocks"],
        "answer_key": results["answer_key"],
        "limits": limits,
        "rate_correction": correction,
    }
    io.write_json(paths.BENCHMARK_OUTPUTS / "report_card.json", report)
    return report


def run() -> dict:
    report = build()
    import pandas as pd

    rows = []
    for card in report["cards"]:
        for kind in card["kinds_of_lead"]:
            rows.append({
                "method": card["method"],
                "what_it_does": card["what_it_does"],
                "kind_of_lead": kind["grade"],
                "what_that_means": kind["means"],
                "leads_of_this_kind_judged": kind["leads"],
                "of_those_that_were_known_treatments": kind["known_treatments_among_them"],
                "diseases_they_came_from": kind["disease_groups"],
                "about_one_lead_in": kind["about_one_in"] if kind["enough_to_tell"] else "",
                "enough_cases_to_tell": "yes" if kind["enough_to_tell"] else "no",
                "cdg_genes_this_method_speaks_for": card["speaks_for_cdg_genes"],
                "track_record": card["label_says"],
                # Appended, so that nobody reading this table by position finds a column has moved. Blank where there are too few leads to say, as the column above is.
                "leads_judged_counting_every_lead": kind["every_lead"]["leads"],
                "known_treatments_counting_every_lead": kind["every_lead"]["known_treatments"],
                "about_one_lead_in_counting_every_lead": (kind["every_lead"]["about_one_in"] or "") if kind["enough_to_tell"] else "",
                "a_random_pick_would_be_right_about_one_in": (kind["every_lead"]["by_chance_about_one_in"] or "") if kind["enough_to_tell"] else "",
            })
    io.write_csv(paths.BENCHMARK_OUTPUTS / "method_report_card.csv", pd.DataFrame(rows))
    return {
        "methods": len(report["cards"]),
        "kinds_of_lead": len(rows),
        "with_a_track_record": sum(1 for c in report["cards"] if c["label"] == "tested"),
        "cannot_be_tested": sum(1 for c in report["cards"] if not c["can_be_tested"]),
    }


__all__ = ["build", "run", "WHAT_IT_DOES", "LABELS"]
_ = library, score
