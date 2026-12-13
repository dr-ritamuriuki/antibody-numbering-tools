#!/usr/bin/env python3
"""Number a synthetic panel of VH and VHH domains and plot what the numbering gives.

The panel is generated, not observed. Generating it is what makes the figures
reproducible by anyone who clones the repository, and the generator is right here
so the assumptions behind the panel are visible.
"""
from __future__ import annotations

import json
import random
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from abnum import assign_germline, extract_regions, hallmark_report, number_sequence

ROOT = Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "figures"
FIGDIR.mkdir(exist_ok=True)

TEAL, CORAL, BLUE, PURPLE = "#0a8f80", "#e0562f", "#3a63d0", "#8b4bb5"
AA = "ACDEFGHIKLMNPQRSTVWY"

VH_FR = {
    "FR1": "EVQLLESGGGLVQPGGSLRLSCAAS",
    "FR2": "MSWVRQAPGKGLEWVSA",
    "FR3": "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC",
    "FR4": "WGQGTLVTVSS",
}
VHH_FR = {
    "FR1": "QVQLVESGGGLVQAGGSLRLSCAAS",
    "FR2": "MGWFRQAPGKEREFVSA",
    "FR3": "YYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYC",
    "FR4": "WGQGTQVTVSS",
}


def random_loop(rng: random.Random, lo: int, hi: int) -> str:
    return "".join(rng.choice(AA) for _ in range(rng.randint(lo, hi)))


# Hallmark-bearing FR2 variants, so the panel is not trivially separable. A real
# set contains humanised VHH that have given hallmarks back, and the point of the
# figure is to show how well the count still separates the classes when it does.
FR2_VHH_FULL = "MGWFRQAPGKEREFVSA"    # F42 E49 R50 F52 — all four
FR2_VHH_THREE = "MGWFRQAPGKGREFVSA"   # G49, hallmark lost
FR2_VHH_TWO = "MGWFRQAPGKGLEFVSA"     # G49 L50, two lost
FR2_VHH_HUMANISED = "MGWVRQAPGKGLEWVSA"  # fully back-mutated to the human frame
FR2_VH_DRIFT = "MSWVRQAPGKGLEFVSA"    # a VH that happens to carry F52


def make_panel(n: int = 120, seed: int = 11) -> list[tuple[str, str, str]]:
    """Half conventional VH, half camelid VHH, with hallmarks degraded in some VHH.

    Returns (name, true class, sequence). The VHH arm mixes fully hallmarked
    domains with partially and fully humanised frameworks in roughly the
    proportions a humanisation campaign leaves behind.
    """
    rng = random.Random(seed)
    vhh_fr2_choices = (
        [FR2_VHH_FULL] * 5 + [FR2_VHH_THREE] * 3 + [FR2_VHH_TWO] * 2
        + [FR2_VHH_HUMANISED] * 2
    )
    vh_fr2_choices = [VH_FR["FR2"]] * 9 + [FR2_VH_DRIFT]

    panel: list[tuple[str, str, str]] = []
    for i in range(n):
        vhh = i % 2 == 1
        fr = VHH_FR if vhh else VH_FR
        fr2 = rng.choice(vhh_fr2_choices if vhh else vh_fr2_choices)
        cdr1 = random_loop(rng, 8, 8)
        cdr2 = random_loop(rng, 7, 8)
        cdr3 = random_loop(rng, 14, 20) if vhh else random_loop(rng, 9, 13)
        seq = fr["FR1"] + cdr1 + fr2 + cdr2 + fr["FR3"] + cdr3 + fr["FR4"]
        panel.append((f"{'VHH' if vhh else 'VH'}_{i:03d}", "VHH" if vhh else "VH", seq))
    return panel


def main() -> None:
    panel = make_panel()
    rows = []
    for name, kind, seq in panel:
        domain = number_sequence(seq)
        regions = extract_regions(domain)
        marks = hallmark_report(domain)
        call = assign_germline(domain)
        rows.append({
            "name": name,
            "kind": kind,
            "cdr3_len": len(regions.cdr3),
            "total_cdr": regions.total_cdr_length,
            "hallmarks": marks["vhh_hallmarks"],
            "likely_vhh": marks["likely_vhh"],
            "germline": call.name,
            "identity": call.identity,
            "confident": call.confident,
            "numbered_all": domain.sequence == seq,
            "warnings": len(domain.warnings),
        })

    vh = [r for r in rows if r["kind"] == "VH"]
    vhh = [r for r in rows if r["kind"] == "VHH"]

    # Figure 1: CDR3 length, the clearest structural difference between the two.
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    bins = np.arange(8, 23) - 0.5
    ax.hist([r["cdr3_len"] for r in vh], bins=bins, label="VH", color=BLUE,
            alpha=0.85, edgecolor="white", linewidth=0.8)
    ax.hist([r["cdr3_len"] for r in vhh], bins=bins, label="VHH", color=CORAL,
            alpha=0.85, edgecolor="white", linewidth=0.8)
    ax.set_xlabel("CDR3 length (IMGT, residues)")
    ax.set_ylabel("domains")
    ax.set_title("CDR3 length after IMGT numbering")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig1_cdr3_length.png", dpi=150)
    plt.close(fig)

    # Figure 2: hallmark count, which is what separates the two classes.
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    counts_vh = [sum(1 for r in vh if r["hallmarks"] == k) for k in range(5)]
    counts_vhh = [sum(1 for r in vhh if r["hallmarks"] == k) for k in range(5)]
    x = np.arange(5)
    ax.bar(x - 0.2, counts_vh, 0.38, label="VH", color=BLUE)
    ax.bar(x + 0.2, counts_vhh, 0.38, label="VHH", color=CORAL)
    ax.set_xticks(x)
    ax.set_xlabel("VHH hallmark residues present (IMGT 42, 49, 50, 52)")
    ax.set_ylabel("domains")
    ax.set_title("Hallmark count separates single-domain from conventional")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig2_hallmarks.png", dpi=150)
    plt.close(fig)

    # Figure 3: framework identity to the nearest panel germline.
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.scatter([r["identity"] for r in vh], [r["total_cdr"] for r in vh],
               s=34, color=BLUE, label="VH", edgecolor="white", linewidth=0.7)
    ax.scatter([r["identity"] for r in vhh], [r["total_cdr"] for r in vhh],
               s=34, color=TEAL, label="VHH", edgecolor="white", linewidth=0.7)
    ax.set_xlabel("framework identity to nearest germline in the panel")
    ax.set_ylabel("total CDR length (IMGT)")
    ax.set_title("Framework identity against combined CDR length")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig3_germline.png", dpi=150)
    plt.close(fig)

    correct = sum(1 for r in rows if r["likely_vhh"] == (r["kind"] == "VHH"))
    missed = [r["name"] for r in rows if r["kind"] == "VHH" and not r["likely_vhh"]]
    false_vhh = [r["name"] for r in rows if r["kind"] == "VH" and r["likely_vhh"]]
    results = {
        "panel_size": len(rows),
        "all_residues_numbered": all(r["numbered_all"] for r in rows),
        "domains_with_warnings": sum(1 for r in rows if r["warnings"]),
        "vhh_classification_accuracy": round(correct / len(rows), 4),
        "vhh_missed_because_humanised": len(missed),
        "vh_called_vhh": len(false_vhh),
        "median_cdr3_vh": float(np.median([r["cdr3_len"] for r in vh])),
        "median_cdr3_vhh": float(np.median([r["cdr3_len"] for r in vhh])),
        "mean_framework_identity": round(float(np.mean([r["identity"] for r in rows])), 4),
        "germline_calls_confident": sum(1 for r in rows if r["confident"]),
    }
    (ROOT / "results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
