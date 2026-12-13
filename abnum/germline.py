"""Nearest-germline assignment and VHH hallmark detection.

The germline panel is small and explicit. A large repertoire search is a different
tool; what is wanted here is a defensible answer to two questions a developability
review asks early: how human does the framework look, and is this a true
single-domain VHH or a VH that has lost its partner.
"""
from __future__ import annotations

from dataclasses import dataclass

from .regions import extract_regions
from .scheme import NumberedDomain, number_sequence

# Framework consensus sequences, CDRs removed, for a handful of reference families.
# Framework consensus sequences (FR1 + FR2 + FR3, IMGT delimitation) for a handful
# of reference families. The three segments are concatenated in the same order the
# extractor produces them, so identity is computed position by position against a
# string of the same length rather than across a shifted frame.
GERMLINE_PANEL: dict[str, str] = {
    "IGHV3-23 (human)": (
        "EVQLLESGGGLVQPGGSLRLSCAAS"
        "MSWVRQAPGKGLEWVSA"
        "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC"
    ),
    "IGHV3-66 (human)": (
        "EVQLVESGGGLVQPGGSLRLSCAAS"
        "MHWVRQAPGKGLEWVSA"
        "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC"
    ),
    "IGHV1-69 (human)": (
        "QVQLVQSGAEVKKPGSSVKVSCKAS"
        "MHWVRQAPGQGLEWMGG"
        "QYAQKFQGRVTITADESTSTAYMELSSLRSEDTAVYYC"
    ),
    "IGHV3-3 (camelid VHH)": (
        "QVQLVESGGGLVQAGGSLRLSCAAS"
        "MGWFRQAPGKEREFVSA"
        "YYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYC"
    ),
}

# The four VHH hallmark positions in IMGT numbering (FR2). In a conventional VH
# these are V42, G49, L50, W52; the VHH substitutions are what let the domain stay
# soluble without a light chain, and they are also what humanisation must negotiate.
HALLMARKS: dict[int, tuple[str, set[str]]] = {
    42: ("V", {"F", "Y"}),
    49: ("G", {"E", "Q"}),
    50: ("L", {"R", "C"}),
    52: ("W", {"G", "F", "L", "S"}),
}


@dataclass
class GermlineCall:
    """Nearest germline, the identity behind it, and the margin over the runner-up."""

    name: str
    identity: float
    runner_up: str
    margin: float
    all_identities: dict[str, float]

    @property
    def confident(self) -> bool:
        """A call is only reported as confident when one family clearly wins."""
        return self.identity >= 0.60 and self.margin >= 0.05


def _identity(a: str, b: str) -> float:
    if not a or not b:
        return 0.0
    n = min(len(a), len(b))
    same = sum(1 for i in range(n) if a[i] == b[i])
    return same / max(len(a), len(b))


def assign_germline(domain: NumberedDomain) -> GermlineCall:
    """Compare the query's framework to each panel member and rank the matches."""
    regions = extract_regions(domain)
    framework = regions.fr1 + regions.fr2 + regions.fr3

    scores = {name: _identity(framework, ref) for name, ref in GERMLINE_PANEL.items()}
    ranked = sorted(scores.items(), key=lambda kv: kv[1], reverse=True)
    best, best_id = ranked[0]
    second, second_id = ranked[1] if len(ranked) > 1 else ("", 0.0)
    return GermlineCall(
        name=best,
        identity=best_id,
        runner_up=second,
        margin=best_id - second_id,
        all_identities=scores,
    )


def hallmark_report(domain: NumberedDomain) -> dict[str, object]:
    """Which VHH hallmark positions carry a camelid residue, and which do not."""
    found: dict[str, str] = {}
    vhh_like = 0
    for pos, (vh_residue, vhh_residues) in HALLMARKS.items():
        aa = domain.at(pos)
        if aa is None:
            found[str(pos)] = "-"
            continue
        found[str(pos)] = aa
        if aa in vhh_residues:
            vhh_like += 1
        elif aa != vh_residue:
            # Neither the VH nor a canonical VHH residue: worth reporting as neither.
            pass
    return {
        "residues": found,
        "vhh_hallmarks": vhh_like,
        "likely_vhh": vhh_like >= 2,
    }


def describe(seq: str) -> dict[str, object]:
    """Number a sequence and return numbering, regions, germline and hallmarks."""
    domain = number_sequence(seq)
    imgt = extract_regions(domain, "imgt")
    kabat = extract_regions(domain, "kabat")
    call = assign_germline(domain)
    return {
        "length": len(domain.sequence),
        "identity_to_reference": round(domain.identity, 4),
        "warnings": domain.warnings,
        "imgt": {
            "cdr1": imgt.cdr1,
            "cdr2": imgt.cdr2,
            "cdr3": imgt.cdr3,
            "total_cdr_length": imgt.total_cdr_length,
        },
        "kabat": {"cdr1": kabat.cdr1, "cdr2": kabat.cdr2, "cdr3": kabat.cdr3},
        "germline": {
            "nearest": call.name,
            "identity": round(call.identity, 4),
            "margin": round(call.margin, 4),
            "confident": call.confident,
        },
        "hallmarks": hallmark_report(domain),
    }
