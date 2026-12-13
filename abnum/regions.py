"""Region delimitation (IMGT and Kabat) from an IMGT-numbered domain."""
from __future__ import annotations

from dataclasses import dataclass

from .scheme import IMGT_REGIONS, NumberedDomain

# Kabat CDR boundaries expressed in IMGT positions. Kabat and IMGT disagree about
# where a loop starts and ends; stating the mapping here, rather than renumbering,
# keeps one numbering in play and makes the disagreement explicit.
KABAT_IN_IMGT: dict[str, tuple[int, int]] = {
    "CDR1": (27, 40),
    "CDR2": (56, 69),
    "CDR3": (105, 117),
}


@dataclass
class Regions:
    """The six framework and CDR segments of a domain, as sequences."""

    fr1: str
    cdr1: str
    fr2: str
    cdr2: str
    fr3: str
    cdr3: str
    fr4: str

    @property
    def cdrs(self) -> dict[str, str]:
        return {"CDR1": self.cdr1, "CDR2": self.cdr2, "CDR3": self.cdr3}

    @property
    def frameworks(self) -> dict[str, str]:
        return {"FR1": self.fr1, "FR2": self.fr2, "FR3": self.fr3, "FR4": self.fr4}

    @property
    def total_cdr_length(self) -> int:
        """Combined CDR length: one of the five TAP developability guidelines."""
        return len(self.cdr1) + len(self.cdr2) + len(self.cdr3)


def _slice(domain: NumberedDomain, lo: int, hi: int) -> str:
    return "".join(r.aa for r in domain.residues if lo <= r.position <= hi)


def extract_regions(domain: NumberedDomain, scheme: str = "imgt") -> Regions:
    """Split a numbered domain into frameworks and CDRs.

    scheme is 'imgt' or 'kabat'; the frameworks adjust to match whichever CDR
    definition was asked for, so the seven segments always tile the domain.
    """
    scheme = scheme.lower()
    if scheme not in {"imgt", "kabat"}:
        raise ValueError("scheme must be 'imgt' or 'kabat'")

    if scheme == "imgt":
        bounds = {k: v for k, v in IMGT_REGIONS.items()}
    else:
        c1, c2, c3 = KABAT_IN_IMGT["CDR1"], KABAT_IN_IMGT["CDR2"], KABAT_IN_IMGT["CDR3"]
        bounds = {
            "FR1": (1, c1[0] - 1),
            "CDR1": c1,
            "FR2": (c1[1] + 1, c2[0] - 1),
            "CDR2": c2,
            "FR3": (c2[1] + 1, c3[0] - 1),
            "CDR3": c3,
            "FR4": (c3[1] + 1, 128),
        }

    return Regions(
        fr1=_slice(domain, *bounds["FR1"]),
        cdr1=_slice(domain, *bounds["CDR1"]),
        fr2=_slice(domain, *bounds["FR2"]),
        cdr2=_slice(domain, *bounds["CDR2"]),
        fr3=_slice(domain, *bounds["FR3"]),
        cdr3=_slice(domain, *bounds["CDR3"]),
        fr4=_slice(domain, *bounds["FR4"]),
    )


def cdr_positions(domain: NumberedDomain, cdr: str = "CDR3") -> list[str]:
    """IMGT labels, insertion codes included, of the residues in one CDR."""
    lo, hi = IMGT_REGIONS[cdr.upper()]
    return [r.label for r in domain.residues if lo <= r.position <= hi]
