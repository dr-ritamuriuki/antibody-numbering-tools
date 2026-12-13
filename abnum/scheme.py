"""IMGT numbering of VH / VHH domains by transfer from a numbered reference.

The approach is deliberately simple and inspectable: one reference domain carries
IMGT numbers for every position, a query is aligned to it, and numbers are copied
across the alignment. Residues the query has and the reference does not become
IMGT insertion codes.

What this is not: a hidden Markov model over the whole germline repertoire. For a
single-domain VHH the reference-transfer approach is adequate and its failure mode
is visible (low identity, reported as a warning) rather than silent.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .align import align_global

# A human IGHV3-23 / J germline-derived VH domain used as the numbering reference.
# IMGT positions 1-128; the gaps IMGT leaves in a 3-23 domain are listed in
# REF_MISSING so the position list and the sequence stay in step.
REFERENCE_SEGMENTS: dict[str, tuple[str, tuple[int, int]]] = {
    # segment sequence, IMGT span (inclusive)
    "FR1": ("EVQLLESGGGLVQPGGSLRLSCAAS", (1, 26)),
    "CDR1": ("GFTFSSYA", (27, 38)),
    "FR2": ("MSWVRQAPGKGLEWVSA", (39, 55)),
    "CDR2": ("ISGSGGST", (56, 65)),
    "FR3": ("YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC", (66, 104)),
    "CDR3": ("AKDRGYSSGWFDY", (105, 117)),
    "FR4": ("WGQGTLVTVSS", (118, 128)),
}

REFERENCE = "".join(seq for seq, _ in REFERENCE_SEGMENTS.values())

# Where IMGT leaves a span unfilled, the deletion is centred in the span, which is
# the convention for the CDR loops. FR1 and FR3 each carry one gap at the position
# IMGT uses for V domains of this family.
FIXED_GAPS: dict[str, tuple[int, ...]] = {"FR1": (10,), "FR3": (73,)}


def _segment_positions(seq: str, span: tuple[int, int],
                       fixed: tuple[int, ...] = ()) -> list[int]:
    """IMGT positions a segment occupies inside its span.

    A segment shorter than its span leaves the span's middle empty, which is how
    IMGT shortens a loop. Framework gaps are given explicitly instead.
    """
    lo, hi = span
    slots = list(range(lo, hi + 1))
    missing = len(slots) - len(seq)
    if missing < 0:
        raise ValueError(f"segment of {len(seq)} does not fit span {span}")
    if missing == 0:
        return slots
    if fixed:
        if len(fixed) != missing:
            raise ValueError(f"span {span} needs {missing} gaps, {len(fixed)} given")
        return [p for p in slots if p not in set(fixed)]
    # Centre the deletion.
    start = lo + (len(slots) - missing + 1) // 2
    drop = set(range(start, start + missing))
    return [p for p in slots if p not in drop]


def _reference_positions() -> list[int]:
    """IMGT position for each residue of REFERENCE."""
    out: list[int] = []
    for name, (seq, span) in REFERENCE_SEGMENTS.items():
        out.extend(_segment_positions(seq, span, FIXED_GAPS.get(name, ())))
    if len(out) != len(REFERENCE):
        raise RuntimeError("reference numbering does not cover the reference sequence")
    return out


REFERENCE_POSITIONS = _reference_positions()

# IMGT region boundaries (inclusive), the standard delimitation.
IMGT_REGIONS: dict[str, tuple[int, int]] = {
    "FR1": (1, 26),
    "CDR1": (27, 38),
    "FR2": (39, 55),
    "CDR2": (56, 65),
    "FR3": (66, 104),
    "CDR3": (105, 117),
    "FR4": (118, 128),
}


@dataclass
class NumberedResidue:
    """One residue with its IMGT position and insertion code."""

    aa: str
    position: int
    insertion: str = ""

    @property
    def label(self) -> str:
        return f"{self.position}{self.insertion}"


@dataclass
class NumberedDomain:
    """A numbered domain plus the diagnostics needed to judge whether to trust it."""

    residues: list[NumberedResidue]
    identity: float
    score: int
    warnings: list[str] = field(default_factory=list)

    @property
    def sequence(self) -> str:
        return "".join(r.aa for r in self.residues)

    def position_map(self) -> dict[str, str]:
        return {r.label: r.aa for r in self.residues}

    def at(self, position: int) -> str | None:
        """The residue at an IMGT position, ignoring insertion codes."""
        for r in self.residues:
            if r.position == position and not r.insertion:
                return r.aa
        return None


_INSERTION_LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def number_sequence(seq: str) -> NumberedDomain:
    """Assign IMGT numbers to a VH or VHH amino-acid sequence.

    Insertions relative to the reference take the position of the preceding
    reference residue with a letter suffix, which is where IMGT places the extra
    residues of a long CDR3.
    """
    seq = seq.strip().upper().replace(" ", "")
    if not seq:
        raise ValueError("empty sequence")
    bad = set(seq) - set("ACDEFGHIKLMNPQRSTVWYXBZ")
    if bad:
        raise ValueError(f"sequence contains non-amino-acid characters: {sorted(bad)}")

    aq, ar, score = align_global(seq, REFERENCE)

    residues: list[NumberedResidue] = []
    ref_idx = 0          # index into REFERENCE / REFERENCE_POSITIONS
    matched = 0
    identical = 0
    last_position = 0
    insert_run = 0

    for q_aa, r_aa in zip(aq, ar):
        if r_aa != "-":
            position = REFERENCE_POSITIONS[ref_idx]
            ref_idx += 1
            if q_aa != "-":
                residues.append(NumberedResidue(q_aa, position))
                matched += 1
                if q_aa == r_aa:
                    identical += 1
                last_position = position
                insert_run = 0
        else:
            if q_aa != "-":
                if insert_run >= len(_INSERTION_LETTERS):
                    raise ValueError("more insertions at one position than IMGT codes allow")
                letter = _INSERTION_LETTERS[insert_run]
                residues.append(NumberedResidue(q_aa, last_position or 1, letter))
                insert_run += 1

    identity = identical / matched if matched else 0.0

    warnings: list[str] = []
    if identity < 0.50:
        warnings.append(
            f"identity to the numbering reference is {identity:.0%}; the assignment "
            "may not be reliable for this sequence"
        )
    if len(seq) < 100:
        warnings.append(f"sequence is {len(seq)} residues, shorter than a complete V domain")
    cys = [r for r in residues if r.aa == "C" and r.position in (23, 104)]
    if len(cys) < 2:
        warnings.append(
            "the conserved cysteines at IMGT 23 and 104 were not both found, which "
            "usually means the domain boundaries are wrong"
        )

    return NumberedDomain(residues=residues, identity=identity, score=score,
                          warnings=warnings)
