# antibody-numbering-tools

IMGT numbering, region delimitation and germline assignment for VH and VHH domains,
with every step auditable in this repository.

Numbering an antibody domain is the step everything downstream depends on. A
developability screen that weights a liability by whether it falls in a CDR, a
humanness score computed over framework positions, a comparison of CDR3 lengths
across a campaign — each of these is only as good as the position assignment
underneath it. This package does that assignment by a method you can read.

## How it works

A reference VH domain carries an IMGT position for every residue. A query is
aligned to it with a global affine-gap alignment, and positions are transferred
across the alignment. Residues the query has and the reference does not become
IMGT insertion codes, which is where the extra residues of a long CDR3 go.

The reference is defined by its seven segments with their IMGT spans, so the gap
placement is derived rather than hard-coded:

| Segment | IMGT span | Reference length | Gaps |
|---|---|---|---|
| FR1 | 1–26 | 25 | 1, at position 10 |
| CDR1 | 27–38 | 8 | 4, centred |
| FR2 | 39–55 | 17 | 0 |
| CDR2 | 56–65 | 8 | 2, centred |
| FR3 | 66–104 | 38 | 1, at position 73 |
| CDR3 | 105–117 | 13 | 0 |
| FR4 | 118–128 | 11 | 0 |

The test suite checks the assignment against the landmarks that must hold for any
correctly numbered V domain: the conserved cysteines at IMGT 23 and 104 and the
conserved tryptophan at 41. Those tests are the reason to trust the output, and
they are what caught the gap placement being wrong on the first attempt.

**What this is not.** It is not a hidden Markov model over the full germline
repertoire. For single-domain VHH the reference-transfer approach is adequate, and
when it is not, the failure is visible: identity to the reference is reported, and
an identity below 50% raises a warning rather than returning a confident wrong
answer.

## What it gives you

- **IMGT numbering** with insertion codes, and a warning when the assignment is
  not trustworthy.
- **Regions in two schemes.** IMGT and Kabat disagree about where a loop begins.
  Rather than renumbering, the Kabat boundaries are expressed in IMGT positions,
  so one numbering stays in play and the disagreement is explicit. Both
  delimitations tile the domain exactly, which the tests assert.
- **Total CDR length**, one of the five TAP developability guidelines.
- **Nearest germline** from a small explicit panel, with the identity and the
  margin over the runner-up, and a `confident` flag that is false when no family
  clearly wins.
- **VHH hallmark detection** at IMGT 42, 49, 50 and 52 — the FR2 substitutions
  that let the domain stay soluble without a light chain, and the ones
  humanisation has to negotiate.

## Install and run

```bash
make install
make test        # 27 tests
make figures     # regenerates every figure and results.json
```

```python
from abnum import describe

out = describe("QVQLVESGGGLVQAGGSLRLSCAAS...")
print(out["imgt"]["cdr3"], out["hallmarks"]["vhh_hallmarks"])
```

From the command line:

```bash
abnum number panel.fasta --out numbering.json
abnum positions QVQLVESGGG...        # one position/residue pair per line
```

## Results on a generated panel

`scripts/make_figures.py` builds 120 domains, half conventional VH and half
camelid VHH, and numbers all of them. The VHH arm is deliberately not uniform: it
mixes fully hallmarked frameworks with partially and fully humanised ones, in
roughly the proportions a humanisation campaign leaves behind. Without that, the
classification figure would be a tautology rather than a measurement.

| | |
|---|---|
| Domains numbered with every residue placed | 120 / 120 |
| Domains raising a warning | 0 |
| VHH identified from hallmarks alone | 85% accuracy |
| VHH missed because they were humanised | 18 |
| VH wrongly called VHH | 0 |
| Median CDR3 length, VH / VHH | 11 / 16 |
| Mean framework identity to nearest germline | 0.97 |

Two things in that table are worth more than the headline. Every miss is a
humanised VHH, and no conventional VH is ever called VHH — the hallmark count is a
one-sided test, which is the correct behaviour for it. And only 42 of 120 germline
calls clear the confidence threshold, because the human families in the panel are
too similar to each other to separate on framework identity alone. That is a real
limitation of a small panel, reported rather than hidden.

![CDR3 length](figures/fig1_cdr3_length.png)
![Hallmark count](figures/fig2_hallmarks.png)
![Germline identity](figures/fig3_germline.png)

## Limitations

- The panel data are simulated and labelled as such. The figures measure the
  behaviour of the numbering under a stated generative model, not performance on
  a particular repertoire.
- The germline panel holds four families. Confident assignment across the real
  repertoire needs the full set of germline sequences.
- Only IMGT and Kabat delimitations are implemented. Chothia and Martin are not.
- The reference is a VH domain. Numbering VL, TCR or non-immunoglobulin folds with
  it will produce a low-identity warning, which is the intended response.

## Licence

MIT. Author: Rita Muriuki ([ORCID 0009-0006-6752-0715](https://orcid.org/0009-0006-6752-0715)).
