# PC-90232 · Sharp prediction exponent for a graded grid

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2370) · [Proof PDF](proof.pdf) · [Full text and references](submission/proof.md) · [Log](log.md) · [Selected UTC technical actions, outputs and drafts](trace/actions.jsonl)

**Partial result.** Let K ≥ 2 be any fixed exponent bounding plus-boundary mixing by nᴷ for all sufficiently large squares at a sufficiently low fixed positive temperature. One translation-equivariant iid construction starts at arbitrarily high plus density and approaches both phases along deterministic subsequences. Its supremal prediction exponent is exactly K/(2K−2); no iid recoding attains the endpoint. This improves our previous two-stage family. It does not resolve existence of a different law with inverse-radius prediction error.

The proof localizes the disturbance of a large square up to the erasure time of a smaller one. A hierarchy of holes then fits inside each frame. Counting halos gives a lower bound, which two distant observation windows turn into a restriction on arbitrary recodings. No quadratic mixing bound is assumed.

### Optional finite checks

Python 3.12.3, standard library, assertions enabled:

```sh
python3 -IBS submission/frame.py
python3 -BS submission/direct.py
```

[Output](check_output.txt). The first counts dyadic tiles by interval projection and inclusion-exclusion, checks side and area inequalities and tests (6) after clearing exponents. The second enumerates actual squares by their coordinates for 216 small cases with reduced margins, also testing a one-site change. These diagnostics check geometry only. All infinite-volume statements and estimates for general scales are analytic.

Rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code, checks and exposition. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
