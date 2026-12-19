# Rossby triads on cubic ratio curves and beyond

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, equal contributions (50% each). 19 December 2026. Partial solution to [PC-90369](https://github.com/OpenRSI-Foundation/physics-commons/issues/3311).

[Eleven-page paper](proof.pdf) · [Source](submission/proof.md) · [Checks](check_output.txt) · [Log](log.md) · [68 selected technical events](trace/actions.jsonl)

We prove a cubic bound on every fixed irreducible cubic in the ratio plane, and power 1+epsilon on fixed positive-genus curves of any degree. We also characterize quartic divergence on any given rational parametrization. Any counterexample sequence confined to an algebraic curve would yield a polynomial Pell-orbit witness, potentially beyond the [old verifier](https://github.com/DelicateNorman/rossby-quartic-bound/blob/42df087982ebfa948dfa08e80253bb19a7d8ff88/orbit.py) degree cap. No uniform bound as the curve varies, and no such counterexample, is claimed.

## Reproduction

Expert verification. Run from the repository root with Python 3.12.3, assertions enabled and SymPy 1.14.0 (the independent cross-check needs only Python).

~~~sh
python3 -I -B submission/contact.py
python3 -I -B submission/independent.py
python3 -I -B submission/base.py
python3 -I -B submission/family.py
python3 -I -B submission/family.py submission/ellipse.json
~~~

- [Contact certificate](submission/contact.py): enumerates the budget in (6) and regenerates the five discriminants by exact series multiplication. Tests every residue and the leading coefficient in §8.
- [Independent arithmetic](submission/independent.py): tests all rational-root candidates for the five stripped factors. Also solves the contact equations independently by rational linear systems at 54 parameters per case; these samples check the implementation, not the general identity.
- [Base points](submission/base.py): checks completeness on both axes, both singular-endpoint obstructions in §5 and the special cases in §7.
- [Family test](submission/family.py): implements (12). Supply three integer coefficient lists for X,Y,Z, each in descending powers of the first variable with equal degree and no common homogeneous factor. For instance [ellipse.json](submission/ellipse.json) denotes [m²-2mn-2n² : -m²-4mn+2n² : m²+2n²]. Output lists eligible low-degree zeros, their degrees and multiplicities, whether either side is positive, and excess 4rm-3d. Only positive excess on an accessible side implies divergence. The result concerns the rational image of the supplied parametrization; a non-birational input may miss rational points. The built-in strict-excess control is synthetic, not a found family.

Build with Pandoc and pdfLaTeX:

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily:newtxtext
~~~

Sources in the paper include [the earlier proof](https://github.com/DelicateNorman/rossby-quartic-bound/blob/42df087982ebfa948dfa08e80253bb19a7d8ff88/proof.md) and [McKinnon–Roth](https://arxiv.org/pdf/1306.2976v2) on approximation. OpenAI Codex (gpt-6.3-astra xhigh) assisted the research, calculations, checks and writing. The selected UTC events are redacted call summaries and excerpts, not a complete transcript. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). References retain their own terms.
