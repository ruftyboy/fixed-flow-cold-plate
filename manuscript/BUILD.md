# Editable scientific manuscript

The entry file is `paper.tex`. Its six inputs and two ready-to-use vector figures are included. Keep this folder together. The typesetting process does not execute the verifier, fetch numerical data or need a private library.

Build with a complete local LaTeX distribution, including standard AMS, geometry, mathtools, booktabs, xcolor, graphicx, fancyhdr, microtype and hyperref packages. Use XeLaTeX twice, or until references stabilize.

~~~text
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
~~~

The supplied draft was compiled with the locally cached standard TeX bundle under Tectonic 0.17.0 in offline untrusted mode.

~~~text
tectonic -C --untrusted paper.tex
~~~

The cache must already contain the necessary packages and fonts.
Metadata, timestamps and page breaks can vary across engines or font releases.

The figures are vector PDFs drawn from the model and the certified step values. Each figure is included as a ready-to-use input. The supplied 29-page PDF, complete witness stream, transcript, all 56 bounds and checking programs are in the sibling `verification` directory of the full repository. A separate copy of that entire directory is available as the verification archive. No TeX installation is needed to read the PDF or run the checks.

OpenAI ChatGPT and Codex contributed to the mathematics, computation and writing. This working paper has no human byline and has not undergone external peer review. The later simulation discrepancy is described in Section 11. See LICENSE.md for reuse and attribution.
