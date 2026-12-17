# Porting to the JCAP template

The JCAP package (`jcap-template.zip`, TeX Live 2025 or newer, option `journal=jcap`) could not be downloaded in the environment where this source was prepared, so the manuscript is kept in the `article` class and split here for porting:

* `macros.tex`: the `\newcommand` lines for the preamble
* `body.tex`: Introduction to the appendices (`\input` the generated `../tab_*.tex` and `../figures/*.png`; keep their relative paths or move them next to the main file)
* `bibliography.tex`: the `thebibliography` environment (JCAP accepts it inline or as a `.bbl`)

## Steps
1. Download `jcap-template.zip` from https://jcap.sissa.it/site/author-template and start from its example file.
2. Front matter: title, author (`Vishal H. Thakur`), affiliation (Department, University/College, Address, City, Country are all required; one affiliation per entry), email, the abstract below (it must fit on page 1, no formulas or images; the current abstract contains a few inline symbols, remove them if the template flags it), and the keywords/arXiv-number fields the template defines.
3. Remove from our preamble: `geometry` (do not change margins), and any font/spacing settings.
4. Paste `macros.tex` into the preamble, `\input{body}` after the front matter, and `bibliography.tex` at the end.
5. Compile with `pdflatex`; check for overfull boxes (none remained in the article-class build).

## JCAP checklist (from the author guidelines, checked on this source)
done: lowercase `figure/table/section`, `eq./ref.` with dynamic `\ref`; unnumbered sections as `\paragraph`; all display equations numbered (`equation`, no `$$`, `eqnarray` or `gather`); every figure, table and citation referenced in the text; one work per bibliography item; software cited (`code`); italics for emphasis; tables with top and bottom rules.
to do before submission:
* every reference now has a verified title; adding the DOI of each is optional (INSPIRE export);
* add a persistent identifier (Zenodo DOI) for the code entry `code` after tagging the GitHub release;
* confirm the affiliation wording with the college (the template asks for a university; Fergusson College is an autonomous college in Pune);
* figures are 300 dpi PNG: check resolution and colour-blind-safe palettes (use markers/line styles in addition to colour);
* upload `.tex`, figures, `tab_*.tex` and the `.bbl` (or inline bibliography) in one archive with the main file in the root.

## Abstract (current)
A modulus that dominates the early universe erases any earlier baryon asymmetry, so the asymmetry must be produced in its decay. We show that when the modulus has a light axion partner this requirement is a dark-radiation problem. The width to the axion is fixed by the K\"ahler geometry, which caps the branching ratio of every visible decay chain, and the baryon number per decay needed for the observed asymmetry scales as the square root of $\Delta N_{\rm eff}$. The result is a budget: a visible fermion pair of mass $M$ can supply the asymmetry only if $M$ exceeds $10^{-3}$--$10^{-1}$ of the modulus mass, for a mass that depends on the modulus as a power law, whatever the matter K\"ahler metric. We derive the axion width in closed form for no-scale moduli and evaluate it exactly for the volume and fibre moduli of explicit Large Volume Scenario (LVS) vacua. Two supporting results make the argument independent of the source: a two-bath dilution law for pre-existing asymmetries, and a bound $F\lesssim4\times10^{10}$ GeV on axion-driven, sphaleron-mediated mechanisms that follows from kinetic energy alone. In LVS these leave baryon-violating modulus decay through a heavy higgsino or gaugino pair, with masses above about $10^4$ GeV, as the only decay route we find, and at TeV-scale supersymmetry it is closed. Affleck--Dine baryogenesis is under control only at small volume or with sequestered soft terms.
