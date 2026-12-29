# Mixed cubes and star tilings in Potts lattice gauge theory

This paper concerns events prescribed on finite sets of cubes in the even-torus limit. The sharp exponent applies uniformly in the activity. The leading factor counts star tilings. Statements about the finite-parameter pressure optimizer require the transition results cited in the text. The limiting entropy calculation does not establish another transition at finite parameter.

* [Paper](mixed-cubes.pdf) and [source](mixed-cubes.tex)
* Run `python check_rank.py --large` for the finite rank tests.
* Run `python check_facets.py` for the facet checks.
* Run `python check_bonus.py` for the switch and exact counting checks.
* Use Python 3.10 or later with assertions enabled. The JSON files record the numerical checks. The proofs in the paper establish the general statements.
* Run pdfLaTeX with shell escape disabled on `mixed-cubes.tex` until the references are stable. The figures are drawn in the source.

See the closing pages for citations, funding, interests and the disclosure of AI assistance.
