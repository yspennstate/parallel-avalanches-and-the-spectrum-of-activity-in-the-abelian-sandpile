# Parallel avalanches and the spectrum of activity in the Abelian sandpile

DOI: [10.5281/zenodo.25173035](https://doi.org/10.5281/zenodo.25173035)

Yitzchak Shmalo, December 2026.

Paper: [parallel-avalanches-sandpile.pdf](parallel-avalanches-sandpile.pdf) (145 pages), source [parallel-avalanches-sandpile.tex](parallel-avalanches-sandpile.tex). The proofs have not yet been independently refereed.

## Model and conclusions

Start with a uniform recurrent pile on a wired box of side $L$. Add a grain at an independent uniform site after each stabilization. Record one zero for the addition followed by each count of sites firing simultaneously. For this stationary process $Y$, is $f_Y(\omega)$ uniformly comparable to $A_L/|\omega|$ along every sequence with $|\omega|\to0$ and $L^2|\omega|\to\infty$, with a single positive amplitude per box?

| Record or estimate | Conclusion in the paper | Location in the PDF |
| --- | --- | --- |
| Actual parallel counts, $d\ge5$ | All positive amplitudes excluded by the argument of Corollary 33. | Corollary 33 |
| Actual parallel counts, all $d\ge2$ | All bounded and subpower amplitudes excluded. For $d=2$ a comparison would require $A_L\ge L^{1/48-o(1)}$. | Theorem 66, Corollary 88 |
| Actual parallel counts, $d=3$ | A comparison would require $A_L\ge L^{8/5-o(1)}$. | Theorem 69, p. 107 |
| Actual parallel counts, $d=4$ | A comparison would require $A_L\ge L^4(\log L)^{-11/2-o(1)}$. | Theorem 67, p. 103 |
| Serial counts, parallel within each wave, $d\ge2$ | All positive amplitudes excluded, both for stationary counts and the power of a single concatenated pulse. | Theorems 72–73, pp. 111–113 |
| Number $K$ of waves at a seed | The three-dimensional upper tail is $C_\epsilon k^{-1-1/q+\epsilon}$ with $q=\max(1/2,\beta-1)\le2/3$. In four dimensions it is $C\exp(-ck^{2/23})$. The bounds extend to infinite volume. | Theorems 75, 79 and 81, pp. 116–132 |
| Overlapping waves in $d=4$ | A comparison forces waves with more than $L^\epsilon$ failures of the local test (29.3) to account for asymptotically all the power on a suitable octave, for every $0<\epsilon<1/4$. | Corollaries 84–85, pp. 137–138 |
| Two-wave examples | A positive fraction of sites can fire earlier by order $L$. In another family both waves have a positive density of failed tests. | Propositions 86–87, pp. 139–141 |

Here $\beta$ denotes the three-dimensional loop-erased walk growth exponent. The lower bounds on $A_L$ are necessary conditions. No power law in low dimensions follows from them. The one-drive pulse, serial record, lifetime response and work at addition times are separate observables.

## Reproduction

Build parallel-avalanches-sandpile.tex with three passes of pdflatex. The references are embedded. Run each accompanying Python script with assertions enabled. The corresponding text file contains the recorded output.

| Script | Requirements | Check |
| --- | --- | --- |
| finite_checks.py | NumPy and SciPy | Burning, Green identities, finite spectra and schedules on two planar boxes |
| path_check.py | Python 3 | Ordinary and reordered marked paths, 6,279,641 pairs |
| cycle_check.py | SymPy | Exact cycle contributions, 37,835 recurrent configurations on a degree-six box |
| advance_check.py | NumPy | Exact firing times and identical odometers for the four-dimensional examples |
| many_check.py | NumPy | The failure sets in two different four-dimensional boxes |

These are finite checks. They cannot establish a limiting exponent. See [RESEARCH_NOTES.md](RESEARCH_NOTES.md) for the main steps, limitations and remaining analytical targets.
