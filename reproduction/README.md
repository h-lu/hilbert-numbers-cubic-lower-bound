# A cubic lower bound for nested limit cycles of planar polynomial vector fields

For each integer \(D\ge19\), Theorem 1 constructs one field of exact total degree \(D\) with at least \(2\lfloor(D+1)/20\rfloor^3\) nested hyperbolic limit cycles. Section 4 certifies at least 69 in degree 59 for specified \(\tau,\eta,\delta\), one regular bias and every sufficiently small positive perturbation.

## Build and replay

Extract the source archive and enter the directory named **cubic-nest**. The following commands work from that directory, or from the directory containing this README.

~~~sh
sha256sum -c SHA256SUMS
make paper.pdf
make check
make bundle
sha256sum -c SHA256SUMS
~~~

Use GNU Make 4.3 or later and pdfLaTeX with BibTeX. The document uses the AMS classes and fonts, Latin Modern, geometry, booktabs, PGF/TikZ, microtype and hyperref. The numerical checks use Python 3 with the two pinned packages in [verification/requirements.txt](verification/requirements.txt). With those packages available, the Makefile also regenerates a missing figure. Use `make -B figure` to force regeneration and `make clean` to remove the compiled PDF, TeX build directory, zip and manifest.

The tested versions are TeX Live 2025 (pdfTeX 1.40.28, BibTeX 0.99d), GNU Make 4.4.1, Python 3.14.4, SymPy 1.14.0, python-flint 0.9.0 and zlib 1.3.1. Byte-for-byte PDF reproduction also depends on the TeX fonts and packages. The manifest identifies the ten inputs to the source archive.

For a TeX-only build, put **paper.tex**, **references.bib**, **phase-figure.tex** and **Makefile** together and run `make paper.pdf`.

## Scope of the checks

* **Limiting phase.** The rational calculation checks the rescaling for three scales, the phase derivative, the polar equations and nine exact degrees. At \(d=36\), a Sturm count gives seven simple interior zeros of the limiting power sum on \([6,9]\). At \(d=24\), the figure generator isolates the four crossings, checks their ray labels and regenerates the vector drawing. The figure plots the limiting quadratic root and its normalized power sum. [Rational calculations](verification/rational.py) · [Figure generator](verification/figure.py)
* **Finite energy brackets.** For the specified \(\tau=10^{-8},\,\eta=10^{-32},\,\delta=10^{-800}\), rational rectangles isolate the six pencil roots at each of 24 inputs. Their circle gaps bound the smoothing error. Rational isolation of the 72 energy preimages gives 63 opposite-sign brackets within windows and six between windows. [Rational certificate](verification/rational.py)
* **Direct check at positive \(\delta\).** Write \(p(w)=P(1+w,t)\). On \(|1+w|^2=h\) form \(p^\sharp=(1+w)^6p((h-1-w)/(1+w))\) and \(K=p\,p^\sharp+\delta^2(1+w)^6\). The integral \(M_\delta\) is the real part of the sum of the enclosed residues of \(w^{36}p'p^\sharp\,dw/K\). At 7,000-bit precision the program isolates twelve simple denominator roots, classifies the six interior poles and checks (4.1) at all 72 energies. It orders those enclosures separately on each physical branch and tests every adjacent sign. [Complex-ball certificate](verification/positive_delta.py)

The computations certify signs of circle integrals. The regular-value argument chooses a common \(|\nu|<10^{-1000}\), and the first-return proof supplies an \(\varepsilon_0(\nu)>0\) for which all \(0<\varepsilon<\varepsilon_0(\nu)\) work. These choices are existential. The count of 69 is a lower bound.
