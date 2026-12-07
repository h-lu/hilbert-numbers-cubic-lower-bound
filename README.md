# A Cubic Lower Bound for Hilbert Numbers via Nested Limit Cycles

**Haibo Lu, Mingkang Ni, and Limeng Wu** · Preprint, 2 December 2026

**Version 1.1.0** · Revised context, literature comparisons, and reproducibility notes.

[Read the paper (PDF)](paper.pdf) · [Reproduction code and TeX source](reproduction/) · [Recorded verification output](verification-results/make-check.txt) · [Zenodo DOI](https://doi.org/10.5281/zenodo.24739143)

This paper concerns the **Hilbert numbers** of **real planar polynomial vector fields** in the second part of **Hilbert's sixteenth problem**. It gives a cubic lower bound using **nested hyperbolic limit cycles** bifurcating simultaneously from one regular period annulus.

## Main result

For every integer $D\ge 19$, there is a real planar polynomial vector field of **exact total degree $D$** with rational coefficients and at least

$$
2\left\lfloor\frac{D+1}{20}\right\rfloor^3
$$

distinct hyperbolic limit cycles in one nest about the origin. In particular the Hilbert-number lower bound has cubic growth, asymptotic to $D^3/4000$. This is a lower bound, not a claim that it is optimal or that it is numerically larger than previous bounds at every fixed degree.

The proof finds $n$ input windows with different dominant conjugate root pairs, at least $2n$ simple zeros per window by a phase calculation, and $n$ radial Chebyshev branches that traverse all the windows. Here $n=\lfloor(D+1)/20\rfloor$. The Chebyshev polynomial is substituted into an affine parameter of the pencil, not into the full planar vector field, keeping the degree cost additive.

## Degree-59 example

The paper gives **at least 69** nested hyperbolic limit cycles in degree 59. Its two checks cover 24 pencil inputs on three radial branches (72 sampled energies), giving 63 sign brackets inside the windows and six across the gaps. The fixed values are $\tau=10^{-8}$, $\eta=10^{-32}$, and $\delta=10^{-800}$. The common bias $\nu$ and sufficiently small positive perturbation $\varepsilon$ are chosen by existence. The code certifies signs of the first-order return terms, not numerical integrations of 69 trajectories. See Proposition 4 of the paper.

## Reproduce the checks and figure

From the repository root, using Python 3 and GNU Make:

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r reproduction/verification/requirements.txt
make -C reproduction check
~~~

- [verification/rational.py](reproduction/verification/rational.py) uses exact rational arithmetic for the scaling identities, root isolation and sign brackets.
- [verification/positive_delta.py](reproduction/verification/positive_delta.py) independently checks the fixed positive regularization by complex-ball arithmetic.
- [verification/figure.py](reproduction/verification/figure.py) regenerates and verifies the plotted limiting phase diagram.

To rebuild the PDF, install pdfLaTeX, BibTeX and standard TeX Live packages (AMS, Latin Modern, geometry, booktabs, PGF/TikZ, microtype and hyperref), then run:

~~~sh
make -C reproduction paper.pdf
sha256sum -c SHA256SUMS
~~~

The [reproduction notes](reproduction/README.md) give tested software versions and describe what the numerical certificates do and do not prove.

**Citation:** Haibo Lu, Mingkang Ni, and Limeng Wu, *A Cubic Lower Bound for Hilbert Numbers via Nested Limit Cycles*, preprint, 2026.
