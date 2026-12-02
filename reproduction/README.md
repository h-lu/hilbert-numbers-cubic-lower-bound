# A cubic lower bound for Hilbert numbers via nested limit cycles

Haibo Lu, Mingkang Ni and Limeng Wu

This electronic supplement accompanies the paper. Theorem 1 gives at least $2\lfloor(D+1)/20\rfloor^3$ nested hyperbolic limit cycles in one field of exact degree $D$ for every integer $D\ge19$. Proposition 4 gives at least 69 in degree 59.

## Reproduce the certificate

Extract `cubic-nest-source.zip` and enter `cubic-nest/`. The following commands check the twelve source files, independently regenerate all disk centers, and verify the inequalities in the proof of Proposition 4. They use Python's standard library and run offline.

```sh
sha256sum -c SHA256SUMS
python3 -I -S -B -O verification/certificate.py --regenerate
```

Each row of `disks.tsv` identifies a pencil parameter $t=4^{3-j}s_i$, a scale $k$ and a quadratic-formula sign. The last two integers give the real and imaginary parts of a center in units of $10^{-60}$. The radius is $10^{-42}$. The deterministic starting center is \(r_k\) times the appropriate quadratic-formula root of (2.3) at \(\lambda=t/4^{3-k}\). For \(Q=10^{60}\), replace the modulus of the discriminant's square root by \(\lfloor Q\sqrt{|\Delta|}\rfloor/Q\), keeping the real or imaginary direction. Round both coordinates of the resulting scaled root to the nearest multiple of \(1/Q\), with ties to even. Apply six Newton steps for the sextic, rounding both coordinates after each step. With no arguments the program checks the supplied centers. With `--regenerate` it also computes them by rounded rational Newton iteration and compares the bytes. Rouché's inequality (4.2) certifies every disk directly. The program classifies all 144 pencil roots on the full energy band and includes the smoothing and bias allowances. The three integer margins printed in the paper are 121726, 121725 and 121724. [Disk data](verification/disks.tsv) · [Exact verifier](verification/certificate.py)

## Independent evaluations

Write $p(w)=P(1+w,t)$ and $w=z-1$. On $|1+w|^2=h$, real coefficients give $\overline{P(z,t)}=P(h/z,t)$. Define

$$
p^\sharp(w)=(1+w)^6p\!\left(\frac{h-1-w}{1+w}\right),\qquad K=p\,p^\sharp+\delta^2(1+w)^6.
$$

The residue theorem gives $M_\delta(h)$ as the real part of the sum of the enclosed residues of $w^{36}p'(w)p^\sharp(w)\,dw/K(w)$. At each of the 24 sampled $t$ the three energies are $h=1+\eta v_\ell$, where

$$
v_\ell=\cos\!\left(\frac{\arccos((2t-165)/155)+2\pi\ell}{3}\right),\qquad \ell=0,1,2.
$$

At 7000-bit precision the complex-ball calculation encloses each trigonometric preimage. It evaluates the cubic exactly at the dyadic endpoints, checks that the two values have opposite signs, and locates the enclosure strictly inside one monotonicity interval. At each energy it isolates all twelve simple poles of the regularized differential, classifies the six inside the circle and bounds the residue sum. All 72 signed margins pass (4.1). A separate SymPy calculation uses rational isolating rectangles and independently orders the energies. Both give 63 disjoint open brackets inside windows and six across gaps. The regular-value and first-return arguments supply one dyadic rational bias $|\nu|<10^{-1000}$ and all sufficiently small positive $\varepsilon$. The computations certify integral signs. [Complex-ball calculation](verification/positive_delta.py) · [Rational cross-check and degree tests](verification/rational.py)

## Build the paper and run all checks

With GNU Make 4.3 or later, pdfLaTeX, BibTeX and the two pinned Python packages installed, run

```sh
make paper.pdf check bundle
sha256sum -c SHA256SUMS
```

For a TeX-only build, place `Makefile`, `paper.tex`, `references.bib` and `phase-figure.tex` together and run `make paper.pdf`. The figure generator checks four crossings of the limiting phase by Sturm isolation and reproduces the vector graphic with `make -B figure`. The drawing uses the explicit limiting quadratic. [Figure generator](verification/figure.py) · [Python requirements](verification/requirements.txt)

Tested with TeX Live 2025 (pdfTeX 1.40.28, BibTeX 0.99d), GNU Make 4.4.1, Python 3.14.4, SymPy 1.14.0, python-flint 0.9.0 and zlib 1.3.1. Reproducing the PDF bytes uses the same TeX packages and fonts.
