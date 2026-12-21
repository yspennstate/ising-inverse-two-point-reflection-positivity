# Reflection positivity of the inverse two-point function of the Ising model

Yitzchak Shmalo

The paper is [main.pdf](main.pdf); its LaTeX source is [main.tex](main.tex). It is archived on Zenodo at [doi:10.5281/zenodo.25483532](https://doi.org/10.5281/zenodo.25483532).

Let D be the inverse, in infinite volume, of the truncated two-point function of the nearest-neighbour ferromagnetic
Ising model on Z^d. We prove that -D(x, θy) is a positive semidefinite kernel on each side of every coordinate or
diagonal reflection plane, at every temperature. Consequently -D is nonnegative on the coordinate axes and on the
diagonals of the coordinate planes, and along these rays it is the moment sequence of a positive measure on [0,1].
When one spin is predicted linearly from all the others, the coefficients on the 2d coordinate half-axes have sum at
most one, and in the plus state the coefficient of a nearest neighbour is strictly less than 1/(2d). At the critical
point of the cubic lattice this coefficient lies strictly between 1/8 and 1/6.

## Programs

- `certificate.py` checks the certificate used for the lower bound 1/8 in exact rational arithmetic.
- `finite_boxes.py` computes both sides of the reflection and bond inequalities in small boxes, and K on an infinite
  cylinder. These computations illustrate the theorems; the proofs do not use them.

Both run with Python 3 and NumPy: `python certificate.py`, `python finite_boxes.py`.
