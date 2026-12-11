# Rational cycles of length nine and eleven for non-polynomial cubic and quartic maps

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25095316.svg)](https://doi.org/10.5281/zenodo.25095316)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25095316

## Abstract

We give a rational map of degree three over the rational numbers with a rational periodic point of exact period nine, and a rational map of degree four over the rational numbers with a rational periodic point of exact period eleven. Neither map is conjugate to a polynomial over the algebraic closure. The longest rational cycles recorded in Hutz's database of extreme examples for non-polynomial maps of degrees three and four have lengths eight and ten. Both new lengths equal 2d+3, where d is the degree. Hutz observed that no rational map of degree d at least two was known with a rational periodic point of larger exact period. In degree two the length seven is attained by an example of Benedetto, Chen, Hyde, Kovacheva and White. The proofs reduce coprimality and the absence of a totally ramified fixed point to computations modulo 13, 5 and 17.

## Files

- `rational-cycles-nine-and-eleven.tex`, `rational-cycles-nine-and-eleven.pdf`: the paper.
- `check_cycles.py`: exact check, Python 3 standard library only, of the degree of both maps, the two cycles, the absence of a totally ramified fixed point, and every reduction modulo 13, 5 and 17 used in the proofs; output in `CHECK.log`. Run it with `python3 check_cycles.py`.

The records are from B. Hutz, *Dynabase: a database of extreme examples in arithmetic dynamics*, arXiv:2611.26727, Table 4, and B. Hutz, *A genetic algorithm for generating extreme examples in arithmetic dynamics*, arXiv:2601.11482, Section 3.3.
