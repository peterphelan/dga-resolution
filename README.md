# DGA Structures on Minimal Free Resolutions of Binomial Edge Ideals

This repository contains the code for the computations in my PhD thesis, *DGA Structures on Minimal Free Resolutions of Binomial Edge Ideals* (Peter Phelan, University of Galway, 2025, supervised by Dr. Emil Sköldberg). It works with the following ideals arising from the complete graph K_n:

- the initial ideal in(J_{K_n}) (Chapter 4), where it computes the DGA product using algebraic Morse theory in Theorem 4.7;
- the binomial edge ideal J_{K_n} (Chapter 5), where it finds every product permitted by the multigrading and the Leibniz rule, and uses associativity to determine whether a DGA structure exists.

Running the scripts below repeats every computation the thesis relies on and verifies each result against the statement in the thesis.

## Setup

You need Python 3.11 to 3.14 and git.

```
git clone https://github.com/peterphelan/dga-resolution.git
python -m venv .venv
source .venv/bin/activate        # on Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

The only dependency is `passagemath-singular`, which provides SageMath's interface to Singular for the Groebner basis computations. If you already have SageMath installed, you can skip the `pip install` and run the scripts with `sage -python` instead of `python`.

## Reproducing the thesis

Each script prints its computations and compares the results with the thesis.

| Thesis | Command |
|---|---|
| Lemma 4.1, Theorem 4.7 and the example after it | `python scripts/theorem_4_7.py` |
| Lemma 5.1, Lemmas 5.3 to 5.8 | `python scripts/lemmas_5_3_to_5_8.py` |
| Theorem 5.2 (and so Theorem 5.9) | `python scripts/theorem_5_2.py` |
| Theorem 5.10 | `python scripts/theorem_5_10.py` |
| The solution (5.11) and the products in Chapter 6 | `python scripts/conclusion.py` |

What each one does:

- `theorem_4_7.py` checks d² = 0 on the resolution of in(J_{K_n}), prints the products of degree 1 generators on K_4 listed at the end of Section 4.2, and checks that the Morse product satisfies the Leibniz rule, associativity and graded commutativity on all generators for n = 3, ..., 7. Pass a number to change the largest n, e.g. `python scripts/theorem_4_7.py 5`.
- `lemmas_5_3_to_5_8.py` checks d² = 0 on the resolution of J_{K_n} for n ≤ 7, solves the Leibniz rule on K_5 and prints the products of Lemmas 5.3 to 5.8 in the parameters C0, C1, ... of the thesis. It then checks that the Leibniz rule holds for every product on K_5, as the thesis does for its dictionary.
- `theorem_5_2.py` has two parts. Part 1 is the proof in the thesis: it computes the associators of the 13 triples listed there, reads off the 26 equations, and shows that their Groebner basis over Z contains 1 mod 2 and mod 3, while over Q they have the single solution (5.11). Part 2 repeats the argument without assuming that relabelled copies of a product share a parameter (see the notes below): every product on K_5 gets its own parameters, all associators of degree 3 are used, and there is still no solution in characteristic 2 or 3.
- `theorem_5_10.py` checks the DGA axioms on all pairs and triples of generators for K_3, and for K_4 with the two choices made in the thesis: C0 = -1/2, C1 = 1/2, C2 = -1/2 in characteristic 0, and C0 = C1 = C2 = 0, for which every coefficient is an integer, so the axioms hold in every characteristic.
- `conclusion.py` solves associativity on K_5 in characteristic 0, confirms that the values are (5.11), extends them to K_6, and prints the products shown in Chapter 6.

To run everything at once:

```
for s in theorem_4_7 lemmas_5_3_to_5_8 theorem_5_2 theorem_5_10 conclusion; do python scripts/$s.py; done
```

## Computing your own products and differentials

`scripts/compute.py` takes the number of vertices, an operation and one or more elements:

```
python scripts/compute.py N d X                  # the differential d(X)
python scripts/compute.py N product X Y ...      # X * Y * ..., multiplied from left to right
python scripts/compute.py N associator X Y Z     # X * (Y * Z) - (X * Y) * Z
```

Elements are written as in the thesis, with `*` between factors:

- the basis element e_{1,2,3} f_{2,1} is `e[1,2,3]f[2,1]`;
- ring variables are `x1, ..., xN, y1, ..., yN`, and `x1^2` is a power;
- coefficients can be integers, fractions such as `1/2`, or parameters `C0, C1, ...`;
- terms are combined with `+` and `-`, and parentheses group, e.g. `(x1*y2 - x2*y1)*e[3,4]f[1,1]`.

Put each element in quotes so that the shell leaves the brackets alone.

By default the resolution is that of J_{K_n}, and a product is the general one allowed by the multigrading and the Leibniz rule, with the coefficients the Leibniz rule leaves free as parameters. The options are:

- `--symmetric` gives relabelled copies of a product the same parameter, as the thesis does. On K_5 this gives the parameters C0, ..., C22 of the thesis.
- `--solved` fixes every parameter by associativity in characteristic 0. This is available for n = 5 and n = 6, the cases computed in the thesis.
- `--initial` switches to the resolution of the initial ideal in(J_{K_n}) with the product of Theorem 4.7.

Some examples. The differential of e_{1,2,3} f_{2,1}:

```
$ python scripts/compute.py 5 d "e[1,2,3]f[2,1]"

d(e[1,2,3]f[2,1]) =
    x1*e[2,3]f[1,1]
  - x2*e[1,3]f[1,1]
  + x3*e[1,2]f[1,1]
```

The product of Lemma 5.4. The program also says what each parameter is:

```
$ python scripts/compute.py 5 product "e[1,2]f[1,1]" "e[3,4]f[1,1]" --symmetric

e[1,2]f[1,1] * e[3,4]f[1,1] =
    C0*x1*e[2,3,4]f[1,2]
  - C0*x2*e[1,3,4]f[1,2]
  + (C0 + 1)*x3*e[1,2,4]f[1,2]
  + (-C0 - 1)*x4*e[1,2,3]f[1,2]
  + (-C0 - 1)*y1*e[2,3,4]f[2,1]
  + (C0 + 1)*y2*e[1,3,4]f[2,1]
  - C0*y3*e[1,2,4]f[2,1]
  + C0*y4*e[1,2,3]f[2,1]

where
    C0 is the coefficient of y4*e[1,2,3]f[2,1] in e[1,2]f[1,1] * e[3,4]f[1,1] and its relabelled copies
```

The same product once associativity has fixed C0, in characteristic 0:

```
$ python scripts/compute.py 5 product "e[1,2]f[1,1]" "e[3,4]f[1,1]" --solved

e[1,2]f[1,1] * e[3,4]f[1,1] =
    -1/2*x1*e[2,3,4]f[1,2]
  + 1/2*x2*e[1,3,4]f[1,2]
  ...
```

A product in the resolution of the initial ideal:

```
$ python scripts/compute.py 4 product "e[1,2]f[1,1]" "e[2,3]f[1,1]" --initial

e[1,2]f[1,1] * e[2,3]f[1,1] =
    -x2*e[1,2,3]f[1,2]
  - y2*e[1,2,3]f[2,1]
```

The associator from the proof of Theorem 5.2. Its coefficients give the first two equations there, once C2 is replaced by C2 + 1 (see the note on C2 below):

```
python scripts/compute.py 5 associator "e[1,3]f[1,1]" "e[1,5]f[1,1]" "e[2,4]f[1,1]" --symmetric
```

The scripts also print progress lines such as `[0.1s] K_5 level 2: Leibniz solved for 55 pairs, 3 new parameters`. The time is counted from the start of the run.

The same functions can be used from Python, run from the top of the repository:

```python
from dga.product import Product
from dga.resolution import complete_graph

res = complete_graph(5)
P = Product(res, symmetric=True)
X = P.mul(res.parse("e[1,2]f[1,1]"), res.parse("e[3,4,5]f[1,2]"))
print(res.estr(X))
print(res.estr(res.d(X)))
```

## How the code works

For two basis elements u and v, the product u * v is written as a linear combination of every term permitted by the multidegree, with unknown coefficients. The Leibniz rule is linear in these coefficients, and it is solved exactly over the integers, one pair at a time in increasing degree. Every pivot is ±1, so the solution is valid in every characteristic. The coefficients left undetermined become parameters; as in the thesis, each is the coefficient of the last term (the y-term on the largest vertex). Graded commutativity is built in.

Associativity yields polynomial equations in the parameters, which are solved using Groebner bases Q or over GF(p) in Singular. For each induced subgraph K_n in K_{n+1}​, the minimal free resolution of the binomial edge ideal of K_{n+1} contains a subcomplex isomorphic to that of K_n. Because this subcomplex is closed under the differential graded algebra (DGA) multiplication on K_{n+1}, the DGA structure restricts to K_n. Consequently, a DGA structure on K_{n+1} induces one on every induced subgraph K_n; in particular, if K_5 admits no DGA structure, then neither does K_n for any n ≥ 5.

For the initial ideal, the Morse matching of Section 4.1 gives a splitting homotopy φ (equations (1) and (2) of Section 2.3), and the product is defined inductively by u * v = φ(d(u) * v + (-1)^|u| u * d(v)), following Theorem 4.3.

## Layout

```
dga/algebra.py       polynomials and module elements as Python dictionaries
dga/resolution.py    the two resolutions: generators, differential, multigrading, parsing and printing
dga/product.py       the general product: Leibniz rule, associators, checking the DGA axioms
dga/morse.py         the Morse matching, its splitting homotopy, and the product of Theorem 4.7
dga/solve.py         Groebner bases through Singular, and the solved product on K_5 and K_6
scripts/             one script per result of the thesis, and compute.py
```

## Background

This work was done as part of my PhD at the University of Galway. The original SageMath code is printed in the thesis (Code 4.2 in Chapter 4, and Codes 6.1 to 6.4 in the appendix). In that version, products of higher degree had to be entered into a dictionary by hand, and the computations were slow. This repository is a rewrite that does the same computations automatically. The rewrite was carried out with AI assistance (Claude, by Anthropic), and every result was checked against the thesis.

To cite the thesis:

```
@phdthesis{phelan2024dga,
  author = {Peter Phelan},
  title  = {DGA Structures on Minimal Free Resolutions of Binomial Edge Ideals},
  school = {University of Galway},
  year   = {2025},
  doi    = {https://doi.org/10.13025/29900}
}
```
