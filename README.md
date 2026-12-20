# Exact incidence computations for uniform hypergraphs

This repository accompanies *Uniform Hypergraphs with $\alpha$-Spectral Radius at Most That of a Loose Cycle* by Hangxi Cha, Xiaoqi Liu and Haiying Shan. It checks the endpoint values for the twelve hypertrees in Proposition 4.7 and the calculations for the seven exceptional hypertrees in the proof of Theorem 5.1.

## Reproduce the calculations

From the repository root, with Python 3.9 or later, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The last line should read

```text
Verified 15 endpoint cases and 48 differences (9 negative, 39 zero).
```

Run `python -m unittest -v` for the regression tests. To follow the computations interactively, open [verification.ipynb](verification.ipynb) in a Jupyter kernel with the same dependencies. All calculations run locally. The command-line version needs only SymPy and its dependency mpmath.

## Endpoint values

[endpoints.py](endpoints.py) iterates $f(x)=1/(2-x)$ at $t=1/2$ and checks each path value against $f^{\ell-1}(1/2)=\ell/(\ell+1)$. The program reports the sum at the common vertex for $S_v$, the edge product $\Phi$ for $S_e$, and $\Psi$ for $G$. In the last case it starts at the right edge, checks $0<z<(q+2)/(q+1)$ and follows all $q$ steps toward the left edge.

For Proposition 4.7 the four vertex sums are $2$ and the eight products are $1$. The two further $S_e$ cases in Theorem 5.1 give $63/64$ and $125/128$. For $G(0;[1,1]:[2,2])$ the values are $z=9/8$ and $\Psi=63/64$.

## Incidences of the four fixed hypertrees

[hypertrees.py](hypertrees.py) lists the normalized values $a(v,e)$ at non-leaf vertices of each edge. The remaining positions are distinct leaves with weight $B(v,e)=1$. The program checks the incidence tree, derives the vertex degrees, and computes

$$
R_v=2(d_v-1)-\frac{d_v-2}{t}-\sum_{e\ni v} a(v,e),
\qquad
R_e=t^{s_e-2}\prod_{v\in e,\ d_v\ge 2} a(v,e)-1,
$$

where $s_e$ counts the non-leaf vertices of $e$. The sign of each incidence value and each nonzero difference is checked on $0<t<1/2$. The only variable denominators in the original expressions are products of $t$ and $2-t$, both positive there. After cancellation the program removes endpoint factors for root counting, then counts the roots of the numerator and denominator exactly over $\mathbb Q$. With no interior zero or pole, evaluation at $1/4$ determines the sign.

| Hypertree | Uniformity | Edges | Non-leaf vertices | Strictly negative differences |
| --- | ---: | ---: | ---: | ---: |
| $\mathcal H_1$ | 4 | 6 | 4 | 2 |
| $\mathcal H_2$ | 4 | 7 | 6 | 2 |
| $\mathcal H_3$ | 3 | 6 | 4 | 2 |
| $\mathcal H_4$ | 3 | 8 | 7 | 3 |

[test_checks.py](test_checks.py) compares all differences with separate formulas. It also tests what happens when the two values at the shared vertex of $\mathcal H_2$ are interchanged. The vertex sum stays fixed, but one edge inequality fails.

The structural reductions, monotonicity arguments and the construction outside $J_G$ are proved in the paper. The code checks the finite calculations used in those proofs.

## Citation and license

Please cite the paper and the archived software release corresponding to the version used. See [CITATION.cff](CITATION.cff) for the software metadata. The code is distributed under the [MIT license](LICENSE).
