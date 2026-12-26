# Weights with local memory and zombie outbreaks on Z^2 and Z^3

Yitzchak Shmalo

## Abstract

In the zombie infection model an infected vertex infects each susceptible neighbour at rate λ and is removed at rate one per susceptible neighbour. Bethuelsen, Broman and Modée proved that on Z^2 there is no outbreak when λ<1.25. We show that there is none when λ≤ 5720/4280=1.3364…, and none on Z^3 when λ≤ 5129/4871=1.0529…. Below these two values the number of transitions has an exponential tail. The proof gives each infected vertex a weight depending on which nearby sites it knows to be occupied. Finding admissible weights is a finite computation, certified in integer arithmetic.

Paper: [zombie-local-weights.pdf](zombie-local-weights.pdf)

DOI: [10.5281/zenodo.25649970](https://doi.org/10.5281/zenodo.25649970)

## Files

- `check_occ.cpp`: computes the weights and checks the defining inequality in integer arithmetic.
  Usage: `check_occ d m r num`, where `q = num/10000`.
- `check_occ2.py`: a second implementation in exact rational arithmetic, for the smaller cases.
  Usage: `python3 check_occ2.py d m r q`.
- `rows_occ.log`: output of `check_occ` for the rows of the table of certificates.
- `search_r5.log`: output of `check_occ 2 14 5` and `check_occ 2 15 5` with no `num`, the search for the largest
  `q` at radius 5.
- `check_d.cpp`, `rows.log`: the same for records that contain only ancestors. Usage: `check_d d m num`.
- `sim_z2.cpp`: simulation of the chain of transitions on Z^2. Usage: `sim_z2 runs seed`.
- `sim.csv`: output of `sim_z2 200000 20261226`.
- `verify.py`: rebuilds the checkers, reruns the smaller certificates and checks the simulated numbers in the text.

## Reproducing the figures

The figures are drawn inside `zombie-local-weights.tex`. The estimates of P(Z >= n) are the columns of `sim.csv`:

    c++ -O3 -std=c++17 sim_z2.cpp -o sim_z2
    ./sim_z2 200000 20261226 > sim.csv

The certified rates come from `check_occ` and `check_d`, for example

    c++ -O3 -std=c++17 check_occ.cpp -o check_occ
    ./check_occ 2 14 5 5720

The largest rows need several gigabytes of memory. The generator of the simulation is `std::mt19937_64`; the
uniform variates come from the standard library, so a different compiler can give slightly different counts.

    python3 verify.py
