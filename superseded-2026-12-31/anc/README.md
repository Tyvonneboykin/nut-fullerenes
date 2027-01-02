# Programs for "Infinite families of nut fullerenes with bipartite edge frustration 6, 8 and 10"

Python 3 and numpy. Caps A, B, C below are the rows k = 6, 8, 10 of Table 1.

- `recheck.py`: the certificate, written from the definitions. `python recheck.py` checks every item in the proof of Theorem 2 and the sizes listed
  under "Checks" (a few seconds). `python recheck.py --big` also builds and tests the case r = 1 of each family (up to 188,952 atoms).
- `dense.py`: the denser families, nullity modulo 2^61-1 for all tubes with fewer than 1500 layers (a few seconds). Uses `recheck.py`.
- `prove_family.py CAP`: the first program, for example `python prove_family.py 556656566655`. Uses `certify.py`, `nut_tubes.py` and `families.py`.
  It starts its cuts two layers after the end of the cap, so its layer counts are smaller than t_0 in Table 2; the atom counts agree.
