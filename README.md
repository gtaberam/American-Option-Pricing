# American Option Pricing

Python implementations of several numerical methods for pricing American options, aimed at comparing their accuracy, convergence behavior, and computational cost.

This repository started as a study and benchmarking project covering the main approaches used in industry and academic literature for pricing options with early exercise.

## Project status

| Method | File | Status |
|---|---|---|
| Binomial Tree (Cox-Ross-Rubinstein) | `CRR.py` | Implemented |
| Barone-Adesi-Whaley analytic approximation | `BAW.py` | Implemented |
| Longstaff-Schwartz Monte Carlo (LSM) | `LSM.py` | Implemented |
| Crank-Nicolson with PSOR | `CN_PSOR.py` | Coming soon |
| Theoretical document (PDF) | `theory.pdf` | Coming soon |

The PDF document will cover the mathematical reasoning behind each method (free-boundary problem formulation, discretizations, convergence analysis, etc.), serving as a theoretical companion to the code.

## Requirements

- Python 3.x
- [NumPy](https://numpy.org/)

No additional libraries are used on purpose (no QuantLib, no SciPy), so that the numerical logic of each method stays fully explicit in the code.

```bash
pip install numpy
```

## Repository structure

```
.
├── BAW.py          # Barone-Adesi-Whaley quadratic approximation
├── CRR.py          # Cox-Ross-Rubinstein binomial tree
├── LSM.py          # Longstaff-Schwartz Monte Carlo method
└── README.md
```

## Roadmap

- [x] CRR binomial tree
- [x] Barone-Adesi-Whaley
- [x] Longstaff-Schwartz Monte Carlo
- [ ] Implicit finite differences (Crank-Nicolson) with PSOR for the linear complementarity problem
- [ ] PDF document with the mathematical derivation of each method
- [ ] Accuracy/runtime comparison across the four methods

## References

- Barone-Adesi, G., & Whaley, R. E. (1987). *Efficient analytic approximation of American option values*.
- Cox, J. C., Ross, S. A., & Rubinstein, M. (1979). *Option pricing: A simplified approach*.
- Longstaff, F. A., & Schwartz, E. S. (2001). *Valuing American options by simulation: A simple least-squares approach*.
