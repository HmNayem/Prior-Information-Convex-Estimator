# A Prior-Information-Based Unbiased Convex Estimator

**A Prior-Information-Based Unbiased Convex Estimator for the Classical Linear Regression Model**
Mustafa I. Alheety (University of Anbar, Iraq), HM Nayem and B. M. Golam Kibria (Florida International University)

*2025 JSM Proceedings.* DOI: [10.5281/zenodo.17173188](https://doi.org/10.5281/zenodo.17173188) · [PDF on Zenodo](https://zenodo.org/records/17173188)

This repository holds the R simulation code and the raw simulation output for the paper.

---

## Study idea

When predictors are highly correlated, OLS stays unbiased but its variance explodes. Ridge regression (ORR) reduces
the variance by adding bias. Two other lines of work try to keep the benefit without the bias:

- **Unbiased ridge regression (URR)** (Crouse et al., 1995) shrinks toward a random prior vector J ~ N(β, (σ²/k)I) rather than toward 0.
- **Restricted least squares (RLS)** uses exact prior restrictions Rβ = r to reduce variance.

This paper combines the two ideas in a **convex combination**. It starts from the RLS estimator and mixes it with a
prior-information vector J, choosing the weight matrix to minimise the mean-squared-error matrix. The result is a new
estimator, the **Unbiased Convex (UC) estimator**, which is unbiased and has smaller variance than RLS.

## The estimator

With S = X′X:

| Estimator | Form |
|---|---|
| OLS | β̂ = S⁻¹X′y |
| ORR (Hoerl & Kennard, 1970) | β̂(k) = (S + kI)⁻¹X′y |
| URR (Crouse et al., 1995) | β̂(k) = (S + kI)⁻¹(X′y + kJ), J ~ N(β, (σ²/k)I) |
| RLS | β̂_RLS = β̂ + S⁻¹R′(RS⁻¹R′)⁻¹(r − Rβ̂) |
| **UC (proposed)** | **β̂_UC = W β̂_RLS + (I − W) J** |

For UC, W = (I + kS⁻¹)⁻¹ with k ≥ 0. The matrix M = I − S⁻¹R′(RS⁻¹R′)⁻¹R, and J ~ N(β, σ²(I − W)⁻¹WMS⁻¹).

The weight W comes from minimising the MSE matrix of Cβ̂_RLS + (I − C)J over C. Then **E(β̂_UC) = β** (unbiased) and
**Cov(β̂_UC) = σ²WMS⁻¹**, which is never larger than Cov(β̂_RLS) = σ²MS⁻¹.

In the code, the UC estimator is called **`CR`** (convex restricted).

## Simulation design

Predictors are generated as x_ij = (1 − ρ²)^½ z_ij + ρ z_i,p+1 with z ~ N(0, 1). The response is
y = Xβ + ε with ε ~ N(0, σ²) and β = (1, …, 1)′.

| Factor | Paper | Script |
|---|---|---|
| Predictors p | 5, 10 | 3, 5, 10 |
| Correlation ρ | 0.90, 0.95, 0.99 | 0.90, 0.95, 0.99 |
| Sample size n | 20, 50, 100 | 20, 30, 50, 100 |
| Error variance σ² | 1 | 1, 5 |
| Ridge parameter k | 0.1, 0.2, …, 0.9 | 0.1, 0.2, …, 0.9 |
| Replications N | 10,000 | 10,000 |

The linear restrictions (r = 0) are:

| p | R |
|---|---|
| 3 | [1 1 0] (script only) |
| 5 | [1 1 −2 0 0] |
| 10 | [1 1 0 0 1 0 −2 −1 1 0] |

Each replication computes the five estimators and the MSE against the true β. The table entries are the averages
over the N replications.

## Data description

All data are simulated inside the script; the paper has no real-data example. The script's full output is saved as
`results/simulation_result_10_26.csv` (648 rows = 4 n × 3 p × 3 ρ × 2 σ² × 9 k). Its columns are:

| Column | Meaning |
|---|---|
| `n`, `p`, `rho`, `sigma_squared`, `k` | simulation setting |
| `URR_MSE`, `RLS_MSE`, `CR_MSE`, `ORR_MSE`, `OLS_MSE` | average MSE of each estimator (`CR` = the paper's UC) |

Example from the CSV: p = 5, ρ = 0.90, σ² = 1, n = 20 (the first block of the paper's Table 1).

| k | URR | RLS | **UC** | ORR | OLS |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 9.91 | 8.28 | **7.42** | 9.90 | 11.18 |
| 0.5 | 6.86 | 8.17 | **5.32** | 6.84 | 11.05 |
| 0.9 | 5.40 | 8.24 | **4.30** | 5.35 | 11.12 |

## Main findings

- **Lowest MSE:** UC has the lowest average MSE of the five estimators in every one of the 648 settings in the CSV.
- **Effect of k:** UC's MSE falls as k grows from 0.1 to 0.9, and stays below URR and ORR.
- **Larger samples:** n = 50 and n = 100 sharply reduce every estimator's MSE. UC remains best even at ρ = 0.99 and p = 10.
- **Worst case:** high correlation (ρ = 0.99) with small n hurts all estimators. UC loses the least: for example, MSE 16.45 against 511.75 for OLS at p = 10, n = 20, k = 0.9 (Table 6).

## Repository layout

```
R/simulation_study.R                 Monte Carlo simulation (Tables 1–6)
results/simulation_result_10_26.csv  full output of the script
```

## How to run

```r
install.packages(c("MASS", "Matrix", "writexl"))
source("R/simulation_study.R")
```

Before running, change the `write_xlsx()` path on the last line to a local file. The script sets no random seed, so
reruns differ slightly in the second decimal. The full grid (648 settings × 10,000 replications) takes several hours;
reduce `num_sim` for a quick check.

## Related work

The full journal version, with theorems and real-data examples, is Alheety, Nayem & Kibria (2025), *Stats* 8(1), 16:
[Unbiased-Convex-Estimator](https://github.com/Nayem-Stat/Unbiased-Convex-Estimator).

## Citation

Alheety, M. I., Nayem, H. M., & Kibria, B. M. G. (2025). A prior-information-based unbiased convex estimator for the
classical linear regression model. In *JSM Proceedings*. American Statistical Association.
https://doi.org/10.5281/zenodo.17173188

```bibtex
@inproceedings{alheety2025prior,
  title     = {A Prior-Information-Based Unbiased Convex Estimator for the Classical Linear Regression Model},
  author    = {Alheety, Mustafa I. and Nayem, H. M. and Kibria, B. M. Golam},
  booktitle = {JSM Proceedings},
  publisher = {American Statistical Association},
  year      = {2025},
  doi       = {10.5281/zenodo.17173188}
}
```

## References

1. Akdeniz, F., & Erol, H. (2003). Mean squared error matrix comparisons of some biased estimators in linear regression. *Communications in Statistics – Theory and Methods*, 32, 2389–2413.
2. Alheety, M. I., Nayem, H. M., & Kibria, B. M. G. (2025). An unbiased convex estimator depending on prior information for the classical linear regression model. *Stats*, 8(1), 16. https://doi.org/10.3390/stats8010016
3. Crouse, R. H., Jin, C., & Hanumara, R. C. (1995). Unbiased ridge estimation with prior information and ridge trace. *Communications in Statistics – Theory and Methods*, 24, 2341–2354.
4. Hoerl, A. E., & Kennard, R. W. (1970). Ridge regression: Biased estimation for non-orthogonal problems. *Technometrics*, 12, 69–82.
5. Hoque, M. A., & Kibria, B. M. G. (2023). Some one and two parameter estimators for the multicollinear Gaussian linear regression model: Simulations and applications. *Surveys in Mathematics and its Applications*, 18, 183–221.
6. Hoque, M. A., Bursac, Z., & Kibria, B. M. G. (2025). Inferences about two-parameter multicollinear Gaussian linear regression models: An empirical type I error and power comparison. *Stats*, 8(2), 28.
7. Kibria, B. M. G., & Banik, S. (2016). Some ridge regression estimators and their performance. *Journal of Modern Applied Statistical Methods*, 15, 206–238.
8. Kibria, B. M. G. (2003). Performance of some new ridge regression estimators. *Communications in Statistics – Simulation and Computation*, 32(2), 419–435. https://doi.org/10.1081/SAC-120017499
9. Najarian, S., Arashi, M., & Kibria, B. M. G. (2012). A simulation study on some restricted ridge regression estimators. *Communications in Statistics – Simulation and Computation*, 42(4), 871–890.
10. Nayem, H. M., Aziz, S., & Kibria, B. M. G. (2024). Comparison among ordinary least squares, ridge, lasso, and elastic net estimators in the presence of outliers: Simulation and application. *International Journal of Statistical Sciences*, 24(2), 25–48.
11. Nayem, H. M., Aziz, S., & Kibria, B. M. G. (2025). Evaluating estimator performance under multicollinearity: A trade-off between MSE and accuracy in logistic, lasso, elastic net, and ridge regression with varying penalty parameters. *Stats*, 8(2), 45.
12. Özkale, M. R., & Kaçıranlar, S. (2007). The restricted and unrestricted two-parameter estimators. *Communications in Statistics – Theory and Methods*, 36(15), 2707–2725.
13. Sarkar, N. (1992). A new estimator combining the ridge regression and the restricted least squares method of estimation. *Communications in Statistics – Theory and Methods*, 21(7), 1987–2000.
14. Wu, J. (2014). An unbiased two-parameter estimator with prior information in linear regression model. *The Scientific World Journal*, 2014.
15. Yasmin, N., & Kibria, B. M. G. (2025). Performance of some improved estimators and their robust versions in presence of multicollinearity and outliers. *Sankhya B*, 87(1), 173–219.
