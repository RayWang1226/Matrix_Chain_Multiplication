# Matrix Chain Multiplication on gem5 (DP in Assembly)

This project implements **Matrix Chain Multiplication (MCM)** using **Dynamic Programming** in assembly and evaluates it under specific gem5 cache configurations.

> Key ideas from the project report:
> - DP replaces the initial linear (left-to-right) multiplication baseline.
> - Techniques used: early error checking, manual memory management (`malloc`/`free`), and **recursive optimal parenthesization** to recover the best order.
> - Cache sizing/associativity were tuned; algorithmic choice dominated performance gains compared to cache tweaks. :contentReference[oaicite:0]{index=0}

---


---

## Algorithm Overview

- **Problem**: Given matrices with dimensions `p0 x p1`, `p1 x p2`, …, `p{n-1} x p{n}`, choose a parenthesization that minimizes scalar multiplications.
- **DP Recurrence**: `M[i,j] = min_{i<=k<j} { M[i,k] + M[k+1,j] + p[i]*p[k+1]*p[j+1] }`
- **What’s implemented**:
  - Safety checks to avoid invalid memory access.
  - Low-level memory management via `malloc`/`free`.
  - **Parenthesization recovery** (not just the cost).
- **Why DP?** The project found algorithm improvements outweighed cache tuning in effect on total runtime for large enough workloads. :contentReference[oaicite:1]{index=1}

---

## gem5 Configuration (from the report)

| Level | Size | Associativity |
|------:|-----:|--------------:|
| L1I   | 4 kB | 8-way         |
| L1D   | 2 kB | 8-way         |
| L2    | 1 kB | 8-way         |

These settings were selected after experimentation; very large caches slightly improved time but hurt the overall score/metric, while modest sizes (around 4 kB L1I, 2 kB L1D) were near-optimal in this project’s scoring context. :contentReference[oaicite:2]{index=2}




