# Proposition 1: positions under co-translation (D = 30, 20 seeds)

Per run: d = max over members of |X_r - c - X_0| / 200 (box width) after generations 1, 10, 100 (FEDO only; DO has no monitor hook) and for the best point at the end. Cells: runs with d <= 1e-9 out of 20 (median d). Final: runs whose final errors agree to 1e-6 relative; largest relative difference.

| Algorithm | Function | r | gen 1 | gen 10 | gen 100 | best point at end | final errors |
|---|---|---|---|---|---|---|---|
| fedo_final | sphere | 20 | 20/20 (1e-16) | 20/20 (2e-15) | 17/20 (1e-14) | 17/20 (1e-14) | 16/20 (max 8.1e-01) |
| fedo_final | sphere | 80 | 20/20 (2e-16) | 20/20 (2e-15) | 17/20 (3e-14) | 15/20 (2e-14) | 15/20 (max 8.1e-01) |
| fedo_final | sphere | 500 | 20/20 (1e-15) | 20/20 (2e-14) | 18/20 (1e-13) | 16/20 (1e-13) | 16/20 (max 7.4e-01) |
| fedo_final | ellipsoid | 20 | 20/20 (1e-16) | 20/20 (1e-15) | 20/20 (6e-15) | 17/20 (3e-15) | 20/20 (max 9.1e-09) |
| fedo_final | ellipsoid | 80 | 20/20 (3e-16) | 20/20 (2e-15) | 20/20 (9e-15) | 17/20 (1e-14) | 20/20 (max 7.5e-09) |
| fedo_final | ellipsoid | 500 | 20/20 (2e-15) | 20/20 (1e-14) | 20/20 (8e-14) | 17/20 (5e-14) | 20/20 (max 9.1e-09) |
| fedo_final | rastrigin | 20 | 20/20 (1e-16) | 20/20 (9e-16) | 20/20 (1e-14) | 3/20 (2e-07) | 20/20 (max 2.4e-08) |
| fedo_final | rastrigin | 80 | 20/20 (2e-16) | 20/20 (2e-15) | 20/20 (3e-14) | 3/20 (3e-08) | 20/20 (max 6.1e-09) |
| fedo_final | rastrigin | 500 | 20/20 (2e-15) | 20/20 (1e-14) | 20/20 (2e-13) | 1/20 (5e-08) | 20/20 (max 6.2e-09) |
| fedo_final | ackley | 20 | 20/20 (2e-16) | 20/20 (1e-15) | 20/20 (7e-15) | 14/20 (4e-15) | 19/20 (max 6.9e-06) |
| fedo_final | ackley | 80 | 20/20 (3e-16) | 20/20 (2e-15) | 20/20 (3e-14) | 12/20 (3e-14) | 20/20 (max 2.0e-07) |
| fedo_final | ackley | 500 | 20/20 (2e-15) | 20/20 (1e-14) | 20/20 (1e-13) | 13/20 (2e-13) | 20/20 (max 1.3e-07) |
| do | sphere | 20 | n/a | n/a | n/a | 0/20 (6e-05) | 0/20 (max 1.6e+05) |
| do | sphere | 80 | n/a | n/a | n/a | 0/20 (2e-04) | 0/20 (max 2.1e+06) |
| do | sphere | 500 | n/a | n/a | n/a | 0/20 (1e-03) | 0/20 (max 1.3e+08) |
| do | ellipsoid | 20 | n/a | n/a | n/a | 0/20 (4e-01) | 0/20 (max 1.6e+01) |
| do | ellipsoid | 80 | n/a | n/a | n/a | 0/20 (5e-01) | 0/20 (max 6.9e+01) |
| do | ellipsoid | 500 | n/a | n/a | n/a | 0/20 (5e-01) | 0/20 (max 1.1e+02) |
| do | rastrigin | 20 | n/a | n/a | n/a | 0/20 (6e-01) | 0/20 (max 2.4e+00) |
| do | rastrigin | 80 | n/a | n/a | n/a | 0/20 (6e-01) | 0/20 (max 3.8e+00) |
| do | rastrigin | 500 | n/a | n/a | n/a | 0/20 (6e-01) | 0/20 (max 3.3e+00) |
| do | ackley | 20 | n/a | n/a | n/a | 0/20 (4e-02) | 0/20 (max 4.6e+05) |
| do | ackley | 80 | n/a | n/a | n/a | 0/20 (4e-02) | 0/20 (max 1.0e+06) |
| do | ackley | 500 | n/a | n/a | n/a | 0/20 (3e-02) | 0/20 (max 9.7e+05) |
