# FACTS PACK (all numbers the manuscript may quote)

Protocol: CEC2017 F1, F3-F30 (29 functions), D = 10/30/50/100, 30 independent runs, 30,000 FEs, population 30 (L-SHADE/jSO/CMA-ES use their own population rules), error = f(x_best) - f*, errors below 1e-8 treated as 1e-8. Seeds = 100000*D + 1000*fid + run, identical for all algorithms.

## Main comparison (10 algorithms)
Friedman mean ranks (rank 1 = best; ranks of per-function mean errors):
| Algorithm | D=10 | D=30 | D=50 | D=100 | Overall (116 pairs) | Final rank |
|---|---|---|---|---|---|---|
| FEDO | 5.17 | 3.21 | 2.59 | 2.41 | 3.34 | 4 |
| DO | 6.28 | 5.55 | 4.76 | 4.34 | 5.23 | 5 |
| GWO | 6.55 | 6.14 | 5.79 | 5.66 | 6.03 | 6 |
| WOA | 9.34 | 9.52 | 9.14 | 9.07 | 9.27 | 10 |
| HHO | 8.93 | 8.38 | 8.14 | 7.90 | 8.34 | 9 |
| COA | 5.69 | 6.17 | 6.90 | 6.86 | 6.41 | 7 |
| SBOA | 2.97 | 2.69 | 2.69 | 3.03 | 2.84 | 1 |
| BKA | 6.31 | 7.93 | 8.28 | 8.14 | 7.66 | 8 |
| RBMO | 2.62 | 2.66 | 3.17 | 3.28 | 2.93 | 2 |
| CPO | 1.14 | 2.76 | 3.55 | 4.31 | 2.94 | 3 |
- D=10: Friedman chi2(9) = 198.7, p = 6.23e-38; Iman-Davenport F = 89.3, p = 3.30e-73; Nemenyi CD (alpha 0.05) = 2.52
  Holm (control FEDO) adjusted p: DO 0.457, GWO 0.331, WOA 1.39e-06*, HHO 1.59e-05*, COA 0.515, SBOA 0.0275*, BKA 0.457, RBMO 0.00798*, CPO 3.11e-06*
- D=30: Friedman chi2(9) = 189.7, p = 4.74e-36; Iman-Davenport F = 74.5, p = 6.59e-66; Nemenyi CD (alpha 0.05) = 2.52
  Holm (control FEDO) adjusted p: DO 0.0127*, GWO 0.00115*, WOA 1.87e-14*, HHO 6.2e-10*, COA 0.00115*, SBOA 1, BKA 1.98e-08*, RBMO 1, CPO 1
- D=50: Friedman chi2(9) = 177.4, p = 1.74e-33; Iman-Davenport F = 59.5, p = 2.56e-57; Nemenyi CD (alpha 0.05) = 2.52
  Holm (control FEDO) adjusted p: DO 0.0252*, GWO 0.000275*, WOA 1.55e-15*, HHO 2.03e-11*, COA 3.55e-07*, SBOA 0.922, BKA 6.65e-12*, RBMO 0.922, CPO 0.674
- D=100: Friedman chi2(9) = 160.1, p = 6.95e-30; Iman-Davenport F = 44.5, p = 3.54e-47; Nemenyi CD (alpha 0.05) = 2.52
  Holm (control FEDO) adjusted p: DO 0.0606, GWO 0.000228*, WOA 5.18e-16*, HHO 3.75e-11*, COA 1.33e-07*, SBOA 0.557, BKA 4.84e-12*, RBMO 0.557, CPO 0.0606
- Pooled over 116 function-dimension pairs: chi2 = 670.0, CD = 1.26; Holm: DO 8.18e-06*, GWO 6.64e-11*, WOA 3.09e-49*, HHO 2.97e-35*, COA 8.29e-14*, SBOA 0.625, BKA 1.2e-26*, RBMO 0.625, CPO 0.625
Wilcoxon rank-sum (alpha 0.05) FEDO vs each, W/T/L (+ FEDO better, = no sig. difference, - FEDO worse):
- vs DO: D=10 17/10/2, D=30 22/5/2, D=50 22/4/3, D=100 22/3/4; total 83/22/11
- vs GWO: D=10 14/15/0, D=30 23/4/2, D=50 25/3/1, D=100 26/2/1; total 88/24/4
- vs WOA: D=10 27/1/1, D=30 29/0/0, D=50 28/0/1, D=100 28/1/0; total 112/2/2
- vs HHO: D=10 27/1/1, D=30 28/0/1, D=50 28/0/1, D=100 28/0/1; total 111/1/4
- vs COA: D=10 13/12/4, D=30 22/6/1, D=50 26/2/1, D=100 27/1/1; total 88/21/7
- vs SBOA: D=10 1/8/20, D=30 7/9/13, D=50 14/8/7, D=100 18/3/8; total 40/28/48
- vs BKA: D=10 14/9/6, D=30 25/1/3, D=50 25/1/3, D=100 25/1/3; total 89/12/15
- vs RBMO: D=10 1/9/19, D=30 12/7/10, D=50 17/4/8, D=100 21/0/8; total 51/20/45
- vs CPO: D=10 1/2/26, D=30 9/7/13, D=50 16/4/9, D=100 19/0/10; total 45/13/58
Group mean ranks (unimodal F1,F3; multimodal F4-F10; hybrid F11-F20; composition F21-F30):
- D=10: unimodal: FEDO 4.00, DO 5.00, GWO 9.50, WOA 9.00, HHO 7.00, COA 5.00, SBOA 4.00, BKA 8.50, RBMO 2.00, CPO 1.00; multimodal: FEDO 3.43, DO 6.00, GWO 5.43, WOA 9.86, HHO 9.14, COA 7.29, SBOA 3.14, BKA 7.14, RBMO 2.29, CPO 1.29; hybrid: FEDO 6.70, DO 6.70, GWO 7.40, WOA 9.20, HHO 8.40, COA 4.90, SBOA 3.30, BKA 5.00, RBMO 2.30, CPO 1.10; composition: FEDO 5.10, DO 6.30, GWO 5.90, WOA 9.20, HHO 9.70, COA 5.50, SBOA 2.30, BKA 6.60, RBMO 3.30, CPO 1.10
- D=30: unimodal: FEDO 5.50, DO 3.50, GWO 7.50, WOA 9.00, HHO 7.00, COA 7.00, SBOA 3.50, BKA 7.00, RBMO 2.00, CPO 3.00; multimodal: FEDO 1.86, DO 5.14, GWO 4.86, WOA 9.71, HHO 8.57, COA 6.86, SBOA 3.14, BKA 8.29, RBMO 2.71, CPO 3.86; hybrid: FEDO 4.50, DO 5.80, GWO 7.20, WOA 9.70, HHO 8.10, COA 5.90, SBOA 2.80, BKA 7.20, RBMO 2.00, CPO 1.80; composition: FEDO 2.40, DO 6.00, GWO 5.70, WOA 9.30, HHO 8.80, COA 5.80, SBOA 2.10, BKA 8.60, RBMO 3.40, CPO 2.90
- D=50: unimodal: FEDO 5.50, DO 2.50, GWO 7.00, WOA 8.00, HHO 7.00, COA 7.50, SBOA 3.50, BKA 7.00, RBMO 3.00, CPO 4.00; multimodal: FEDO 1.29, DO 4.86, GWO 4.71, WOA 9.43, HHO 8.57, COA 7.57, SBOA 3.43, BKA 7.86, RBMO 3.00, CPO 4.29; hybrid: FEDO 4.20, DO 4.90, GWO 7.00, WOA 9.00, HHO 7.90, COA 6.50, SBOA 2.30, BKA 8.40, RBMO 2.70, CPO 2.10; composition: FEDO 1.30, DO 5.00, GWO 5.10, WOA 9.30, HHO 8.30, COA 6.70, SBOA 2.40, BKA 8.70, RBMO 3.80, CPO 4.40
- D=100: unimodal: FEDO 5.50, DO 4.50, GWO 7.00, WOA 9.00, HHO 5.00, COA 7.50, SBOA 4.00, BKA 6.00, RBMO 2.50, CPO 4.00; multimodal: FEDO 1.14, DO 4.57, GWO 4.71, WOA 9.57, HHO 8.86, COA 6.71, SBOA 3.57, BKA 7.14, RBMO 3.14, CPO 5.57; hybrid: FEDO 3.70, DO 4.10, GWO 6.70, WOA 8.90, HHO 7.50, COA 6.80, SBOA 2.60, BKA 8.50, RBMO 2.90, CPO 3.30; composition: FEDO 1.40, DO 4.40, GWO 5.00, WOA 8.90, HHO 8.20, COA 6.90, SBOA 2.90, BKA 8.90, RBMO 3.90, CPO 4.50
Runtime (mean seconds per run, all 116 cells): FEDO 0.92, DO 0.69, GWO 0.43, WOA 0.54, HHO 3.44, COA 1.03, SBOA 1.46, BKA 5.94, RBMO 0.91, CPO 6.52
- D=10: functions on which each algorithm has the lowest mean error: SBOA 1, RBMO 3, CPO 25
- D=30: functions on which each algorithm has the lowest mean error: FEDO 4, SBOA 6, RBMO 10, CPO 9
- D=50: functions on which each algorithm has the lowest mean error: FEDO 15, DO 1, SBOA 4, RBMO 3, CPO 6
- D=100: functions on which each algorithm has the lowest mean error: FEDO 15, DO 2, SBOA 3, RBMO 3, CPO 6

## Evolutionary baselines and published DO variants (7 algorithms)
- FEDO: D=10 5.14, D=30 3.86, D=50 3.24, D=100 2.72; overall 3.74
- DO: D=10 6.28, D=30 5.66, D=50 5.00, D=100 4.03; overall 5.24
- mDO: D=10 3.90, D=30 5.62, D=50 5.76, D=100 6.17; overall 5.36
- RWDO: D=10 5.90, D=30 5.97, D=50 5.76, D=100 5.03; overall 5.66
- L-SHADE: D=10 2.03, D=30 2.79, D=50 3.72, D=100 4.48; overall 3.26
- jSO: D=10 1.79, D=30 2.10, D=50 2.83, D=100 3.38; overall 2.53
- CMA-ES: D=10 2.97, D=30 2.00, D=50 1.69, D=100 2.17; overall 2.21
- D=10: chi2 = 123.6, CD = 1.67; W/T/L FEDO vs DO 17/10/2, mDO 7/12/10, RWDO 19/7/3, L-SHADE 0/0/29, jSO 0/0/29, CMA-ES 2/2/25; Holm DO 0.0897, mDO 0.086, RWDO 0.181, L-SHADE 2.24e-07, jSO 2.24e-08, CMA-ES 0.000514
- D=30: chi2 = 113.7, CD = 1.67; W/T/L FEDO vs DO 22/5/2, mDO 21/1/7, RWDO 24/4/1, L-SHADE 7/4/18, jSO 7/1/21, CMA-ES 1/4/24; Holm DO 0.0063, mDO 0.0063, RWDO 0.00125, L-SHADE 0.0595, jSO 0.0063, CMA-ES 0.00515
- D=50: chi2 = 90.4, CD = 1.67; W/T/L FEDO vs DO 22/4/3, mDO 23/3/3, RWDO 23/5/1, L-SHADE 15/1/13, jSO 13/2/14, CMA-ES 0/3/26; Holm DO 0.00774, mDO 5.47e-05, RWDO 5.47e-05, L-SHADE 0.79, jSO 0.79, CMA-ES 0.0187
- D=100: chi2 = 70.7, CD = 1.67; W/T/L FEDO vs DO 22/3/4, mDO 27/1/1, RWDO 25/2/2, L-SHADE 23/0/6, jSO 18/1/10, CMA-ES 5/3/21; Holm DO 0.0627, mDO 7.29e-09, RWDO 0.000233, L-SHADE 0.00774, jSO 0.496, CMA-ES 0.496
Runtime: FEDO 0.92, DO 0.69, mDO 0.42, RWDO 0.56, L-SHADE 0.36, jSO 0.31, CMA-ES 5.66

## Ablation (2^3 factorial; V1 = DO, V8 = FEDO)
- V1 (-/-/-): D=10 5.41, D=30 5.83, D=50 5.52, D=100 5.07; overall 5.46
- V2 (PRK): D=10 5.21, D=30 4.97, D=50 5.45, D=100 5.24; overall 5.22
- V3 (HTG): D=10 2.52, D=30 2.93, D=50 2.93, D=100 3.90; overall 3.07
- V4 (IDS): D=10 6.17, D=30 6.38, D=50 6.52, D=100 6.34; overall 6.35
- V5 (PRK+HTG): D=10 3.86, D=30 3.14, D=50 3.62, D=100 3.62; overall 3.56
- V6 (PRK+IDS): D=10 5.52, D=30 5.76, D=50 5.10, D=100 5.10; overall 5.37
- V7 (HTG+IDS): D=10 3.72, D=30 4.17, D=50 4.07, D=100 4.62; overall 4.15
- V8 (PRK+HTG+IDS): D=10 3.59, D=30 2.83, D=50 2.79, D=100 2.10; overall 2.83
- CD per dimension (k=8, N=29) = 1.95; pooled CD = 0.97
- omnibus D=10: Friedman chi2(7) = 52.9, p = 3.91e-09; Iman-Davenport F = 9.9, p = 1.59e-10
- omnibus D=30: Friedman chi2(7) = 69.2, p = 2.15e-12; Iman-Davenport F = 14.5, p = 3.87e-15
- omnibus D=50: Friedman chi2(7) = 61.4, p = 7.96e-11; Iman-Davenport F = 12.1, p = 7.50e-13
- omnibus D=100: Friedman chi2(7) = 55.8, p = 1.05e-09; Iman-Davenport F = 10.6, p = 2.72e-11
- omnibus pooled (116 pairs, descriptive): chi2(7) = 221.8, p = 2.70e-44
- effects 10: PRK +0.09, HTG -2.16, IDS +0.50, PRKxHTG +0.52, PRKxIDS -0.48, HTGxIDS -0.03
- effects 30: PRK -0.66, HTG -2.47, IDS +0.57, PRKxHTG +0.09, PRKxIDS -0.33, HTGxIDS -0.10
- effects 50: PRK -0.52, HTG -2.29, IDS +0.24, PRKxHTG +0.22, PRKxIDS -0.83, HTGxIDS -0.09
- effects 100: PRK -0.97, HTG -1.88, IDS +0.09, PRKxHTG -0.43, PRKxIDS -0.91, HTGxIDS -0.48
- effects pooled: PRK -0.51, HTG -2.20, IDS +0.35, PRKxHTG +0.10, PRKxIDS -0.64, HTGxIDS -0.18

## Parameter sensitivity (D = 30, 100; 4 values each; default marked *)
- p_hub=0.05: D=30 2.59, D=100 2.86, overall 2.72
- p_hub=0.1: D=30 2.97, D=100 2.45, overall 2.71
- p_hub=0.2: D=30 2.48, D=100 2.41, overall 2.45
- p_hub=0.3: D=30 1.97, D=100 2.28, overall 2.12
  CD per dimension = 0.87, pooled CD = 0.62; chi2 D30 8.9 (p 0.031), D100 3.3 (p 0.34)
- share=0.2: D=30 2.66, D=100 3.21, overall 2.93
- share=0.5: D=30 1.83, D=100 1.72, overall 1.78
- share=0.9: D=30 2.72, D=100 2.14, overall 2.43
- share=rand: D=30 2.79, D=100 2.93, overall 2.86
  CD per dimension = 0.87, pooled CD = 0.62; chi2 D30 10.7 (p 0.014), D100 24.7 (p 1.8e-05)

## Diagnosis D1: optimum placed at distance r from the origin (D = 30, 20 runs, median final error)
- FEDO: sphere r=0 1.53e-06, r=20 1.75e-06, r=80 6.12e-06; ellipsoid r=0 7.00e+06, r=20 5.07e+06, r=80 9.03e+06; rastrigin r=0 7.96e+01, r=20 8.71e+01, r=80 5.47e+01; ackley r=0 1.34e+00, r=20 1.25e+00, r=80 1.14e+00; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 0.18
- DO: sphere r=0 1.31e-08, r=20 8.37e-04, r=80 1.24e-02; ellipsoid r=0 1.75e+06, r=20 3.55e+06, r=80 1.39e+07; rastrigin r=0 8.66e+01, r=20 1.07e+02, r=80 2.58e+02; ackley r=0 2.64e-05, r=20 4.90e+00, r=80 2.00e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 3.31
- GWO: sphere r=0 1.00e-08, r=20 8.02e+02, r=80 4.87e-01; ellipsoid r=0 5.15e+05, r=20 6.25e+06, r=80 5.48e+07; rastrigin r=0 5.78e+01, r=20 6.39e+01, r=80 2.17e+02; ackley r=0 1.00e-08, r=20 6.94e+00, r=80 2.09e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 5.86
- WOA: sphere r=0 1.00e-08, r=20 1.12e+02, r=80 5.24e+01; ellipsoid r=0 3.37e+04, r=20 5.16e+07, r=80 2.72e+08; rastrigin r=0 1.12e+02, r=20 1.36e+02, r=80 4.69e+02; ackley r=0 1.00e-08, r=20 1.34e+01, r=80 2.06e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 6.07
- HHO: sphere r=0 1.00e-08, r=20 1.96e+01, r=80 4.22e+02; ellipsoid r=0 1.00e-08, r=20 1.04e+07, r=80 2.69e+08; rastrigin r=0 1.00e-08, r=20 5.27e+01, r=80 4.52e+02; ackley r=0 1.00e-08, r=20 1.50e+01, r=80 2.08e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 11.76
- COA: sphere r=0 1.00e-08, r=20 6.18e-02, r=80 1.79e-01; ellipsoid r=0 1.00e-08, r=20 6.73e+06, r=80 2.63e+07; rastrigin r=0 1.00e-08, r=20 3.44e+01, r=80 1.96e+02; ackley r=0 1.00e-08, r=20 1.08e+01, r=80 2.04e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 10.63
- SBOA: sphere r=0 1.00e-08, r=20 1.41e-03, r=80 4.64e-03; ellipsoid r=0 4.31e+03, r=20 4.84e+06, r=80 8.93e+06; rastrigin r=0 1.34e+01, r=20 4.23e+01, r=80 1.02e+02; ackley r=0 1.00e-08, r=20 2.12e+00, r=80 3.46e+00; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 4.65
- BKA: sphere r=0 1.00e-08, r=20 2.21e+03, r=80 4.21e+00; ellipsoid r=0 1.00e-08, r=20 2.53e+06, r=80 3.77e+07; rastrigin r=0 1.00e-08, r=20 6.07e+01, r=80 3.91e+02; ackley r=0 1.00e-08, r=20 1.38e+01, r=80 2.01e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 11.94
- RBMO: sphere r=0 4.60e-04, r=20 1.51e-03, r=80 1.56e-03; ellipsoid r=0 4.57e+05, r=20 1.52e+06, r=80 2.99e+06; rastrigin r=0 4.47e+01, r=20 4.42e+01, r=80 5.71e+01; ackley r=0 1.15e+00, r=20 1.42e+00, r=80 1.32e+01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 0.68
- CPO: sphere r=0 1.00e-08, r=20 5.05e-08, r=80 1.29e-06; ellipsoid r=0 1.00e-08, r=20 1.61e+06, r=80 8.74e+06; rastrigin r=0 1.00e-08, r=20 7.62e+01, r=80 2.13e+02; ackley r=0 1.00e-08, r=20 3.93e-04, r=80 2.43e-01; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 8.69
- L-SHADE: sphere r=0 2.94e-05, r=20 2.87e-05, r=80 3.93e-05; ellipsoid r=0 2.76e+04, r=20 3.94e+04, r=80 8.10e+04; rastrigin r=0 1.05e+02, r=20 1.00e+02, r=80 7.85e+01; ackley r=0 1.61e-03, r=20 1.95e-03, r=80 6.28e-03; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 0.38
- jSO: sphere r=0 2.19e-06, r=20 1.53e-06, r=80 3.50e-06; ellipsoid r=0 1.20e+04, r=20 2.96e+04, r=80 1.17e+05; rastrigin r=0 1.17e+02, r=20 1.17e+02, r=80 1.07e+02; ackley r=0 3.24e-04, r=20 3.66e-04, r=80 1.19e-03; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 0.48
- CMA-ES: sphere r=0 1.00e-08, r=20 1.00e-08, r=80 1.00e-08; ellipsoid r=0 3.41e-07, r=20 3.46e-08, r=80 1.51e+03; rastrigin r=0 4.18e+01, r=20 3.68e+01, r=80 2.84e+01; ackley r=0 1.00e-08, r=20 1.00e-08, r=80 1.00e-08; origin-sensitivity index (mean over functions of log10(max_{r>0} median / median at r=0)) = 2.41

## Diagnoses D2/D3: instrumentation (D = 30; F1, F5, F7, F10, F13, F22; 30 runs; medians)
- at 10% of the budget: DO origin share 0.561; spread DO 9.42e-02 vs FEDO 9.07e-02; distance to best DO 8.38e-02 vs FEDO 1.11e-01; worse-than-parent DO 0.489 vs FEDO 0.449; clear share DO 0.91 vs FEDO 0.54
- at 25% of the budget: DO origin share 0.518; spread DO 6.34e-02 vs FEDO 5.93e-02; distance to best DO 4.35e-02 vs FEDO 6.15e-02; worse-than-parent DO 0.453 vs FEDO 0.440; clear share DO 0.94 vs FEDO 0.56
- at 50% of the budget: DO origin share 0.000; spread DO 3.01e-02 vs FEDO 2.49e-02; distance to best DO 9.72e-03 vs FEDO 9.39e-03; worse-than-parent DO 0.494 vs FEDO 0.406; clear share DO 0.94 vs FEDO 0.61
- at 75% of the budget: DO origin share 0.773; spread DO 9.81e-03 vs FEDO 3.78e-03; distance to best DO 5.43e-03 vs FEDO 4.52e-04; worse-than-parent DO 0.482 vs FEDO 0.377; clear share DO 0.92 vs FEDO 0.63
- at 90% of the budget: DO origin share 0.951; spread DO 1.52e-03 vs FEDO 1.45e-04; distance to best DO 1.01e-03 vs FEDO 1.27e-05; worse-than-parent DO 0.445 vs FEDO 0.348; clear share DO 0.94 vs FEDO 0.66
- at 98% of the budget: DO origin share 0.997; spread DO 1.08e-04 vs FEDO 6.31e-07; distance to best DO 6.45e-05 vs FEDO 5.21e-07; worse-than-parent DO 0.432 vs FEDO 0.272; clear share DO 0.93 vs FEDO 0.74
- mean landing success over the run: DO clear 0.527, DO rainy 0.482; FEDO clear 0.494, FEDO rainy 0.763
- DO share of clear-weather generations over the run: 0.932 (theory: P(randn<1.5) = 0.933)
- P(success | last succeeded) DO 0.407, P(success | last failed) DO 0.685; FEDO 0.494 / 0.763

## Applications
- DPS-1: N=20 students, T=4 terms, D=20, menu L=12, seats LR/FP/TE/IE/II = [np.int64(6), np.int64(6), np.int64(4), np.int64(3), np.int64(4)], generator seed 101; goal shares [11, 4, 0, 5]
- DPS-2: N=40 students, T=4 terms, D=40, menu L=12, seats LR/FP/TE/IE/II = [np.int64(12), np.int64(12), np.int64(8), np.int64(6), np.int64(8)], generator seed 102; goal shares [14, 13, 6, 7]
- DPS-3: N=80 students, T=4 terms, D=80, menu L=12, seats LR/FP/TE/IE/II = [np.int64(24), np.int64(24), np.int64(16), np.int64(12), np.int64(16)], generator seed 103; goal shares [38, 18, 14, 10]
- DPS-4: N=120 students, T=4 terms, D=120, menu L=12, seats LR/FP/TE/IE/II = [np.int64(36), np.int64(36), np.int64(24), np.int64(18), np.int64(24)], generator seed 104; goal shares [55, 26, 18, 21]
- VGPM-1: N=30 graduates, M=18 positions, 35 seats, Q=6 regions (seats urban/county/remote [14, 16, 5]), D=30, L=10, seed 201; sectors of seats [17, 9, 1, 8]
- VGPM-2: N=60 graduates, M=36 positions, 69 seats, Q=9 regions (seats urban/county/remote [33, 21, 15]), D=60, L=10, seed 202; sectors of seats [34, 21, 5, 9]
- VGPM-3: N=120 graduates, M=67 positions, 138 seats, Q=12 regions (seats urban/county/remote [54, 41, 43]), D=120, L=10, seed 203; sectors of seats [82, 22, 19, 15]
- VGPM-4: N=200 graduates, M=110 positions, 230 seats, Q=15 regions (seats urban/county/remote [77, 58, 95]), D=200, L=10, seed 204; sectors of seats [116, 35, 39, 40]
- DPS-1: FEDO 0.9782±0.0019 (best 0.9814, rank 2), DO 0.9758±0.0035 (best 0.9803, rank 5), GWO 0.9758±0.0026 (best 0.9797, rank 6), WOA 0.9631±0.0080 (best 0.9761, rank 10), HHO 0.9666±0.0069 (best 0.9777, rank 9), COA 0.9735±0.0039 (best 0.9786, rank 7), SBOA 0.9781±0.0022 (best 0.9819, rank 3), BKA 0.9699±0.0067 (best 0.9775, rank 8), RBMO 0.9764±0.0021 (best 0.9804, rank 4), CPO 0.9794±0.0012 (best 0.9821, rank 1)
  rules: coordinated_greedy 0.9469, self_selected 0.8580, menu_first_come 0.8298, uniform_curriculum 0.3331; Wilcoxon FEDO vs others: +++++=++-
- DPS-2: FEDO 0.9383±0.0018 (best 0.9410, rank 1), DO 0.9298±0.0042 (best 0.9393, rank 6), GWO 0.9295±0.0042 (best 0.9363, rank 7), WOA 0.9199±0.0058 (best 0.9286, rank 9), HHO 0.9195±0.0048 (best 0.9258, rank 10), COA 0.9315±0.0048 (best 0.9395, rank 5), SBOA 0.9358±0.0025 (best 0.9403, rank 2), BKA 0.9257±0.0042 (best 0.9322, rank 8), RBMO 0.9324±0.0022 (best 0.9354, rank 4), CPO 0.9344±0.0016 (best 0.9379, rank 3)
  rules: coordinated_greedy 0.9003, self_selected 0.8522, menu_first_come 0.8232, uniform_curriculum 0.3951; Wilcoxon FEDO vs others: +++++++++
- DPS-3: FEDO 0.9413±0.0016 (best 0.9443, rank 1), DO 0.9319±0.0023 (best 0.9355, rank 7), GWO 0.9343±0.0014 (best 0.9366, rank 5), WOA 0.9240±0.0021 (best 0.9279, rank 10), HHO 0.9245±0.0021 (best 0.9295, rank 9), COA 0.9334±0.0019 (best 0.9365, rank 6), SBOA 0.9392±0.0020 (best 0.9431, rank 2), BKA 0.9277±0.0020 (best 0.9318, rank 8), RBMO 0.9349±0.0017 (best 0.9382, rank 4), CPO 0.9385±0.0010 (best 0.9400, rank 3)
  rules: coordinated_greedy 0.9065, self_selected 0.9055, menu_first_come 0.8840, uniform_curriculum 0.4044; Wilcoxon FEDO vs others: +++++++++
- DPS-4: FEDO 0.9644±0.0017 (best 0.9676, rank 1), DO 0.9546±0.0032 (best 0.9587, rank 6), GWO 0.9571±0.0026 (best 0.9615, rank 4), WOA 0.9434±0.0034 (best 0.9494, rank 9), HHO 0.9430±0.0046 (best 0.9501, rank 10), COA 0.9532±0.0040 (best 0.9607, rank 7), SBOA 0.9599±0.0024 (best 0.9645, rank 2), BKA 0.9505±0.0031 (best 0.9554, rank 8), RBMO 0.9553±0.0018 (best 0.9589, rank 5), CPO 0.9579±0.0014 (best 0.9620, rank 3)
  rules: coordinated_greedy 0.9289, self_selected 0.9306, menu_first_come 0.9051, uniform_curriculum 0.3981; Wilcoxon FEDO vs others: +++++++++
- DPS mean rank over 4 instances: FEDO 1.25, DO 6.00, GWO 5.50, WOA 9.50, HHO 9.50, COA 6.25, SBOA 2.25, BKA 8.00, RBMO 4.25, CPO 2.50
- VGPM-1: FEDO 1.0649±0.0038 (best 1.0735, rank 1), DO 1.0593±0.0059 (best 1.0703, rank 4), GWO 1.0570±0.0050 (best 1.0652, rank 6), WOA 1.0400±0.0072 (best 1.0554, rank 10), HHO 1.0414±0.0062 (best 1.0532, rank 9), COA 1.0557±0.0050 (best 1.0661, rank 7), SBOA 1.0623±0.0045 (best 1.0693, rank 2), BKA 1.0486±0.0069 (best 1.0597, rank 8), RBMO 1.0587±0.0049 (best 1.0672, rank 5), CPO 1.0623±0.0026 (best 1.0692, rank 3)
  rules: hardship_premium 1.0544, best_fit_assignment 1.0288, preference_first 0.9892; Wilcoxon FEDO vs others: +++++++++
- VGPM-2: FEDO 1.0888±0.0032 (best 1.0946, rank 1), DO 1.0802±0.0050 (best 1.0904, rank 5), GWO 1.0803±0.0058 (best 1.0902, rank 4), WOA 1.0581±0.0078 (best 1.0722, rank 10), HHO 1.0601±0.0062 (best 1.0724, rank 9), COA 1.0752±0.0057 (best 1.0871, rank 7), SBOA 1.0860±0.0035 (best 1.0920, rank 2), BKA 1.0702±0.0091 (best 1.0837, rank 8), RBMO 1.0798±0.0049 (best 1.0904, rank 6), CPO 1.0820±0.0024 (best 1.0887, rank 3)
  rules: hardship_premium 1.0929, best_fit_assignment 1.0494, preference_first 1.0519; Wilcoxon FEDO vs others: +++++++++
- VGPM-3: FEDO 1.0676±0.0015 (best 1.0708, rank 1), DO 1.0567±0.0029 (best 1.0635, rank 6), GWO 1.0587±0.0044 (best 1.0673, rank 4), WOA 1.0469±0.0031 (best 1.0514, rank 10), HHO 1.0474±0.0031 (best 1.0528, rank 9), COA 1.0554±0.0041 (best 1.0615, rank 7), SBOA 1.0625±0.0025 (best 1.0690, rank 2), BKA 1.0526±0.0034 (best 1.0617, rank 8), RBMO 1.0572±0.0023 (best 1.0639, rank 5), CPO 1.0590±0.0015 (best 1.0617, rank 3)
  rules: hardship_premium 1.0947, best_fit_assignment 1.0688, preference_first 1.0478; Wilcoxon FEDO vs others: +++++++++
- VGPM-4: FEDO 1.0914±0.0015 (best 1.0942, rank 1), DO 1.0826±0.0018 (best 1.0857, rank 6), GWO 1.0833±0.0049 (best 1.0893, rank 3), WOA 1.0763±0.0021 (best 1.0804, rank 10), HHO 1.0764±0.0021 (best 1.0799, rank 9), COA 1.0823±0.0020 (best 1.0863, rank 7), SBOA 1.0866±0.0022 (best 1.0903, rank 2), BKA 1.0773±0.0024 (best 1.0823, rank 8), RBMO 1.0830±0.0021 (best 1.0874, rank 5), CPO 1.0831±0.0011 (best 1.0864, rank 4)
  rules: hardship_premium 1.1016, best_fit_assignment 1.1009, preference_first 1.0605; Wilcoxon FEDO vs others: +++++++++
- VGPM mean rank over 4 instances: FEDO 1.00, DO 5.25, GWO 4.25, WOA 10.00, HHO 9.00, COA 7.00, SBOA 2.00, BKA 8.00, RBMO 5.25, CPO 3.25
- VGPM warm start (first individual = hardship-premium placement; candidate lists contain the rule's position):
  VGPM-1: rule 1.0544; FEDO 1.0644 (+0.95%, rank 10), DO 1.0720 (+1.67%, rank 3), GWO 1.0662 (+1.11%, rank 9), WOA 1.0696 (+1.44%, rank 7), HHO 1.0674 (+1.24%, rank 8), COA 1.0727 (+1.73%, rank 1), SBOA 1.0704 (+1.52%, rank 5), BKA 1.0726 (+1.72%, rank 2), RBMO 1.0707 (+1.55%, rank 4), CPO 1.0699 (+1.47%, rank 6)
  VGPM-2: rule 1.0929; FEDO 1.0947 (+0.16%, rank 10), DO 1.1042 (+1.03%, rank 1), GWO 1.1012 (+0.75%, rank 7), WOA 1.1011 (+0.75%, rank 8), HHO 1.0981 (+0.47%, rank 9), COA 1.1038 (+1.00%, rank 4), SBOA 1.1041 (+1.02%, rank 2), BKA 1.1028 (+0.91%, rank 5), RBMO 1.1039 (+1.00%, rank 3), CPO 1.1018 (+0.81%, rank 6)
  VGPM-3: rule 1.0947; FEDO 1.0956 (+0.09%, rank 10), DO 1.1125 (+1.63%, rank 1), GWO 1.1102 (+1.42%, rank 6), WOA 1.1095 (+1.35%, rank 7), HHO 1.1062 (+1.05%, rank 9), COA 1.1125 (+1.62%, rank 4), SBOA 1.1125 (+1.63%, rank 2), BKA 1.1125 (+1.63%, rank 3), RBMO 1.1123 (+1.61%, rank 5), CPO 1.1093 (+1.34%, rank 8)
  VGPM-4: rule 1.1016; FEDO 1.1016 (+0.00%, rank 10), DO 1.1047 (+0.28%, rank 2), GWO 1.1034 (+0.16%, rank 5), WOA 1.1026 (+0.08%, rank 8), HHO 1.1022 (+0.05%, rank 9), COA 1.1043 (+0.24%, rank 4), SBOA 1.1051 (+0.31%, rank 1), BKA 1.1033 (+0.15%, rank 6), RBMO 1.1047 (+0.28%, rank 3), CPO 1.1029 (+0.11%, rank 7)
- Development evidence for the warm-start limitation (VGPM-dev, CEC2014, not reported as results): hub pool with the best-so-far site: seeded VGPM-dev 1.0885 -> 1.0931 (1.0952 with ties counted as success) vs DO 1.0949; but cold start worse: CEC2014 D=30 mean rank 2.17 vs 1.80 (2.03 with ties), DPS-dev 0.9097 vs 0.9143, VGPM-dev 1.0753 vs 1.0864.
- Key-encoding diagnostic: share of hardship-premium placements inside the top-10 candidate lists: VGPM-1 1.00, VGPM-2 0.77, VGPM-3 0.58, VGPM-4 0.65 (dev 0.78). Longer lists (L=30, all positions) lowered every optimiser's result on VGPM-dev/VGPM-3 (FEDO 1.0669 -> 1.0662 -> 1.0467 on VGPM-3; DO 1.0547 -> 1.0321 -> 0.9813).
- Incentive-design reformulation explored in development (subsidy table + exact assignment): all optimisers beat the best rule on VGPM-dev by about 0.2% (FEDO 1.0931, DO 1.0939, CPO 1.0931, rule 1.0910); priority-point formulation: optimisers beat the rule (VGPM-3 SBOA 1.1127 vs rule 1.0947) but FEDO not best (1.0950). Not part of the reported model.
- DPS read-out (best FEDO run vs rules): 
  DPS-3 FEDO: J 0.9443, mean readiness 0.888, 10th pct 0.761, min 0.627, Gini 0.055, social value 0.280, theory->practice share 0.91
  DPS-3 coordinated_greedy: J 0.9065, mean readiness 0.848, 10th pct 0.707, min 0.597, Gini 0.063, social value 0.298, theory->practice share 0.66
  DPS-3 self_selected: J 0.9055, mean readiness 0.864, 10th pct 0.718, min 0.642, Gini 0.062, social value 0.242, theory->practice share 0.75
  DPS-3 menu_first_come: J 0.8840, mean readiness 0.847, 10th pct 0.683, min 0.235, Gini 0.090, social value 0.273, theory->practice share 0.89
  DPS-3 uniform_curriculum: J 0.4044, mean readiness 0.488, 10th pct 0.284, min 0.183, Gini 0.193, social value 0.042, theory->practice share 0.42
  DPS-3 activity mix by term (AC, LR, FP, TE, IE, II) FEDO [[40, 1, 22, 16, 1, 0], [23, 15, 24, 16, 2, 0], [26, 11, 13, 16, 0, 14], [9, 15, 23, 16, 4, 13]]; coordinated greedy [[32, 3, 24, 16, 5, 0], [21, 10, 24, 16, 9, 0], [16, 7, 20, 16, 5, 16], [18, 18, 17, 16, 5, 6]]; seats [80, 24, 24, 16, 12, 16]
  DPS-4 FEDO: J 0.9676, mean readiness 0.905, 10th pct 0.798, min 0.707, Gini 0.047, social value 0.287, theory->practice share 0.91
  DPS-4 coordinated_greedy: J 0.9289, mean readiness 0.866, 10th pct 0.758, min 0.674, Gini 0.054, social value 0.300, theory->practice share 0.62
  DPS-4 self_selected: J 0.9306, mean readiness 0.881, 10th pct 0.777, min 0.697, Gini 0.051, social value 0.251, theory->practice share 0.73
  DPS-4 menu_first_come: J 0.9051, mean readiness 0.866, 10th pct 0.710, min 0.338, Gini 0.082, social value 0.268, theory->practice share 0.85
  DPS-4 uniform_curriculum: J 0.3981, mean readiness 0.489, 10th pct 0.273, min 0.161, Gini 0.207, social value 0.043, theory->practice share 0.44
  DPS-4 activity mix by term (AC, LR, FP, TE, IE, II) FEDO [[55, 3, 28, 24, 10, 0], [40, 17, 36, 24, 3, 0], [26, 23, 22, 24, 1, 24], [9, 23, 36, 24, 7, 21]]; coordinated greedy [[38, 5, 36, 24, 17, 0], [32, 16, 36, 24, 12, 0], [26, 11, 27, 24, 8, 24], [21, 32, 22, 24, 6, 15]]; seats [120, 36, 36, 24, 18, 24]
- VGPM read-out (best FEDO run vs rules):
  VGPM-3 FEDO: J 1.0708, retention 0.833 (remote 0.820), public value 0.437, satisfaction 0.812, equity 0.893, remote seats filled 25/43, isolated in remote 0, sector counts [64, 22, 19, 15], fill urban/county/remote [1.0, 1.0, 0.58]
  VGPM-3 best_fit_assignment: J 1.0688, retention 0.840 (remote 0.826), public value 0.447, satisfaction 0.818, equity 0.873, remote seats filled 25/43, isolated in remote 0, sector counts [64, 22, 19, 15], fill urban/county/remote [1.0, 1.0, 0.58]
  VGPM-3 hardship_premium: J 1.0947, retention 0.824 (remote 0.801), public value 0.463, satisfaction 0.795, equity 0.931, remote seats filled 37/43, isolated in remote 0, sector counts [70, 19, 16, 15], fill urban/county/remote [0.78, 1.0, 0.86], mu 0.3
  VGPM-3 preference_first: J 1.0478, retention 0.790 (remote 0.676), public value 0.416, satisfaction 0.753, equity 0.927, remote seats filled 34/43, isolated in remote 0, sector counts [64, 22, 19, 15], fill urban/county/remote [0.94, 0.85, 0.79]
  VGPM-4 FEDO: J 1.0942, retention 0.830 (remote 0.813), public value 0.433, satisfaction 0.823, equity 0.932, remote seats filled 65/95, isolated in remote 0, sector counts [94, 35, 37, 34], fill urban/county/remote [1.0, 1.0, 0.68]
  VGPM-4 best_fit_assignment: J 1.1009, retention 0.845 (remote 0.840), public value 0.442, satisfaction 0.834, equity 0.926, remote seats filled 65/95, isolated in remote 0, sector counts [88, 35, 39, 38], fill urban/county/remote [1.0, 1.0, 0.68]
  VGPM-4 hardship_premium: J 1.1016, retention 0.843 (remote 0.838), public value 0.444, satisfaction 0.833, equity 0.927, remote seats filled 67/95, isolated in remote 0, sector counts [89, 35, 39, 37], fill urban/county/remote [0.97, 1.0, 0.71], mu 0.16
  VGPM-4 preference_first: J 1.0605, retention 0.790 (remote 0.707), public value 0.411, satisfaction 0.774, equity 0.936, remote seats filled 74/95, isolated in remote 0, sector counts [89, 35, 39, 37], fill urban/county/remote [0.96, 0.9, 0.78]
- Linked campus-to-society experiment (DPS-3 cohort of 80, matched in a VGPM instance with 12 regions, seed 303; FEDO matching 10 runs):
  pathways FEDO: mean competences [0.645, 0.7, 0.601, 0.657, 0.608]; FEDO matching J 1.1921±0.0025, public value 0.5752, retention 0.866, equity 0.954; rules best_fit_assignment J 1.1491 PV 0.5517, hardship_premium J 1.1867 PV 0.5923
  pathways coordinated_greedy: mean competences [0.624, 0.689, 0.597, 0.661, 0.605]; FEDO matching J 1.1835±0.0020, public value 0.5692, retention 0.862, equity 0.948; rules best_fit_assignment J 1.1399 PV 0.5425, hardship_premium J 1.1829 PV 0.5852
  pathways menu_first_come: mean competences [0.653, 0.688, 0.614, 0.649, 0.601]; FEDO matching J 1.1881±0.0021, public value 0.5702, retention 0.865, equity 0.953; rules best_fit_assignment J 1.1477 PV 0.5498, hardship_premium J 1.1859 PV 0.5857
  pathways uniform_curriculum: mean competences [0.755, 0.556, 0.572, 0.493, 0.51]; FEDO matching J 1.1214±0.0042, public value 0.4797, retention 0.843, equity 0.936; rules best_fit_assignment J 1.0865 PV 0.4638, hardship_premium J 1.1267 PV 0.4989
- Behavioural sensitivity (FEDO, 10 runs; rules):
  VGPM:b5=0.0: FEDO 1.0160±0.0013; best_fit_assignment 1.0198, hardship_premium 1.0236
  VGPM:b5=1.0: FEDO 1.0673±0.0015; best_fit_assignment 1.0688, hardship_premium 1.0947
  VGPM:b5=2.0: FEDO 1.1010±0.0015; best_fit_assignment 1.0988, hardship_premium 1.1388
  VGPM:b3=1.5: FEDO 1.0967±0.0037; best_fit_assignment 1.0826, hardship_premium 1.1095
  VGPM:b3=2.5: FEDO 1.0673±0.0015; best_fit_assignment 1.0688, hardship_premium 1.0947
  VGPM:b3=3.5: FEDO 1.0476±0.0028; best_fit_assignment 1.0510, hardship_premium 1.0632
  DPS:zeta=0.0: FEDO 0.8913±0.0020; coordinated_greedy 0.8809, menu_first_come 0.8244
  DPS:zeta=0.3: FEDO 0.9418±0.0019; coordinated_greedy 0.9065, menu_first_come 0.8840
  DPS:zeta=0.6: FEDO 0.9934±0.0012; coordinated_greedy 0.9300, menu_first_come 0.9604

## Full CEC2017 budget (10,000 D FEs; 10 runs; D = 10, 30, 50, 100; complete)
Same eight algorithms and seeds as Section 5.7; population rules unchanged (L-SHADE/jSO/CMA-ES scale with D as their sources prescribe); ranks of per-function mean errors.
- D=10: mean ranks FEDO 6.57, DO 7.48, SBOA 5.09, RBMO 5.50, CPO 3.22, L-SHADE 2.41, jSO 1.86, CMA-ES 3.86; Friedman chi2(7) = 134.7, p = 6.57e-26; Iman-Davenport F = 55.2, p = 4.80e-43; CD = 1.95
  Holm (control FEDO) adjusted p: DO 0.193, SBOA 0.0635, RBMO 0.193, CPO 9.98e-07*, L-SHADE 6.3e-10*, jSO 1.77e-12*, CMA-ES 0.000103*
  W/T/L FEDO vs DO 15/11/3, SBOA 1/13/15, RBMO 1/15/13, CPO 1/3/25, L-SHADE 0/2/27, jSO 0/2/27, CMA-ES 2/5/22
  functions with the lowest mean error: FEDO 2, RBMO 2, CPO 3, L-SHADE 7, jSO 11, CMA-ES 4
- D=30: mean ranks FEDO 5.76, DO 7.86, SBOA 5.93, RBMO 5.36, CPO 3.84, L-SHADE 2.12, jSO 1.71, CMA-ES 3.41; Friedman chi2(7) = 148.6, p = 7.89e-29; Iman-Davenport F = 76.5, p = 1.19e-52; CD = 1.95
  Holm (control FEDO) adjusted p: DO 0.0043*, SBOA 1, RBMO 1, CPO 0.00879*, L-SHADE 9.33e-08*, jSO 2.1e-09*, CMA-ES 0.00134*
  W/T/L FEDO vs DO 22/7/0, SBOA 5/18/6, RBMO 6/13/10, CPO 2/11/16, L-SHADE 1/1/27, jSO 0/1/28, CMA-ES 2/5/22
  functions with the lowest mean error: RBMO 1, CPO 3, L-SHADE 9, jSO 14, CMA-ES 2
- D=50: mean ranks FEDO 4.97, DO 7.66, SBOA 6.21, RBMO 5.64, CPO 4.93, L-SHADE 1.83, jSO 1.66, CMA-ES 3.12; Friedman chi2(7) = 153.2, p = 8.50e-30; Iman-Davenport F = 86.2, p = 2.19e-56; CD = 1.95
  Holm (control FEDO) adjusted p: DO 0.000145*, SBOA 0.161, RBMO 0.592, CPO 0.957, L-SHADE 6.43e-06*, jSO 1.86e-06*, CMA-ES 0.0165*
  W/T/L FEDO vs DO 26/2/1, SBOA 16/11/2, RBMO 13/10/6, CPO 7/13/9, L-SHADE 1/4/24, jSO 0/3/26, CMA-ES 4/3/22
  functions with the lowest mean error: FEDO 1, RBMO 1, L-SHADE 11, jSO 13, CMA-ES 3
- D=100: mean ranks FEDO 4.38, DO 7.69, SBOA 6.28, RBMO 5.93, CPO 4.86, L-SHADE 2.07, jSO 1.83, CMA-ES 2.97; Friedman chi2(7) = 149.5, p = 5.21e-29; Iman-Davenport F = 78.2, p = 2.54e-53; CD = 1.95
  Holm (control FEDO) adjusted p: DO 1.86e-06*, SBOA 0.0128*, RBMO 0.0476*, CPO 0.453, L-SHADE 0.00164*, jSO 0.000437*, CMA-ES 0.0559
  W/T/L FEDO vs DO 27/1/1, SBOA 19/5/5, RBMO 20/2/7, CPO 15/5/9, L-SHADE 4/2/23, jSO 2/5/22, CMA-ES 5/4/20
  functions with the lowest mean error: FEDO 3, L-SHADE 9, jSO 12, CMA-ES 5
- pooled over the 116 function-dimension pairs of D = 10, 30, 50, 100 (descriptive): mean ranks FEDO 5.42, DO 7.67, SBOA 5.88, RBMO 5.61, CPO 4.22, L-SHADE 2.11, jSO 1.76, CMA-ES 3.34
- W/T/L totals FEDO vs DO 90/21/5, SBOA 41/47/28, RBMO 40/40/36, CPO 25/32/59, L-SHADE 6/9/101, jSO 2/11/103, CMA-ES 13/17/86
- cells (of 116) whose mean error at 10,000 D FEs is lower by more than a tenth than at 30,000 FEs: FEDO 92, DO 81, SBOA 86, RBMO 95, CPO 101, L-SHADE 98, jSO 99, CMA-ES 89
- same eight algorithms at 30,000 FEs (30 runs), D=10: mean ranks FEDO 6.90, DO 7.62, SBOA 5.48, RBMO 5.07, CPO 2.84, L-SHADE 2.26, jSO 1.95, CMA-ES 3.88
- same eight algorithms at 30,000 FEs (30 runs), D=30: mean ranks FEDO 5.28, DO 7.48, SBOA 4.76, RBMO 4.93, CPO 4.76, L-SHADE 3.52, jSO 2.69, CMA-ES 2.59
- same eight algorithms at 30,000 FEs (30 runs), D=50: mean ranks FEDO 4.28, DO 6.59, SBOA 4.52, RBMO 4.93, CPO 5.31, L-SHADE 4.72, jSO 3.59, CMA-ES 2.07
- same eight algorithms at 30,000 FEs (30 runs), D=100: mean ranks FEDO 3.55, DO 5.69, SBOA 4.55, RBMO 4.45, CPO 5.07, L-SHADE 5.66, jSO 4.21, CMA-ES 2.83

## Benchmark implementation checks
- fedo/cec2017.py against the official CEC2017 C code compiled on Windows (tests/cec17_official_build, zig 0.16 clang): 116 function-dimension pairs, 271 points each (200 uniform, 50 near the shift vector, the shift vector, 20 on box faces); worst relative difference 2.8e-13; official f(o) - f* = 0 exactly on 28/29 (D=10), 28/29 (D=30), 27/29 (D=50), 27/29 (D=100) functions (non-zero: F9, the Levy residual of the official code, 1.443 to 9.619; F10 at D = 50/100, at most 1.1e-10); the NumPy port gives the same residuals.
- Re-running stored cells after moving the code base to a second machine (tests/repro_check_env.py; FEDO, DO, CMA-ES, CPO, SBOA, RBMO, L-SHADE, jSO; two seeds each) reproduced the stored final errors bit for bit.

# Stagnant share of the run (Section 5.7): fraction of the budget after the last change of the best error in its fourth significant figure; medians over runs and functions; D = 10, 30, 50, 100

- D=10 (30,000 FEs -> 10,000 D FEs): FEDO 0.25 -> 0.28; DO 0.03 -> 0.03; SBOA 0.03 -> 0.36; RBMO 0.28 -> 0.36; CPO 0.02 -> 0.60; L-SHADE 0.01 -> 0.22; jSO 0.03 -> 0.27; CMA-ES 0.62 -> 0.62
- D=30 (30,000 FEs -> 10,000 D FEs): FEDO 0.07 -> 0.17; DO 0.02 -> 0.02; SBOA 0.02 -> 0.37; RBMO 0.29 -> 0.31; CPO 0.02 -> 0.58; L-SHADE 0.01 -> 0.01; jSO 0.01 -> 0.03; CMA-ES 0.36 -> 0.65
- D=50 (30,000 FEs -> 10,000 D FEs): FEDO 0.06 -> 0.18; DO 0.01 -> 0.01; SBOA 0.02 -> 0.35; RBMO 0.32 -> 0.36; CPO 0.02 -> 0.54; L-SHADE 0.01 -> 0.01; jSO 0.01 -> 0.02; CMA-ES 0.14 -> 0.66
- D=100 (30,000 FEs -> 10,000 D FEs): FEDO 0.04 -> 0.11; DO 0.01 -> 0.01; SBOA 0.01 -> 0.02; RBMO 0.38 -> 0.44; CPO 0.02 -> 0.23; L-SHADE 0.01 -> 0.01; jSO 0.01 -> 0.03; CMA-ES 0.04 -> 0.56
- FEDO: function-dimension pairs whose median stagnant share grows by more than 0.05 at the full budget: 58 of 116
- DO: function-dimension pairs whose median stagnant share grows by more than 0.05 at the full budget: 22 of 116

# Section 5.4 figure read-offs (30 runs, 30,000 FEs; computed from results/cec2017)

- conv D=30 F1: FEDO mean curve above DO's at 10/100 checkpoints; final mean-error rank of FEDO 2 of 10 (DO 5)
- conv D=30 F3: FEDO mean curve above DO's at 100/100 checkpoints; final mean-error rank of FEDO 9 of 10 (DO 2)
- conv D=100 F1: FEDO mean curve above DO's at 8/100 checkpoints; final mean-error rank of FEDO 1 of 10 (DO 2)
- conv D=100 F3: FEDO mean curve above DO's at 100/100 checkpoints; final mean-error rank of FEDO 10 of 10 (DO 7)
- conv D=100 F7: FEDO mean-error rank 5 of 10 at 20% of the budget, 1 at 50%, 1 at the end
- conv D=100 F10: FEDO mean-error rank 5 of 10 at 20% of the budget, 1 at 50%, 1 at the end
- conv D=100 F22: FEDO mean-error rank 5 of 10 at 20% of the budget, 1 at 50%, 1 at the end
- box D=100 F1: lowest median FEDO; FEDO IQR [8.076e+06, 1.408e+07], DO IQR [8.568e+07, 1.161e+08]; FEDO Q3 below DO Q1: True
- box D=100 F5: lowest median FEDO; FEDO IQR [412.7, 485.5], DO IQR [765, 926.9]; FEDO Q3 below DO Q1: True
- box D=100 F10: lowest median FEDO; FEDO IQR [1.229e+04, 1.381e+04], DO IQR [1.511e+04, 1.786e+04]; FEDO Q3 below DO Q1: True
- box D=100 F12: lowest median CPO; FEDO IQR [1.395e+08, 2.179e+08], DO IQR [2.367e+08, 3.395e+08]; FEDO Q3 below DO Q1: True
- box D=100 F16: lowest median FEDO; FEDO IQR [3713, 4652], DO IQR [4721, 5884]; FEDO Q3 below DO Q1: True; SBOA IQR [3697, 4612]
- box D=100 F22: lowest median FEDO; FEDO IQR [1.308e+04, 1.495e+04], DO IQR [1.681e+04, 1.958e+04]; FEDO Q3 below DO Q1: True
- box D=100 F26: lowest median FEDO; FEDO IQR [7622, 8541], DO IQR [1.951e+04, 2.151e+04]; FEDO Q3 below DO Q1: True
- box D=100 F30: lowest median CPO; FEDO IQR [3.495e+06, 7.864e+06], DO IQR [1.627e+07, 3.704e+07]; FEDO Q3 below DO Q1: True
- heatmap D=50 hybrid first places (lowest mean error): F11 DO, F12 CPO, F13 CPO, F14 RBMO, F15 CPO, F16 SBOA, F17 SBOA, F18 RBMO, F19 CPO, F20 SBOA
- heatmap D=100 hybrid first places (lowest mean error): F11 DO, F12 CPO, F13 CPO, F14 RBMO, F15 CPO, F16 SBOA, F17 SBOA, F18 RBMO, F19 CPO, F20 SBOA

## Addenda (labels and provenance)
- Behavioural and synergy sensitivity runs use VGPM-3 (b5 in {0, 1, 2}; b3 in {1.5, 2.5, 3.5}; defaults b5 = 1, b3 = 2.5) and DPS-3 (zeta in {0, 0.3, 0.6}; default 0.3); FEDO 10 runs each at 30,000 FEs.
- Candidate-list diagnostic (L = 10, 30, all positions): development runs with 3 runs per setting (seeds 1-3), on VGPM-dev and VGPM-3; not the 30-run results of the main table.
- Per-term categorical DPS encoding (first formulation, design log): on DPS-dev the coordinated-greedy rule scored 0.878 while FEDO (generational variant) reached 0.854 and SBOA 0.843; with pathway menus FEDO 0.917, SBOA 0.912, DO 0.907.
- Warm-start gains over the hardship-premium placement: DO/COA/SBOA/BKA/RBMO +0.91% to +1.73% on VGPM-1 to VGPM-3 and +0.15% to +0.31% on VGPM-4; FEDO +0.00% to +0.95% (rank 10 on all four).
- Ranks at D = 10 among the ten swarm algorithms: CPO 1.14, RBMO 2.62, SBOA 2.97, FEDO 5.17 (fourth), COA 5.69, DO 6.28, BKA 6.31, GWO 6.55, HHO 8.93, WOA 9.34. At D = 30: RBMO 2.66, SBOA 2.69, CPO 2.76, FEDO 3.21 (fourth).
- The framework figure (fig:framework) exists as a vector drawing (figvec/fig14_framework.*).
- Development runs (design/design_log.md): CEC2014 in the opfunu 1.0.1 implementation (not validated in this study), D = 30, 3-4 runs per setting, 30,000 FEs; application development instances DPS-dev (40 students, seed 902) and VGPM-dev (60 graduates, 9 regions, seed 903); the number of runs per setting on DPS-dev and VGPM-dev is not recorded (few, as for CEC2014). Axis-mask development: on DPS-dev/VGPM-dev a fixed mask with cr 0.5 gave 0.854/1.0883 against 0.832/1.0763 without the mask; on CEC2014 (run 5, 4 runs) the share settings 0.9, 0.5, U(0,1) and no mask differed within run-to-run noise.
- DO port source (specs/do.md): DO.m read from the public GitHub repository Demas-George/Algorithms-matlab-python (Git blob f50b2d81; release v1.0.4 or later of MathWorks File Exchange entry 114680).
- Hardware/software of the reported runs: AMD Ryzen 5 5600 (6 cores, 12 threads), 16 GB RAM, Windows 10 Pro, Python 3.13, NumPy 2.5.4, SciPy 1.18.1, numba 0.68.0, pycma 4.5.0 (identical on the second machine used for the D = 50/100 full-budget runs).
- Adopted axis mask (s_i ~ U(0,1)) in development (results/dev/apps5.txt): DPS-dev 0.8489, VGPM-dev 1.0860, both above the no-mask setting (0.832 / 1.0763).
- Population rules and generations at 30,000 FEs (lshade.py / jso.py rule N_{G+1} = round((4 - N_init)/MAX_NFE * NFE + N_init)): L-SHADE N_init = 18D = 180/540/900/1800 and about 647/271/178/98 generations at D = 10/30/50/100; jSO N_init = round(25 sqrt(D) ln D) = 182/466/692/1151 and about 642/306/222/145 generations; CMA-ES samples 4 + floor(3 ln D) = 10/14/15/17 per iteration. DO and the swarm algorithms with N = 30 run 1000 generations (30,000/30); CPO's minimum population, 120 for an initial 130 in its released code, is scaled in the same ratio to 28 for N = 30 (specs/cpo.md). Official CEC2017 C code readme dated 29 June 2017 (tests/data/cec2017_official/PROVENANCE.txt).