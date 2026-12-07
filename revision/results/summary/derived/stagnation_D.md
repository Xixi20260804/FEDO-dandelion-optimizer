# Group D helper read-out (rev1/draft/tmp/stagnation_D.py)

## Stagnant share, medians over 30 runs x 29 functions (30,000 FEs -> 10,000 D FEs)
- D=10: FEDO 0.25 -> 0.27; DO 0.03 -> 0.03; SBOA 0.03 -> 0.37; RBMO 0.28 -> 0.34; CPO 0.02 -> 0.60; L-SHADE 0.01 -> 0.22; jSO 0.03 -> 0.26; CMA-ES 0.62 -> 0.65; HTG-only 0.05 -> 0.09; mDO 0.02 -> 0.02; RWDO 0.02 -> 0.02
- D=30: FEDO 0.08 -> 0.17; DO 0.02 -> 0.02; SBOA 0.02 -> 0.35; RBMO 0.29 -> 0.31; CPO 0.02 -> 0.59; L-SHADE 0.01 -> 0.01; jSO 0.01 -> 0.02; CMA-ES 0.37 -> 0.61; HTG-only 0.01 -> 0.02; mDO 0.02 -> 0.01; RWDO 0.01 -> 0.01
- D=50: FEDO 0.06 -> 0.17; DO 0.01 -> 0.01; SBOA 0.02 -> 0.35; RBMO 0.33 -> 0.37; CPO 0.02 -> 0.54; L-SHADE 0.01 -> 0.01; jSO 0.01 -> 0.02; CMA-ES 0.12 -> 0.61; HTG-only 0.01 -> 0.01; mDO 0.02 -> 0.01; RWDO 0.01 -> 0.01
- D=100: FEDO 0.04 -> 0.10; DO 0.01 -> 0.01; SBOA 0.01 -> 0.02; RBMO 0.37 -> 0.44; CPO 0.02 -> 0.23; L-SHADE 0.01 -> 0.01; jSO 0.01 -> 0.02; CMA-ES 0.04 -> 0.53; HTG-only 0.01 -> 0.01; mDO 0.02 -> 0.01; RWDO 0.01 -> 0.01

## Pairs (of 116) whose 30-run mean error at 10,000 D FEs is below 0.9 x the 30-run mean at 30,000 FEs
- FEDO 98, DO 74, SBOA 90, RBMO 98, CPO 101, L-SHADE 97, jSO 97, CMA-ES 89, HTG-only 96, mDO 99, RWDO 70

## Checks on facts_rev_tables.json
- table6: largest |rank-sum count - signed-rank count| in any W/T/L entry = 2
- table9: largest |rank-sum count - signed-rank count| in any W/T/L entry = 2
- table_full: largest |rank-sum count - signed-rank count| in any W/T/L entry = 4
- full budget D=10: order jSO 2.28, L-SHADE 2.72, CPO 3.41, CMA-ES 4.09, SBOA 5.83, RBMO 5.84, mDO 6.93, HTG-only 7.24, FEDO 8.10, RWDO 9.72, DO 9.83; FEDO position 9 of 11
  FEDO minus L-SHADE/jSO/CMA-ES mean rank: {'L-SHADE': 5.38, 'jSO': 5.83, 'CMA-ES': 4.02}
- full budget D=30: order jSO 1.79, L-SHADE 2.17, CMA-ES 3.41, CPO 4.26, RBMO 6.05, FEDO 6.28, SBOA 6.48, HTG-only 6.76, mDO 8.62, DO 9.79, RWDO 10.38; FEDO position 6 of 11
  FEDO minus L-SHADE/jSO/CMA-ES mean rank: {'L-SHADE': 4.1, 'jSO': 4.48, 'CMA-ES': 2.86}
- full budget D=50: order jSO 1.72, L-SHADE 2.24, CMA-ES 3.33, CPO 5.21, FEDO 5.28, HTG-only 6.21, RBMO 6.40, SBOA 6.83, mDO 9.00, DO 9.48, RWDO 10.31; FEDO position 5 of 11
  FEDO minus L-SHADE/jSO/CMA-ES mean rank: {'L-SHADE': 3.03, 'jSO': 3.55, 'CMA-ES': 1.95}
- full budget D=100: order jSO 1.97, L-SHADE 2.28, CMA-ES 3.10, FEDO 4.69, CPO 5.38, HTG-only 6.07, RBMO 6.55, SBOA 7.10, mDO 9.28, DO 9.48, RWDO 10.10; FEDO position 4 of 11
  FEDO minus L-SHADE/jSO/CMA-ES mean rank: {'L-SHADE': 2.41, 'jSO': 2.72, 'CMA-ES': 1.59}
- full budget pooled order: jSO 1.94, L-SHADE 2.35, CMA-ES 3.48, CPO 4.56, FEDO 6.09, RBMO 6.21, SBOA 6.56, HTG-only 6.57, mDO 8.46, DO 9.65, RWDO 10.13
- Table 9 set D=10: order jSO 1.79, L-SHADE 2.03, CMA-ES 2.97, mDO 3.90, FEDO 5.14, RWDO 5.90, DO 6.28
- Table 9 set D=30: order CMA-ES 2.00, jSO 2.10, L-SHADE 2.79, FEDO 3.86, mDO 5.62, DO 5.66, RWDO 5.97
- Table 9 set D=50: order CMA-ES 1.69, jSO 2.83, FEDO 3.24, L-SHADE 3.72, DO 5.00, mDO 5.76, RWDO 5.76
- Table 9 set D=100: order CMA-ES 2.17, FEDO 2.72, jSO 3.38, DO 4.03, L-SHADE 4.48, RWDO 5.03, mDO 6.17
