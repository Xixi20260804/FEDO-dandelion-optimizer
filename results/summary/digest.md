# Results digest

## Main comparison
| alg | D=10 | D=30 | D=50 | D=100 | pooled |
|---|---|---|---|---|---|
| fedo_final | 5.17 | 3.21 | 2.59 | 2.41 | 3.34 |
| do | 6.28 | 5.55 | 4.76 | 4.34 | 5.23 |
| gwo | 6.55 | 6.14 | 5.79 | 5.66 | 6.03 |
| woa | 9.34 | 9.52 | 9.14 | 9.07 | 9.27 |
| hho | 8.93 | 8.38 | 8.14 | 7.90 | 8.34 |
| coa | 5.69 | 6.17 | 6.90 | 6.86 | 6.41 |
| sboa | 2.97 | 2.69 | 2.69 | 3.03 | 2.84 |
| bka | 6.31 | 7.93 | 8.28 | 8.14 | 7.66 |
| rbmo | 2.62 | 2.66 | 3.17 | 3.28 | 2.93 |
| cpo | 1.14 | 2.76 | 3.55 | 4.31 | 2.94 |
- D=10: chi2=198.7 p=6.23e-38; FF=89.3 p=3.30e-73; CD=2.52
  W/T/L: do: 17/10/2, gwo: 14/15/0, woa: 27/1/1, hho: 27/1/1, coa: 13/12/4, sboa: 1/8/20, bka: 14/9/6, rbmo: 1/9/19, cpo: 1/2/26
  Holm p: do: 0.457, gwo: 0.331, woa: 1.39e-06, hho: 1.59e-05, coa: 0.515, sboa: 0.0275, bka: 0.457, rbmo: 0.00798, cpo: 3.11e-06
- D=30: chi2=189.7 p=4.74e-36; FF=74.5 p=6.59e-66; CD=2.52
  W/T/L: do: 22/5/2, gwo: 23/4/2, woa: 29/0/0, hho: 28/0/1, coa: 22/6/1, sboa: 7/9/13, bka: 25/1/3, rbmo: 12/7/10, cpo: 9/7/13
  Holm p: do: 0.0127, gwo: 0.00115, woa: 1.87e-14, hho: 6.2e-10, coa: 0.00115, sboa: 1, bka: 1.98e-08, rbmo: 1, cpo: 1
- D=50: chi2=177.4 p=1.74e-33; FF=59.5 p=2.56e-57; CD=2.52
  W/T/L: do: 22/4/3, gwo: 25/3/1, woa: 28/0/1, hho: 28/0/1, coa: 26/2/1, sboa: 14/8/7, bka: 25/1/3, rbmo: 17/4/8, cpo: 16/4/9
  Holm p: do: 0.0252, gwo: 0.000275, woa: 1.55e-15, hho: 2.03e-11, coa: 3.55e-07, sboa: 0.922, bka: 6.65e-12, rbmo: 0.922, cpo: 0.674
- D=100: chi2=160.1 p=6.95e-30; FF=44.5 p=3.54e-47; CD=2.52
  W/T/L: do: 22/3/4, gwo: 26/2/1, woa: 28/1/0, hho: 28/0/1, coa: 27/1/1, sboa: 18/3/8, bka: 25/1/3, rbmo: 21/0/8, cpo: 19/0/10
  Holm p: do: 0.0606, gwo: 0.000228, woa: 5.18e-16, hho: 3.75e-11, coa: 1.33e-07, sboa: 0.557, bka: 4.84e-12, rbmo: 0.557, cpo: 0.0606
- pooled: chi2=670.0 N=116 CD=1.26
- runtime (s/run): fedo_final: 0.92, do: 0.69, gwo: 0.43, woa: 0.54, hho: 3.44, coa: 1.03, sboa: 1.46, bka: 5.94, rbmo: 0.91, cpo: 6.52

## Evolutionary baselines and DO variants
| alg | D=10 | D=30 | D=50 | D=100 | pooled |
|---|---|---|---|---|---|
| fedo_final | 5.14 | 3.86 | 3.24 | 2.72 | 3.74 |
| do | 6.28 | 5.66 | 5.00 | 4.03 | 5.24 |
| mdo | 3.90 | 5.62 | 5.76 | 6.17 | 5.36 |
| rwdo | 5.90 | 5.97 | 5.76 | 5.03 | 5.66 |
| lshade | 2.03 | 2.79 | 3.72 | 4.48 | 3.26 |
| jso | 1.79 | 2.10 | 2.83 | 3.38 | 2.53 |
| cmaes | 2.97 | 2.00 | 1.69 | 2.17 | 2.21 |
- D=10: chi2=123.6 p=2.89e-24; FF=68.6 p=1.22e-42; CD=1.67
  W/T/L: do: 17/10/2, mdo: 7/12/10, rwdo: 19/7/3, lshade: 0/0/29, jso: 0/0/29, cmaes: 2/2/25
  Holm p: do: 0.0897, mdo: 0.086, rwdo: 0.181, lshade: 2.24e-07, jso: 2.24e-08, cmaes: 0.000514
- D=30: chi2=113.7 p=3.36e-22; FF=52.8 p=3.30e-36; CD=1.67
  W/T/L: do: 22/5/2, mdo: 21/1/7, rwdo: 24/4/1, lshade: 7/4/18, jso: 7/1/21, cmaes: 1/4/24
  Holm p: do: 0.0063, mdo: 0.0063, rwdo: 0.00125, lshade: 0.0595, jso: 0.0063, cmaes: 0.00515
- D=50: chi2=90.4 p=2.49e-17; FF=30.3 p=1.81e-24; CD=1.67
  W/T/L: do: 22/4/3, mdo: 23/3/3, rwdo: 23/5/1, lshade: 15/1/13, jso: 13/2/14, cmaes: 0/3/26
  Holm p: do: 0.00774, mdo: 5.47e-05, rwdo: 5.47e-05, lshade: 0.79, jso: 0.79, cmaes: 0.0187
- D=100: chi2=70.7 p=2.94e-13; FF=19.2 p=5.94e-17; CD=1.67
  W/T/L: do: 22/3/4, mdo: 27/1/1, rwdo: 25/2/2, lshade: 23/0/6, jso: 18/1/10, cmaes: 5/3/21
  Holm p: do: 0.0627, mdo: 7.29e-09, rwdo: 0.000233, lshade: 0.00774, jso: 0.496, cmaes: 0.496
- pooled: chi2=302.5 N=116 CD=0.84
- runtime (s/run): fedo_final: 0.92, do: 0.69, mdo: 0.42, rwdo: 0.56, lshade: 0.36, jso: 0.31, cmaes: 5.66

## Ablation (control V8)
| alg | D=10 | D=30 | D=50 | D=100 | pooled |
|---|---|---|---|---|---|
| V1 | 5.41 | 5.83 | 5.52 | 5.07 | 5.46 |
| V2 | 5.21 | 4.97 | 5.45 | 5.24 | 5.22 |
| V3 | 2.52 | 2.93 | 2.93 | 3.90 | 3.07 |
| V4 | 6.17 | 6.38 | 6.52 | 6.34 | 6.35 |
| V5 | 3.86 | 3.14 | 3.62 | 3.62 | 3.56 |
| V6 | 5.52 | 5.76 | 5.10 | 5.10 | 5.37 |
| V7 | 3.72 | 4.17 | 4.07 | 4.62 | 4.15 |
| V8 | 3.59 | 2.83 | 2.79 | 2.10 | 2.83 |
- D=10: chi2=52.9 p=3.91e-09; FF=9.9 p=1.59e-10; CD=1.95
  W/T/L: do: 17/10/2, fedo_final:prk=True:htg=False:ids=False: 16/12/1, fedo_final:prk=False:htg=True:ids=False: 8/14/7, fedo_final:prk=False:htg=False:ids=True: 20/7/2, fedo_final:prk=True:htg=True:ids=False: 5/21/3, fedo_final:prk=True:htg=False:ids=True: 15/12/2, fedo_final:prk=False:htg=True:ids=True: 9/13/7
  Holm p: V1: 0.0225, V2: 0.047, V3: 0.29, V4: 0.000407, V5: 1, V6: 0.0161, V7: 1
- D=30: chi2=69.2 p=2.15e-12; FF=14.5 p=3.87e-15; CD=1.95
  W/T/L: do: 22/5/2, fedo_final:prk=True:htg=False:ids=False: 18/10/1, fedo_final:prk=False:htg=True:ids=False: 8/15/6, fedo_final:prk=False:htg=False:ids=True: 22/5/2, fedo_final:prk=True:htg=True:ids=False: 5/23/1, fedo_final:prk=True:htg=False:ids=True: 19/8/2, fedo_final:prk=False:htg=True:ids=True: 12/13/4
  Holm p: V1: 1.86e-05, V2: 0.00356, V3: 1, V4: 2.35e-07, V5: 1, V6: 2.6e-05, V7: 0.11
- D=50: chi2=61.4 p=7.96e-11; FF=12.1 p=7.50e-13; CD=1.95
  W/T/L: do: 22/4/3, fedo_final:prk=True:htg=False:ids=False: 21/7/1, fedo_final:prk=False:htg=True:ids=False: 12/8/9, fedo_final:prk=False:htg=False:ids=True: 22/5/2, fedo_final:prk=True:htg=True:ids=False: 9/20/0, fedo_final:prk=True:htg=False:ids=True: 17/8/4, fedo_final:prk=False:htg=True:ids=True: 15/9/5
  Holm p: V1: 0.000137, V2: 0.000183, V3: 0.83, V4: 4.94e-08, V5: 0.397, V6: 0.00131, V7: 0.142
- D=100: chi2=55.8 p=1.05e-09; FF=10.6 p=2.72e-11; CD=1.95
  W/T/L: do: 22/3/4, fedo_final:prk=True:htg=False:ids=False: 20/7/2, fedo_final:prk=False:htg=True:ids=False: 20/5/4, fedo_final:prk=False:htg=False:ids=True: 23/3/3, fedo_final:prk=True:htg=True:ids=False: 10/19/0, fedo_final:prk=True:htg=False:ids=True: 18/8/3, fedo_final:prk=False:htg=True:ids=True: 20/5/4
  Holm p: V1: 1.61e-05, V2: 6.43e-06, V3: 0.0106, V4: 3.01e-10, V5: 0.0183, V6: 1.55e-05, V7: 0.000273
- pooled: chi2=221.8 N=116 CD=0.97

## Ablation effects (rank units; negative = improvement)
- 10: PRK: +0.09, HTG: -2.16, IDS: +0.50, PRKxHTG: +0.52, PRKxIDS: -0.48, HTGxIDS: -0.03
- 30: PRK: -0.66, HTG: -2.47, IDS: +0.57, PRKxHTG: +0.09, PRKxIDS: -0.33, HTGxIDS: -0.10
- 50: PRK: -0.52, HTG: -2.29, IDS: +0.24, PRKxHTG: +0.22, PRKxIDS: -0.83, HTGxIDS: -0.09
- 100: PRK: -0.97, HTG: -1.88, IDS: +0.09, PRKxHTG: -0.43, PRKxIDS: -0.91, HTGxIDS: -0.48
- pooled: PRK: -0.51, HTG: -2.20, IDS: +0.35, PRKxHTG: +0.10, PRKxIDS: -0.64, HTGxIDS: -0.18

## Sensitivity (mean ranks D=30 | D=100 | pooled)
- p_hub=0.05: 2.59 | 2.86 | 2.72
- p_hub=0.1: 2.97 | 2.45 | 2.71
- p_hub=0.2: 2.48 | 2.41 | 2.45
- p_hub=0.3: 1.97 | 2.28 | 2.12
- share=0.2: 2.66 | 3.21 | 2.93
- share=0.5: 1.83 | 1.72 | 1.78
- share=0.9: 2.72 | 2.14 | 2.43
- share=rand: 2.79 | 2.93 | 2.86

## Group ranks of FEDO and DO (main comparison)
- D=10: unimodal: FEDO 4.00, DO 5.00, best other 1.00; multimodal: FEDO 3.43, DO 6.00, best other 1.29; hybrid: FEDO 6.70, DO 6.70, best other 1.10; composition: FEDO 5.10, DO 6.30, best other 1.10
- D=30: unimodal: FEDO 5.50, DO 3.50, best other 2.00; multimodal: FEDO 1.86, DO 5.14, best other 2.71; hybrid: FEDO 4.50, DO 5.80, best other 1.80; composition: FEDO 2.40, DO 6.00, best other 2.10
- D=50: unimodal: FEDO 5.50, DO 2.50, best other 3.00; multimodal: FEDO 1.29, DO 4.86, best other 3.00; hybrid: FEDO 4.20, DO 4.90, best other 2.10; composition: FEDO 1.30, DO 5.00, best other 2.40
- D=100: unimodal: FEDO 5.50, DO 4.50, best other 2.50; multimodal: FEDO 1.14, DO 4.57, best other 3.14; hybrid: FEDO 3.70, DO 4.10, best other 2.60; composition: FEDO 1.40, DO 4.40, best other 2.90