"""Are CPO, BKA, CMA-ES and HHO the four slowest optimisers in every application cell (E10)?
Reads rev1/draft/tmp/r4D_e10_numbers.json (written by r4D_e10_numbers.py)."""
import json
import os

J = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'results', 'summary', 'derived', 'r4D_e10_numbers.json')))
A = J['apps']
cells = list(next(iter(A.values())).keys())
slow = {'CPO', 'BKA', 'CMA-ES', 'HHO'}
for c in cells:
    order = sorted(A, key=lambda k: -A[k][c])
    top4 = set(order[:4])
    rest = max(A[k][c] for k in A if k not in slow)
    print(f"{c:14s} top4 {order[:4]} == slow set: {top4 == slow}; slowest of the rest {order[4]} {A[order[4]][c]:.2f}; "
          f"min of slow set {min(A[k][c] for k in slow):.2f}")
print('slow set range over all cells: %.2f to %.2f' % (min(A[k][c] for k in slow for c in cells),
                                                        max(A[k][c] for k in slow for c in cells)))
print('others range over all cells: %.2f to %.2f' % (min(A[k][c] for k in A if k not in slow for c in cells),
                                                      max(A[k][c] for k in A if k not in slow for c in cells)))
