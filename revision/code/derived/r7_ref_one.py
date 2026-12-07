"""Re-run one E15 reference cell in a single process (the pool worker running it exited without a record)."""
import faulthandler
import os
import sys
import time

faulthandler.enable()
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "code")))
import e15_exact as X  # noqa: E402

cell = sys.argv[1]
J = [j for j in X.jobs() if j[1] == cell]
assert len(J) == 1, cell
t = time.time()
print(X.job(J[0]), round(time.time() - t, 1), "s", flush=True)
