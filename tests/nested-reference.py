"""PyBLP 1.3.0 reference for tests/nested.R. Run in the project shell."""
import csv
from collections import Counter
import numpy as np
import pyblp

pyblp.options.verbose = False
with open(pyblp.data.NEVO_PRODUCTS_LOCATION) as stream:
    rows = list(csv.DictReader(stream))
data = {}
for key in rows[0]:
    values = [r[key] for r in rows]
    try:
        data[key] = np.array(values, dtype=float)
    except ValueError:
        data[key] = np.array(values)
plain = pyblp.Problem(pyblp.Formulation("prices", absorb="C(product_ids)"), data).solve()
data["nesting_ids"] = data["mushy"]
groups = list(zip(data["market_ids"], data["nesting_ids"]))
counts = Counter(groups)
data["demand_instruments20"] = np.array([counts[g] for g in groups])
nested = pyblp.Problem(pyblp.Formulation("0 + prices"), data).solve(rho=0.7)
for fit in (plain, nested):
    print(np.concatenate([x.ravel() for x in
                          (fit.beta, fit.beta_se, fit.rho, fit.rho_se, fit.objective)]))
