"""From the project root: nix-shell --pure --run 'python tests/reference.py'.

PyBLP 1.3.0, d935faeb6502eb66d2776c7d11d47bcfed172c0a.
All integrations use stored draws. No RNG or legacy files are involved.
"""
import csv
from pathlib import Path

import numpy as np
import pyblp

pyblp.options.verbose = False


def load(name):
    with (Path("inst/extdata") / f"{name}.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    columns = {}
    for key in rows[0]:
        values = [row[key] for row in rows]
        try:
            columns[key] = np.array(values, dtype=float)
        except ValueError:
            columns[key] = np.array(values)
    return columns


products = load("nevo_products")
agents = load("nevo_agents")
linear = pyblp.Formulation("1 + prices + sugar + mushy")
random = pyblp.Formulation("0 + prices")
sigma = np.array([[0.5]])
for model in ("logit", "fixed", "optimized"):
    if model == "logit":
        problem = pyblp.Problem(linear, products)
        options = {}
    else:
        problem = pyblp.Problem((linear, random), products, agent_data=agents)
        options = {"sigma": sigma}
        if model == "fixed":
            options["sigma_bounds"] = (sigma, sigma)
    for method in ("1s", "2s"):
        fit = problem.solve(method=method, **options)
        print(model, method, "beta", fit.beta.ravel(), "objective", fit.objective.item())
        print("delta", fit.delta[:3].ravel(), "sigma", fit.sigma)
        print("shares", fit.compute_shares(prices=products["prices"] * 1.1)[:3].ravel())
        print("elasticities", fit.compute_elasticities()[:2, :3])

# Drop the first cereal from the first market, keeping observed inside shares.
# Its removed share becomes part of the outside option in this test economy.
unbalanced = {key: values[1:] for key, values in products.items()}
sigma = np.array([[0.5, 0.0], [-0.12, 0.35]])
problem = pyblp.Problem((linear, pyblp.Formulation("0 + prices + mushy")),
                        unbalanced, agent_data=agents)
fit = problem.solve(method="2s", sigma=sigma, sigma_bounds=(sigma, sigma))
shock = unbalanced["prices"].copy()
shock[0] *= 1.1
np.set_printoptions(precision=13)
print("correlated beta", fit.beta.ravel(), "objective", fit.objective.item())
print("one-price shock", fit.compute_shares(prices=shock)[:3].ravel())
