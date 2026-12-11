#!/usr/bin/env python3
"""Additive Runge-Kutta order conditions of the production IMEX tableaux.

Run: python3 ODESolvers/test/test_imex_order_conditions.py        (unittest)
     python3 ODESolvers/test/test_imex_order_conditions.py report (table)

The coefficients are parsed out of ODESolvers/src/imex_tableaux.hxx (by
test_imex_tableaux.read_tableaux), twice: as exact rationals of the source
text, and as the IEEE doubles the compiled tableau holds. Every condition is
evaluated exactly (Fractions) on both sets.

Conditions: one per bi-coloured rooted tree with at most 4 nodes, 2 + 4 + 14
+ 52 = 72. Colour 0 is the explicit partition (a_exp, b_exp), colour 1 the
implicit one (a_imp, b_imp). For a node u, phi_i(u) = prod over children w of
sum_j a^{colour(w)}_ij phi_j(w); the condition for a tree t with root colour
r is  sum_i b^r_i phi_i(t) = 1 / gamma(t). The single-colour trees are the
classical conditions of each partition; the rest are the coupling conditions.

Pass: every condition up to the tableau's additive order (ADDITIVE_ORDER in
test_imex_tableaux.py) has |residual| <= 1e-13, for both coefficient sets.
Python 3.9 standard library only.
"""

from fractions import Fraction
from functools import lru_cache
import sys
import unittest

from test_imex_tableaux import ADDITIVE_ORDER, read_tableaux

TOLERANCE = 1e-13


def _forests(n):
    """Multisets (sorted tuples) of trees with n nodes in total."""
    if n == 0:
        return [()]
    result = set()
    for first in range(1, n + 1):
        for tree in trees(first):
            for rest in _forests(n - first):
                result.add(tuple(sorted((tree,) + rest)))
    return sorted(result)


@lru_cache(maxsize=None)
def trees(n):
    """All bi-coloured rooted trees with n nodes: (colour, sorted children)."""
    return tuple((colour, forest)
                 for forest in _forests(n - 1) for colour in (0, 1))


def tree_order(tree):
    return 1 + sum(tree_order(child) for child in tree[1])


def tree_gamma(tree):
    value = tree_order(tree)
    for child in tree[1]:
        value *= tree_gamma(child)
    return value


def tree_name(tree):
    label = "EI"[tree[0]]
    if not tree[1]:
        return label
    return label + "[" + ",".join(tree_name(child) for child in tree[1]) + "]"


def _phi(tree, tableau):
    n = tableau["n"]
    matrices = (tableau["ae"], tableau["ai"])
    value = [Fraction(1)] * n
    for child in tree[1]:
        child_phi = _phi(child, tableau)
        a = matrices[child[0]]
        row = [sum(a[i][j] * child_phi[j] for j in range(n)) for i in range(n)]
        value = [value[i] * row[i] for i in range(n)]
    return value


def residual(tree, tableau):
    weights = (tableau["be"], tableau["bi"])[tree[0]]
    phi = _phi(tree, tableau)
    return sum(w * p for w, p in zip(weights, phi)) - Fraction(1, tree_gamma(tree))


def residuals(tableau, order):
    """[(|residual| as float, tree name, residual)] for all trees of `order`."""
    return sorted(((abs(float(r)), tree_name(t), r)
                   for t in trees(order) for r in (residual(t, tableau),)),
                  reverse=True)


def single_colour(tree, colour):
    return tree[0] == colour and all(single_colour(c, colour) for c in tree[1])


def classical_order(tableau, colour):
    order = 0
    for p in range(1, 5):
        if all(abs(float(residual(t, tableau))) <= TOLERANCE
               for t in trees(p) if single_colour(t, colour)):
            order = p
        else:
            break
    return order


def additive_order(tableau):
    order = 0
    for p in range(1, 5):
        if residuals(tableau, p)[0][0] <= TOLERANCE:
            order = p
        else:
            break
    return order


class TestOrderConditions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sets = {"exact": read_tableaux(as_double=False),
                    "double": read_tableaux(as_double=True)}

    def test_tree_counts(self):
        self.assertEqual([len(trees(p)) for p in range(1, 5)], [2, 4, 14, 52])

    def test_conditions_hold_to_additive_order(self):
        for kind, tableaux in self.sets.items():
            for name, tableau in tableaux.items():
                for p in range(1, ADDITIVE_ORDER[name] + 1):
                    with self.subTest(coefficients=kind, method=name, order=p):
                        worst = residuals(tableau, p)[0]
                        self.assertLessEqual(worst[0], TOLERANCE, worst[1])

    def test_additive_order_is_not_understated(self):
        for name, tableau in self.sets["double"].items():
            with self.subTest(method=name):
                self.assertEqual(additive_order(tableau), ADDITIVE_ORDER[name])

    def test_partition_orders(self):
        expected = {"imex122": (2, 2), "imex32l": (3, 2), "imex42l": (4, 2),
                    "imex_ark436l2sa": (4, 4)}
        for name, tableau in self.sets["double"].items():
            with self.subTest(method=name):
                self.assertEqual((classical_order(tableau, 0),
                                  classical_order(tableau, 1)), expected[name])

    def test_ark436l2sa_structure(self):
        t = self.sets["exact"]["imex_ark436l2sa"]
        n = t["n"]
        self.assertEqual(n, 6)
        self.assertEqual(t["ai"][0][0], 0)          # explicit first stage
        self.assertTrue(all(t["ai"][i][i] == Fraction(1, 4) for i in range(1, n)))
        self.assertEqual(t["bi"], t["ai"][n - 1])   # implicit part stiffly accurate
        self.assertEqual(t["be"], t["bi"])
        self.assertEqual(t["ce"], t["ci"])
        self.assertEqual(t["bi"][4], Fraction(-2260, 8211))


def report():
    sets = {"exact": read_tableaux(as_double=False),
            "double": read_tableaux(as_double=True)}
    print(f"{'tableau':<16} {'coeffs':<7} {'additive':>8} {'exp':>4} {'imp':>4}  "
          "max |residual| for orders 1, 2, 3, 4 (conditions 2, 4, 14, 52)")
    for name in sets["exact"]:
        for kind in ("exact", "double"):
            t = sets[kind][name]
            worst = [residuals(t, p)[0][0] for p in range(1, 5)]
            print(f"{name:<16} {kind:<7} {additive_order(t):>8} "
                  f"{classical_order(t, 0):>4} {classical_order(t, 1):>4}  "
                  + "  ".join(f"{w:.3e}" for w in worst))
    for name in sets["exact"]:
        t = sets["double"][name]
        p = ADDITIVE_ORDER[name]
        upto = max(residuals(t, q)[0][0] for q in range(1, p + 1))
        all4 = max(residuals(t, q)[0][0] for q in range(1, 5))
        failing = [(r[1], float(r[2])) for q in range(p + 1, 5)
                   for r in residuals(t, q) if r[0] > TOLERANCE]
        print(f"{name}: compiled doubles, max |residual| to its additive order "
              f"{p}: {upto:.3e}; over all 72: {all4:.3e}; failing conditions "
              f"above order {p}: {len(failing)}")


if __name__ == "__main__":
    if sys.argv[1:] == ["report"]:
        report()
    else:
        unittest.main(verbosity=2)
