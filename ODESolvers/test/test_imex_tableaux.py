#!/usr/bin/env python3
"""Read the production tableaux; check scalar math without building Cactus.

Run: python3 ODESolvers/test/test_imex_tableaux.py
These checks do not substitute for a compiled CPU/GPU or AMR evolution test.
"""

import ast
import math
from fractions import Fraction
from pathlib import Path
import re
import unittest


THORN = Path(__file__).resolve().parents[1]

# Additive (coupled) order of each tableau in imex_tableaux.hxx.
ADDITIVE_ORDER = {"imex122": 2, "imex32l": 2, "imex42l": 2,
                  "imex_ark436l2sa": 4}


def _expression(node, source, names, as_double=False):
    """Evaluate a coefficient expression from imex_tableaux.hxx.

    as_double=False: exact rationals of the source text.
    as_double=True: IEEE double arithmetic in the source's operation order,
    i.e. the values the compiled tableau holds.
    """
    def ev(item):
        return _expression(item, source, names, as_double)
    if isinstance(node, ast.List):
        return [ev(item) for item in node.elts]
    if isinstance(node, ast.Constant):
        if hasattr(ast, "get_source_segment"):
            text = ast.get_source_segment(source, node)
        else:
            text = str(node.value)
        return float(text) if as_double else Fraction(text)
    num_type = getattr(ast, "Num", None)
    if num_type is not None and isinstance(node, num_type):
        return float(node.n) if as_double else Fraction(str(node.n))
    if isinstance(node, ast.Name):
        value = names[node.id]
        return float(value) if as_double else value
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -ev(node.operand)
    if isinstance(node, ast.BinOp):
        left = ev(node.left)
        right = ev(node.right)
        operations = {ast.Add: lambda: left + right,
                      ast.Sub: lambda: left - right,
                      ast.Mult: lambda: left * right,
                      ast.Div: lambda: left / right}
        return operations[type(node.op)]()
    raise ValueError(f"Unexpected coefficient syntax: {ast.dump(node)}")


def _to_fraction(value):
    if isinstance(value, list):
        return [_to_fraction(item) for item in value]
    return Fraction(value)


def read_tableaux(as_double=False):
    """Every imex_tableau_t definition in imex_tableaux.hxx, by C++ name.

    as_double=True returns the double-rounded coefficients the compiled
    tableau holds, as exact Fractions of those doubles.
    """
    source = (THORN / "src/imex_tableaux.hxx").read_text()
    source = re.sub(r"//[^\n]*", "", source)
    gamma = re.search(r"imex_gamma\s*=\s*([\d.]+)\s*;", source)
    names = {"imex_gamma": Fraction(gamma.group(1))}
    result = {}
    for match in re.finditer(r"imex_tableau_t\s+(\w+)\s*\{", source):
        name = match.group(1)
        start = match.end() - 1
        depth = 1
        end = start + 1
        while depth:
            depth += (source[end] == "{") - (source[end] == "}")
            end += 1
        expression = source[start:end].replace("{", "[").replace("}", "]")
        fields = _expression(ast.parse(expression, mode="eval").body,
                             expression, names, as_double)
        if as_double:
            fields = _to_fraction(fields)
        stages, ce, ci, ae, ai, be, bi = fields
        # std::array<std::array<...>> has one extra aggregate brace pair.
        if len(ae) == 1:
            ae, ai = ae[0], ai[0]
        n = int(stages)

        def pad(row):
            row = list(row[:n])
            return row + [Fraction(0)] * (n - len(row))

        def rows(matrix):
            matrix = [pad(row) for row in matrix[:n]]
            return matrix + [[Fraction(0)] * n for _ in range(n - len(matrix))]

        result[name] = {"n": n, "ce": pad(ce), "ci": pad(ci),
                        "ae": rows(ae), "ai": rows(ai),
                        "be": pad(be), "bi": pad(bi)}
    if not result:
        raise ValueError("no imex_tableau_t definitions found")
    return result


def amplification(tableau, explicit, implicit):
    stages = []
    for i in range(tableau["n"]):
        base = 1 + sum((explicit * tableau["ae"][i][j] +
                        implicit * tableau["ai"][i][j]) * stages[j]
                       for j in range(i))
        stages.append(base / (1 - implicit * tableau["ai"][i][i]))
    return 1 + sum((explicit * be + implicit * bi) * stage
                   for be, bi, stage in zip(tableau["be"], tableau["bi"], stages))


def manufactured_step(tableau, state, time, step, a, b, p, q):
    explicit, implicit = [], []
    for i in range(tableau["n"]):
        te = time + float(tableau["ce"][i]) * step
        ti = time + float(tableau["ci"][i]) * step
        base = state + step * sum(float(tableau["ae"][i][j]) * explicit[j] +
                                  float(tableau["ai"][i][j]) * implicit[j]
                                  for j in range(i))
        diagonal = float(tableau["ai"][i][i]) * step
        stage = (base + diagonal * q * ti) / (1 - diagonal * b)
        explicit.append(a * stage + p * te)
        implicit.append(b * stage + q * ti)
    return state + step * sum(float(be) * f + float(bi) * g
                              for be, bi, f, g in zip(
                                  tableau["be"], tableau["bi"], explicit, implicit))


def relaxation_step(tableau, old_u, old_v, step, epsilon):
    # u'=-v, epsilon*v'=u-v. The reduced, conserved-variable equation is u'=-u.
    us, vs, gs = [], [], []
    for i in range(tableau["n"]):
        u = old_u - step * sum(tableau["ae"][i][j] * vs[j] for j in range(i))
        base_v = old_v + step * sum(tableau["ai"][i][j] * gs[j] for j in range(i))
        diagonal = step * tableau["ai"][i][i]
        v = (epsilon * base_v + diagonal * u) / (epsilon + diagonal)
        us.append(u)
        vs.append(v)
        gs.append((u - v) / epsilon)
    u = old_u - step * sum(w * v for w, v in zip(tableau["be"], vs))
    v = old_v + step * sum(w * g for w, g in zip(tableau["bi"], gs))
    return u, v, us, vs


class TestIMEX(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tableaux = read_tableaux()

    def test_additive_second_order_and_partition_times(self):
        for name, tableau in self.tableaux.items():
            with self.subTest(method=name):
                for matrix, times in (("ae", "ce"), ("ai", "ci")):
                    for row, time in zip(tableau[matrix], tableau[times]):
                        self.assertAlmostEqual(float(sum(row)), float(time), places=14)
                for weights in ("be", "bi"):
                    self.assertAlmostEqual(float(sum(tableau[weights])), 1, places=14)
                    for times in ("ce", "ci"):
                        self.assertAlmostEqual(float(sum(w * c for w, c in zip(
                            tableau[weights], tableau[times]))), 0.5, places=14)
                for i in range(tableau["n"]):
                    for j in range(tableau["n"]):
                        if j >= i:
                            self.assertEqual(tableau["ae"][i][j], 0)
                        if j > i:
                            self.assertEqual(tableau["ai"][i][j], 0)

    def test_canonical32_first_diagonal_and_distinct_times(self):
        tableau = self.tableaux["imex32l"]
        self.assertNotEqual(tableau["ci"][0], tableau["ce"][0])
        self.assertAlmostEqual(float(tableau["ci"][0]), 1 - 1 / math.sqrt(2))
        self.assertTrue(all(tableau["ai"][i][i] > 0 for i in range(3)))

    def test_explicit_orders(self):
        for name, order in (("imex32l", 3), ("imex42l", 4), ("imex122", 2),
                            ("imex_ark436l2sa", 4)):
            with self.subTest(method=name):
                errors = []
                for n in (16, 32):
                    value = float(amplification(self.tableaux[name], Fraction(-1, n), 0)) ** n
                    errors.append(abs(value - math.exp(-1)))
                observed = math.log2(errors[0] / errors[1])
                self.assertLess(abs(observed - order), 0.12)

    def test_tableau_list_is_complete(self):
        self.assertEqual(set(self.tableaux), set(ADDITIVE_ORDER))

    def test_implicit_and_mixed_nonautonomous_order(self):
        # y'=a*y+p*t + b*y+q*t; actual explicit/implicit times differ for32L.
        for name, tableau in self.tableaux.items():
            order = ADDITIVE_ORDER[name]
            for a, b, p, q in ((0, -1, 0, 0), (-0.3, -0.7, 0, 0),
                               (-0.3, -0.7, 0.4, -0.1), (0, -1, 0, 0.5)):
                with self.subTest(method=name, equation=(a, b, p, q)):
                    errors = []
                    k = a + b
                    exact = math.exp(k) + (p + q) * (math.expm1(k) - k) / (k * k)
                    for n in (32, 64):
                        value = 1.0
                        for i in range(n):
                            value = manufactured_step(tableau, value, i / n,
                                                      1 / n, a, b, p, q)
                        errors.append(abs(value - exact))
                    observed = math.log2(errors[0] / errors[1])
                    self.assertLess(abs(observed - order), 0.13)

    def test_pure_implicit_stability(self):
        for name, tableau in self.tableaux.items():
            for z in (-Fraction(1, 100), -1, -10, -1000):
                self.assertLessEqual(abs(amplification(tableau, 0, z)), 1)
        stiff = -10**16
        for name in ("imex32l", "imex42l", "imex_ark436l2sa"):
            self.assertLess(abs(amplification(self.tableaux[name], 0, stiff)), Fraction(1, 10**12))
        # Midpoint does not damp an arbitrarily stiff decay mode.
        self.assertAlmostEqual(float(amplification(self.tableaux["imex122"], 0, stiff)), -1)

    def test_sampled_left_half_plane_stability(self):
        # A regression sample, not a numerical proof of A-stability.
        for name, tableau in self.tableaux.items():
            for real in (0, -1e-12, -0.01, -0.1, -1, -10, -100, -1e4):
                for imag in (0, 1e-12, 0.01, 0.1, 1, 3, 10, 100, 1e4):
                    with self.subTest(method=name, z=(real, imag)):
                        self.assertLessEqual(abs(amplification(
                            tableau, 0, complex(real, imag))), 1 + 1e-12)

    def test_mixed_stiff_limit_is_not_confused_with_pure_stability(self):
        stiff = -10**16
        for explicit in (Fraction(-1), Fraction(-1, 4), Fraction(1, 2)):
            self.assertLess(abs(amplification(self.tableaux["imex32l"], explicit, stiff)),
                            Fraction(1, 10**12))
            # Existing42L has a nonzero unprepared mixed stiff limit: do not
            # advertise its pure-implicit L-stability as a TOV/AP proof.
            self.assertAlmostEqual(float(amplification(self.tableaux["imex42l"], explicit, stiff)),
                                   float(-explicit / 2), places=12)

    def test_macro_ap_does_not_imply_final_equilibrium_projection(self):
        tableau = self.tableaux["imex32l"]
        h, epsilon = Fraction(1, 10), Fraction(1, 10**20)
        macro = amplification(tableau, -h, 0)
        for initial_v in (Fraction(1), Fraction(2)):
            u, v, us, vs = relaxation_step(tableau, Fraction(1), initial_v, h, epsilon)
            self.assertLess(abs(u - macro), Fraction(1, 10**15))
            self.assertLess(max(abs(ui - vi) for ui, vi in zip(us, vs)),
                            Fraction(1, 10**15))
            # Not globally stiffly accurate: accepted fast variables need not
            # lie on the equilibrium manifold, even though all stages do.
            # Guard against an undocumented extra final implicit projection.
            self.assertGreater(abs(v - u), Fraction(1, 1000))

    def test_driver_uses_common_tableaux_and_both_partition_times(self):
        for filename in ("odesolvers_solve.cxx", "odesolvers_solve_subcycling.cxx"):
            source = (THORN / "src" / filename).read_text()
            with self.subTest(driver=filename):
                for name in ("imex32l", "imex42l"):
                    self.assertIn(f"run_imex({name});", source)
                self.assertIn("tableau.c_imp.at(stage)", source)
                self.assertIn("tableau.c_exp.at(stage)", source)
                self.assertIn("stage > 0 || c_imp != 0", source)
                self.assertNotIn("kprime2", source)
        ordinary = (THORN / "src/odesolvers_solve.cxx").read_text()
        self.assertIn("run_imex(imex122);", ordinary)
        self.assertIn("run_imex(imex_ark436l2sa);", ordinary)
        # IMEX122 has 2 stages; the subcycling band machinery sizes its
        # dense output by num_rk_stages (3 or 4), so it is not supported there.
        subcycling = (THORN / "src/odesolvers_solve_subcycling.cxx").read_text()
        self.assertNotIn("run_imex(imex122);", subcycling)
        # ARK436L2SA has 6 stages: refused under subcycling (gpu4 K009).
        self.assertNotIn("run_imex(imex_ark436l2sa);", subcycling)
        self.assertIn('CCTK_EQUALS(method, "ARK436L2SA")', subcycling)

    def test_diagonal_increment_precedes_explicit_projection(self):
        for filename in ("odesolvers_solve.cxx", "odesolvers_solve_subcycling.cxx"):
            source = (THORN / "src" / filename).read_text()
            loop = source[source.index("const auto run_imex"):]
            loop = loop[loop.index("for (int stage = 0;"):]
            implicit = loop.index("calcimplicitstep(stage + 1, diag * dt)")
            effective = loop.index("1.0 / (diag * dt)", implicit)
            explicit_time = loop.index("old_time + c_exp * dt", effective)
            explicit_rhs = loop.index("calcrhs(stage + 1", explicit_time)
            self.assertLess(implicit, effective)
            self.assertLess(effective, explicit_time)
            self.assertLess(explicit_time, explicit_rhs)

    def test_copies_of_var_keep_it_valid_everywhere(self):
        # statecomp_t::copy gives the copy var's groupdata, so a copy of var
        # taken with make_valid_int() would mark the evolved state valid in
        # the interior only, just before the next RHS call.
        for filename in ("odesolvers_solve.cxx", "odesolvers_solve_subcycling.cxx"):
            source = (THORN / "src" / filename).read_text()
            loop = source[source.index("const auto run_imex"):]
            loop = loop[:loop.index("*const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = old_time;")]
            with self.subTest(driver=filename):
                self.assertNotRegex(loop, r"(copy_state\(var|var\.copy)\(?[^;]*make_valid_int")
                self.assertRegex(loop, r"(copy_state\(var, |var\.copy\()make_valid_all\(\)\)")


if __name__ == "__main__":
    unittest.main(verbosity=2)
