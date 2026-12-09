"""EX-GC128 Stage 0: events x proper-unit quantity = covariant weight, row by row (sympy). CVM, our construction.

Path 1 (substrate): weight = (events per coordinate time) x f = N prod(a) x f_proper.
Path 2 (covariant, written independently from the canonical/curved actions):
  Dirac (half-density chi = gamma^(1/4) psi, n = |chi|^2 per coordinate cell): sqrt(-g) m psibar psi -> N m n;
     hop: sqrt(-g) e^i_a psibar gamma^a d_i psi -> N n / a_i;  contact: sqrt(-g) (psibar psi)^p -> N sqrt(gamma)^(1-p) n^p.
  Maxwell canonical: H = N/sqrt(gamma) g_ij D^i D^j / 2 (D = densitised flux through a coordinate face) and
     N sqrt(gamma) g^ik g^jl F_ij F_kl / 4 (F_ij = coordinate circulation).
  KG: sqrt(-g)[g^ii (d_i phi)^2 + m^2 phi^2].
GC99's U for KG (count normalisation, A2): gradient - mass exponent = 1.
"""
import json, sys
import sympy as s


def run():
    N = s.symbols('N', positive=True)
    out = {"rows": [], "pass": True}
    for d in (1, 2, 3):
        a = s.symbols(f'a1:{d + 1}', positive=True)
        sg = s.Mul(*a)  # sqrt(gamma) = prod a
        m, n, Phi, C, p = s.symbols('m n Phi C p', positive=True)
        i = 0
        rows = {}
        # substrate path
        sub = {
            "mass": N * sg * (m * n / sg),
            "hop": N * sg * (n / (sg * a[i])),
            "contact_p": N * sg * (n / sg) ** p,
            "E2": N * sg * (Phi / (sg / a[i])) ** 2,
            "kg_grad": N * sg / a[i] ** 2,
            "kg_mass": N * sg * m ** 2,
        }
        cov = {
            "mass": N * m * n,
            "hop": N * n / a[i],
            "contact_p": N * sg ** (1 - p) * n ** p,
            "E2": N / sg * a[i] ** 2 * Phi ** 2,
            "kg_grad": N * sg * (1 / a[i] ** 2),
            "kg_mass": N * sg * m ** 2,
        }
        if d >= 2:
            j = 1
            sub["B2"] = N * sg * (C / (a[i] * a[j])) ** 2
            cov["B2"] = N * sg * (1 / a[i] ** 2) * (1 / a[j] ** 2) * C ** 2
        for k in sub:
            ok = s.simplify(sub[k] / cov[k] - 1) == 0
            # GC37B family exponent of N (a_i = 1/N)
            fam = s.simplify(sub[k].subs({ai: 1 / N for ai in a}))
            expo = s.simplify(s.log(fam.subs({m: 1, n: 1, Phi: 1, C: 1})) / s.log(N)) if k != "contact_p" else None
            rows[k] = dict(equal=bool(ok), exponent_37B=str(expo) if expo is not None else str(s.simplify(s.powsimp(fam))))
            out["pass"] &= bool(ok)
        # U of GC99: 1 + l + d(p-1); KG difference covariant (2) vs U (1)
        Uexp = {"mass": 1, "hop": 2, "E2": d - 1, "B2": 5 - d}
        for k, v in Uexp.items():
            if k in rows:
                agree = s.simplify(s.sympify(rows[k]["exponent_37B"]) - v) == 0
                rows[k]["U_GC99_GC101"] = v
                rows[k]["U_agrees"] = bool(agree)
                out["pass"] &= bool(agree)
        cexp = s.sympify(rows["contact_p"]["exponent_37B"]) if False else None
        fam_c = s.powsimp(sub["contact_p"].subs({ai: 1 / N for ai in a}).subs({n: 1}), force=True)
        rows["contact_p"]["U_agrees"] = bool(s.simplify(fam_c - N ** (1 + d * (p - 1))) == 0)
        out["pass"] &= rows["contact_p"]["U_agrees"]
        diff = s.simplify(s.sympify(rows["kg_grad"]["exponent_37B"]) - s.sympify(rows["kg_mass"]["exponent_37B"]))
        rows["kg_grad_minus_mass"] = dict(substrate=str(diff), U_GC99=1, differs_by_one=bool(diff - 1 == 1))
        out["pass"] &= bool(diff - 1 == 1)
        out["rows"].append(dict(d=d, terms=rows))
    return out


if __name__ == "__main__":
    r = run()
    path = sys.argv[1] if len(sys.argv) > 1 else None
    print(json.dumps(r, indent=1))
    if path:
        json.dump(r, open(path, "w"), indent=1)
