"""Generate the C++11 low-degree solid harmonics and Cartesian lowering operators."""

import argparse
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
MODULE = "source_base/module_math/module_ylm"
DEST = ROOT / "source" / MODULE / "generated"
X, Y, Z, T = sp.symbols("x y z t", real=True)
XYZ = X, Y, Z
R2 = X*X + Y*Y + Z*Z
PAIRS = list(combinations_with_replacement(range(3), 2))
LIMIT = 6
DEVICE_LIMIT = 64
SPLIT = LIMIT + 1


def degrees():
    """Keep the dispatch boundaries consistent with the generated tables."""
    yield f"constexpr int low_lmax = {LIMIT};"
    yield f"constexpr int device_lmax = {DEVICE_LIMIT};"
    yield f"constexpr int channel_split = {LIMIT**2 + SPLIT};"
    yield "constexpr int low_count = (low_lmax + 1) * (low_lmax + 1);"
    yield "constexpr int hess_count = (low_lmax - 1) * (low_lmax - 1);"


def orders(l):
    return [0] + [m for k in range(1, l+1) for m in (k, -k)]


@lru_cache(None)
def unitary(l):
    """Rows use ABACUS order, columns use complex m = -l,...,l."""
    u = sp.zeros(2*l+1)
    u[0, l] = 1
    for m in range(1, l+1):
        u[2*m-1, l+m] = 1/sp.sqrt(2)
        u[2*m-1, l-m] = (-1)**m/sp.sqrt(2)
        u[2*m, l+m] = -sp.I/sp.sqrt(2)
        u[2*m, l-m] = sp.I*(-1)**m/sp.sqrt(2)
    assert u * u.H == sp.eye(2*l+1)
    return u


@lru_cache(None)
def lowering(l):
    plus, minus, dz = (sp.zeros(2*l+1, 2*l-1) for _ in XYZ)
    ratio = sp.Rational(2*l+1, 2*l-1)
    for m in range(-l, l+1):
        if m <= l-2:
            plus[l+m, l+m] = sp.sqrt(ratio*(l-m)*(l-m-1))
        if m >= 2-l:
            minus[l+m, l+m-2] = -sp.sqrt(ratio*(l+m)*(l+m-1))
        if abs(m) < l:
            dz[l+m, l+m-1] = sp.sqrt(ratio*(l*l-m*m))
    complex_ops = ((plus+minus)/2, (plus-minus)/(2*sp.I), dz)
    return [unitary(l)*d*unitary(l-1).H for d in complex_ops]


def reference(l, m):
    k = abs(m)
    p = sp.Poly(sp.diff(sp.legendre(l, T), T, k), T)
    radial = sum(a*Z**j*R2**((l-k-j)//2) for (j,), a in p.terms())
    phase = (X+sp.I*Y)**k
    norm = sp.sqrt((1+int(k > 0))*(2*l+1)*sp.factorial(l-k)/(4*sp.pi*sp.factorial(l+k)))
    return sp.expand((-1)**k*norm*radial*(sp.im(phase) if m < 0 else sp.re(phase)))


def recurrence(l, m):
    """Use symbols for earlier channels so CSE never expands a previous shell."""
    def v(n, k):
        return sp.Symbol("v" + str(n*n + orders(n).index(k)))

    if l == 0:
        return 1/(2*sp.sqrt(sp.pi))
    if l == 1:
        return sp.sqrt(3/(4*sp.pi))*[Z, -X, -Y][orders(1).index(m)]
    if l == 2:
        # Fold the l=1 normalization into each bilinear term before rounding.
        if m == 0:
            return sp.sqrt(5/sp.pi)*(3*Z**2 - sp.Symbol("r2"))/4
        if abs(m) == 1:
            return -sp.sqrt(15/sp.pi)*Z*(X if m > 0 else Y)/2
        if m == 2:
            return sp.sqrt(15/sp.pi)*(X**2-Y**2)/4
        return sp.sqrt(15/sp.pi)*X*Y/2
    if abs(m) == l:
        c = -sp.sqrt(sp.Rational(2*l+1, 2*l))
        a, b = v(l-1, l-1), v(l-1, 1-l)
        return c*(X*a-Y*b if m > 0 else Y*a+X*b)
    den = l*l-m*m
    a = sp.sqrt(sp.Rational(4*l*l-1, den))
    result = a*Z*v(l-1, m)
    if abs(m) <= l-2:
        b = sp.sqrt(sp.Rational((2*l+1)*((l-1)**2-m*m), (2*l-3)*den))
        result -= b*sp.Symbol("r2")*v(l-2, m)
    return result


def derive():
    refs, formulas, derivatives = [], [], []
    stats = [[], []]
    substitutions = {sp.Symbol("r2"): R2}
    for l in range(LIMIT+1):
        first = lowering(l) if l else []
        second = []
        if l >= 2:
            prev = lowering(l-1)
            for i, j in PAIRS:
                op = first[i]*prev[j]
                assert op == first[j]*prev[i]
                second.append(op)
            assert second[0]+second[3]+second[5] == sp.zeros(2*l+1, 2*l-3)
        for row, m in enumerate(orders(l)):
            ref = reference(l, m)
            value = recurrence(l, m)
            assert sp.expand(value.xreplace(substitutions)-ref) == 0
            substitutions[sp.Symbol(f"v{len(refs)}")] = ref
            refs.append(ref)
            formulas.append(value)
            components = []
            for order, (ops, axes) in enumerate(((first, [(i,) for i in range(3)]), (second, PAIRS))):
                for d, indices in enumerate(axes):
                    terms = {}
                    if ops:
                        for k, c in enumerate(ops[d].row(row)):
                            if c:
                                terms[(l-order-1)**2+k] = c
                    exact = sp.diff(ref, *(XYZ[i] for i in indices))
                    assert sp.expand(sum(c*refs[k] for k, c in terms.items())-exact) == 0
                    stats[order].append(len(terms))
                    components.append(terms)
            derivatives.append(components)
    assert [len(s) for s in stats] == [d * (LIMIT+1)**2 for d in (3, 6)]
    if LIMIT == 6:
        assert [(sum(s), max(s)) for s in stats] == [(158, 2), (267, 3)]
    return refs, formulas, derivatives


def cpp(expr):
    if expr.is_number:
        return f"Real({float(expr.evalf(40))!r})"
    if expr.is_Symbol:
        return str(expr)
    if expr.is_Add:
        return "(" + " + ".join(map(cpp, expr.as_ordered_terms())).replace(" + -", " - ") + ")"
    if expr.is_Pow:
        return "(" + " * ".join([cpp(expr.base)]*int(expr.exp)) + ")"
    if expr.is_Mul:
        number, rest = expr.as_independent(*expr.free_symbols, as_Add=False)
        factors = [cpp(a) for a in sp.Mul.make_args(rest)]
        if "z" in factors:
            factors.remove("z")
            factors.insert(0, "z")
        if number == -1:
            return "-" + " * ".join(factors)
        if number != 1:
            factors.insert(0, cpp(number))
        return " * ".join(factors)
    raise ValueError(expr)


def values(formulas):
    slope = sp.diff(formulas[1], Z)
    yield f"constexpr double y10_norm = {float(slope.evalf(40))!r};"
    yield """//! Evaluate through the requested shell, reusing intermediates before rounding the output.
template <typename Real, bool Angular, int L, typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
void low_values(int requested, Real x, Real y, Real z, std::size_t stride, Output *out) {
const int limit=L<0?requested:L;"""
    for l in range(LIMIT+1):
        if l == 2:
            yield "const Real r2 = Angular ? Real(1) : x*x+y*y+z*z;"
        for lm in range(l*l, (l+1)**2):
            yield f"const Real v{lm} = {cpp(formulas[lm])};"
            yield f"out[{lm}*stride] = static_cast<Output>(v{lm});"
        if l < LIMIT:
            yield f"if (limit == {l}) return;"
    yield "}"


def angular_batch():
    """Factor the azimuth out of each pair and normalize the Legendre polynomial at output."""
    yield """//! Real angular batch values on a unit direction.
template<int L,typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
void angular_batch(int limit,double x,double y,double z,std::size_t stride,Output* out) {"""
    exact = {}
    for l in range(LIMIT+1):
        if l == 1:
            yield "const double c1=x;"
            yield "const double s1=y;"
        elif l > 1:
            yield f"const double c{l}=x*c{l-1}-y*s{l-1};"
            yield f"const double s{l}=y*c{l-1}+x*s{l-1};"
        for m in range(l+1):
            label = f"p{l}_{m}"
            if l == m:
                value = (-1)**m*sp.sqrt(sp.binomial(2*m, m)/4**m)
                rhs = repr(float(value.evalf(40)))
            elif l == m+1:
                a = sp.sqrt(2*m+1)
                value = a*Z*exact[l-1, m]
                rhs = f"{float(a)!r}*z*p{l-1}_{m}"
            else:
                den = l*l-m*m
                a = (2*l-1)/sp.sqrt(den)
                b = sp.sqrt(sp.Rational((l-1)**2-m*m, den))
                value = a*Z*exact[l-1, m]-b*exact[l-2, m]
                rhs = f"{float(a)!r}*z*p{l-1}_{m}-{float(b)!r}*p{l-2}_{m}"
            exact[l, m] = value
            norm = sp.sqrt((2*l+1)*(1+int(m>0))/(4*sp.pi))
            ref = (-1)**m*sp.sqrt(sp.factorial(l-m)/sp.factorial(l+m))*sp.diff(sp.legendre(l,Z),Z,m)
            assert sp.expand(value-ref) == 0
            yield f"const double {label}={rhs};"
            j = l*l + (2*m-1 if m else 0)
            scale = f"{float(norm)!r}*{label}"
            if m == 0:
                yield f"out[{j}*stride]=static_cast<Output>({scale});"
            else:
                yield f"out[{j}*stride]=static_cast<Output>({scale}*c{m});"
                yield f"out[{j+1}*stride]=static_cast<Output>({scale}*s{m});"
        if l < LIMIT:
            yield f"if ((L<0?limit:L)=={l}) return;"
    yield "}"


def reduced_terms(refs, ops):
    """Eliminate coordinates that cancel exactly between lowering terms."""
    reduced = {}
    for lm, rows in enumerate(ops):
        for i, row in enumerate(rows):
            if len(row) < 2:
                continue
            terms = [c*refs[j] for j, c in row.items()]
            exact = sp.expand(sum(terms))
            if any(term.free_symbols - exact.free_symbols for term in terms):
                reduced[lm, i] = sp.factor(exact)
    return reduced


def first_shell(expr):
    """Reuse the three first-shell values and absorb their common norm into the coefficient."""
    scale = 2*sp.sqrt(sp.pi/3)
    values = [sp.Symbol(f"v[{i}]") for i in (1, 2, 3)]
    coords = {X: -scale*values[1], Y: -scale*values[2], Z: scale*values[0]}
    result = sp.factor(expr.xreplace(coords))
    basis = dict(zip(values, (reference(1, m) for m in orders(1))))
    assert sp.expand(result.xreplace(basis) - expr) == 0
    return cpp(result)


def scaled_derivatives(reduced):
    coords = {x: sp.Symbol(f"q[{i}]") for i, x in enumerate(XYZ)}
    yield """//! Remove exact cancellations before rounding the scaled derivatives.
template <int Order, bool HessOnly>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
void reduced_derivs(int lm, const Scaled *q, Scaled *out) {
    using Real = double;
    switch (lm) {"""
    for lm in sorted({lm for lm, i in reduced}):
        yield f"case {lm}:"
        for indices, cond in ((range(3), "Order > 0 && !HessOnly"), (range(3, 9), "Order == 2")):
            entries = [i for i in indices if (lm, i) in reduced]
            if entries:
                yield f"if ({cond}) {{"
                for i in entries:
                    yield f"out[{i+1}] = {cpp(reduced[lm, i].xreplace(coords))};"
                yield "}"
        yield "break;"
    yield "} }"


def derivatives(ops, reduced, hessian):
    name = "hess" if hessian else "grad"
    for l in range(LIMIT+1):
        if hessian:
            yield f"""//! Write the six symmetric entries for shell {l}.
template <typename Real, typename Rows>
void hess_{l}(const Real *v, Rows &out) {{"""
        else:
            yield f"""//! Write solid or projected angular derivatives for shell {l}.
template <int Axis, bool Angular, typename Real, typename Output>
void grad_{l}(const Real *v, const Real *u, Real inv, std::size_t stride, std::size_t pitch, Output *out) {{"""
        for lm in range(l*l, (l+1)**2):
            rows = ops[lm][3:] if hessian else ops[lm][:3]
            for i, row in enumerate(rows):
                key = lm, i + (3 if hessian else 0)
                if key in reduced:
                    rhs = first_shell(reduced[key])
                else:
                    expr = sum(c*sp.Symbol(f"v[{j}]") for j, c in row.items())
                    rhs = cpp(sp.sympify(expr).subs(sp.Symbol("v[0]"), 1/(2*sp.sqrt(sp.pi))))
                if hessian:
                    yield f"out[{lm}][{i}] = {rhs};"
                else:
                    yield f"const Real d{lm}_{i}={rhs};"
                    yield f"store_grad<Axis,Angular>({l},{lm},{i},d{lm}_{i},v,u,inv,stride,pitch,out);"
        yield "}"
    params = "typename Rows" if hessian else "int Axis, bool Angular, typename Output"
    args = "Rows &out" if hessian else "const Real *u, Real inv, std::size_t stride, std::size_t pitch, Output *out"
    yield f"template <typename Real, {params}> void low_{name}(int limit,const Real *v,{args}) {{"
    for l in range(LIMIT+1):
        call = "(v,out)" if hessian else "<Axis,Angular>(v,u,inv,stride,pitch,out)"
        yield f"{name}_{l}{call};"
        if l < LIMIT:
            yield f"if (limit == {l}) return;"
    yield "}"


def channels(refs, l, suffix, indices):
    used = set().union(*(refs[lm].free_symbols for lm in indices))
    coords = "q" if used else ""
    yield f"""//! Selected solid harmonic and requested Cartesian derivatives for shell {l}.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
void channel_{l}{suffix}(int lm,const Real *{coords},Real *out) {{"""
    for i, coord in enumerate(XYZ):
        if coord in used:
            yield f"const Real {coord}=q[{i}];"
    yield "switch(lm) {"
    for lm in indices:
        yield f"case {lm}: {{"
        p = refs[lm]
        exprs = [p] + [sp.diff(p, a) for a in XYZ] + [sp.diff(p, XYZ[i], XYZ[j]) for i, j in PAIRS]
        # Extract the exact common normalization before eliminating polynomial subexpressions.
        norm = abs(sp.Poly(p, *XYZ).LC())
        tmp, out = sp.cse([sp.expand(e/norm) for e in exprs], symbols=sp.numbered_symbols("t"))
        for var, e in tmp:
            yield f"const Real {var}={cpp(e)};"
        for i, e in enumerate(out):
            if i in (1, 4):
                yield f"if (Order == {int(i == 4)}) return;"
            yield f"out[{i}] = {cpp(norm*e)};"
        yield "return; }"
    yield "} }"


def device_factors():
    """Factor the triangular recurrence coefficients into one-dimensional tables."""
    yield "#if defined(__CUDACC__) || defined(__HIPCC__)"
    yield "//! (1/sqrt(n), sqrt((n-1)/n)) for both l-m and l+m."
    yield "static __device__ __constant__ double device_norm[2 * device_lmax + 1][2] = {"
    yield "{0.,0.},"
    for n in range(1, 2*DEVICE_LIMIT+1):
        yield f"{{{float(1/sp.sqrt(n))!r},{float(sp.sqrt(sp.Rational(n-1,n)))!r}}},"
    yield "};"
    yield "//! Shell factors for the two recurrence terms and the diagonal."
    yield "static __device__ __constant__ double device_shell[device_lmax + 1][3] = {"
    yield "{0.,0.,0.},"
    for l in range(1, DEVICE_LIMIT+1):
        a = sp.sqrt(4*l*l-1)
        b = sp.sqrt(sp.Rational(2*l+1, 2*l-3)) if l>1 else 0
        c = -sp.sqrt(sp.Rational(2*l+1, 2*l)) if l>1 else -sp.sqrt(3)
        yield f"{{{float(a)!r},{float(b)!r},{float(c)!r}}},"
    yield "};"
    yield "//! Normalization of (x + i y)^m in the real basis."
    yield "static __device__ __constant__ float device_diag[device_lmax + 1] = {"
    for m in range(DEVICE_LIMIT+1):
        diag = (-1)**m * sp.sqrt((1+int(m>0))*(2*m+1)*sp.binomial(2*m,m)/(4**(m+1)*sp.pi))
        yield f"{float(diag)!r}f,"
    yield "};"
    yield "#endif"


def columns(which):
    """Store successive normalized column factors contiguously for device reads."""
    yield "#if defined(__CUDACC__) || defined(__HIPCC__)"
    yield f"static __device__ __constant__ float column_{which}[]={{"
    for m in range(DEVICE_LIMIT):
        for l in range(m+1, DEVICE_LIMIT+1):
            den = l*l-m*m
            if which == "a":
                value = sp.sqrt(sp.Rational(4*l*l-1, den))
            else:
                value = sp.sqrt(sp.Rational((2*l+1)*((l-1)**2-m*m), (2*l-3)*den))
            yield f"{float(value):#.9g}f" + ("," if m != DEVICE_LIMIT-1 else "")
    yield "};"
    yield "#endif"


def emit(name, lines, check):
    guard = "MODULE_BASE_YLM_GENERATED_" + name.upper() + "_H"
    body = (" " if name in ("device_a", "device_b") else "\n").join(lines)
    if name in ("device_a", "device_b"):
        body = body.replace("__HIPCC__) ", "__HIPCC__)\n").replace("; #endif", ";\n#endif")
    include = ""
    if name == "device_coeff":
        include = f'#include "{MODULE}/generated/ylm_limits.h"'
    elif name in ("values", "unit_values"):
        include = "#include <cstddef>"
    elif name == "gradient":
        include = f'#include "{MODULE}/ylm_angular.h"'
    elif name == "reduced":
        include = f'#include "{MODULE}/ylm_scale.h"'
    code = f"""// Generated by python3 tools/05_param_generation/generate_ylm.py
#ifndef {guard}
#define {guard}
{include}
namespace ModuleBase {{
namespace harmonics {{
{body}
}}
}}
#endif
"""
    path = DEST / ("ylm_" + name + ".h")
    formatted = subprocess.run(["clang-format", "--assume-filename="+str(path)],
                               input=code, text=True, capture_output=True, check=True).stdout
    if len(formatted.splitlines()) > 500:
        raise ValueError(f"{path} exceeds 500 lines")
    if check:
        if path.read_text() != formatted:
            raise SystemExit(f"Regenerate {path}")
    else:
        path.write_text(formatted)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    check = parser.parse_args().check
    refs, formulas, ops = derive()
    if not check:
        DEST.mkdir(exist_ok=True)
    emit("limits", degrees(), check)
    for which in ("a", "b"):
        emit("device_" + which, columns(which), check)
    emit("device_coeff", device_factors(), check)
    emit("values", values(formulas), check)
    emit("unit_values", angular_batch(), check)
    reduced = reduced_terms(refs, ops)
    emit("reduced", scaled_derivatives(reduced), check)
    emit("hessian", derivatives(ops, reduced, True), check)
    emit("gradient", derivatives(ops, reduced, False), check)
    for l in range(LIMIT+1):
        indices = range(l*l, (l+1)**2)
        if l == LIMIT:
            emit(f"channel_l{l}a", channels(refs, l, "a", indices[:SPLIT]), check)
            emit(f"channel_l{l}b", channels(refs, l, "b", indices[SPLIT:]), check)
        else:
            emit(f"channel_l{l}", channels(refs, l, "", indices), check)


if __name__ == "__main__":
    main()
