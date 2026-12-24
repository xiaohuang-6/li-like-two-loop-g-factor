#!/usr/bin/env python3
"""Pure-stdlib machine verifier for PC-015584 baseline audit repository."""

from decimal import Decimal, getcontext
from fractions import Fraction
import gzip
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile

getcontext().prec = 50

ALPHA_INV = Decimal("137.035999")
ALPHA = Decimal(1) / ALPHA_INV
ALPHA_F = 1.0 / 137.035999


def gauss_legendre(n):
    """Return Gauss-Legendre nodes and weights on [-1, 1] using pure stdlib."""
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(50):
            p0, p1 = 1.0, 0.0
            for k in range(1, n + 1):
                p0, p1 = ((2.0 * k - 1.0) * x * p0 - (k - 1.0) * p1) / k, p0
            dp = n * (x * p0 - p1) / (x * x - 1.0)
            dx = -p0 / dp
            x += dx
            if abs(dx) < 1e-15:
                break
        w = 2.0 / ((1.0 - x * x) * dp * dp)
        xs[i] = -x
        xs[n - 1 - i] = x
        ws[i] = w
        ws[n - 1 - i] = w
    return xs, ws


def uehling_ref(z, alpha, nodes, weights):
    """Independent pure-stdlib evaluation of 2s point-Coulomb Dirac + Uehling virial quantities."""
    g = math.sqrt(1.0 - z * z)
    E = math.sqrt(0.5 * (1.0 + g))
    q = z * E / (1.0 + g)
    b = -z / (1.0 + g)
    c = (q + (1.0 + E) * b) / (g + z * q / (1.0 + E))
    d = -q * c / (1.0 + E)
    coeffs = (1.0 + b * b, 2.0 * (c + b * d), c * c + d * d)
    powers = (2.0 * g, 2.0 * g + 1.0, 2.0 * g + 2.0)

    def mom(x, k=0):
        return sum(
            coeffs[m] * math.gamma(powers[m] + 1.0 + k) / (x ** (powers[m] + 1.0 + k))
            for m in range(3)
        )

    norm = mom(2.0 * q, 0)
    C = -z * 2.0 * alpha / (3.0 * math.pi) / norm
    acc_e = 0.0
    acc_g = 0.0
    for u0, w0 in zip(nodes, weights):
        u = (u0 + 1.0) * 11.0
        t = math.cosh(u)
        tu = math.tanh(u)
        a0 = 11.0 * w0 * tu * tu * (1.0 + 0.5 / (t * t))
        s = 2.0 * q + 2.0 * t
        m_m1 = mom(s, -1)
        m_0 = mom(s, 0)
        acc_e += a0 * m_m1
        acc_g += a0 * (m_m1 + 2.0 * t * m_0)
    dE = C * acc_e
    dg = (4.0 / 3.0) * C * acc_g
    vir = mom(2.0 * q, -1) / norm - z / (4.0 * g * E)
    return E, 2.0 / 3.0 * (1.0 + 2.0 * E), dE, dg, vir


def check_exact_series():
    """Verify exact rational Taylor series coefficients of E_{2s}(z) and g_D(2s; z) through z^8."""
    # (1 - x)^(1/2) = sum_{k>=0} binom(1/2, k) (-x)^k
    def binom_half(k):
        num = Fraction(1, 1)
        for j in range(k):
            num *= Fraction(1, 2) - j
        return num / math.factorial(k)

    # gamma(x) = sqrt(1 - x), x = z^2
    gam = [binom_half(k) * ((-1) ** k) for k in range(5)]
    # (1 + gamma)/2 = 1 + sum_{k>=1} (gam[k]/2) x^k
    u = [Fraction(1, 1)] + [gam[k] / 2 for k in range(1, 5)]
    # E = sqrt(u) via truncated power series recurrence
    E = [Fraction(0, 1)] * 5
    E[0] = Fraction(1, 1)
    for n in range(1, 5):
        s = u[n] - sum(E[j] * E[n - j] for j in range(1, n))
        E[n] = s / 2

    expected_E = [
        Fraction(1, 1),
        Fraction(-1, 8),
        Fraction(-5, 128),
        Fraction(-21, 1024),
        Fraction(-429, 32768),
    ]
    assert E == expected_E, f"E series mismatch: {E} != {expected_E}"

    gD = [Fraction(2, 3) * ((1 if n == 0 else 0) + 2 * E[n]) for n in range(5)]
    expected_gD = [
        Fraction(2, 1),
        Fraction(-1, 6),
        Fraction(-5, 96),
        Fraction(-7, 256),
        Fraction(-143, 8192),
    ]
    assert gD == expected_gD, f"gD series mismatch: {gD} != {expected_gD}"
    return E, gD


def verify_repo(repo_dir):
    """Run full verification checks on repo_dir; raise AssertionError on any failure."""
    data_dir = os.path.join(repo_dir, "data")
    manifest_path = os.path.join(data_dir, "manifest.json")
    if not os.path.isfile(manifest_path):
        raise AssertionError("missing data/manifest.json")

    with open(manifest_path, "r") as f:
        manifest = json.load(f)
    if manifest.get("problem_id") != "PC-015584":
        raise AssertionError("manifest problem_id mismatch")

    expected_files = ["problem.json.gz", "solve.py.gz"] + [
        f"results_{i}.json.gz" for i in range(6)
    ]
    artifacts = manifest.get("artifacts", {})
    if sorted(artifacts.keys()) != sorted(expected_files):
        raise AssertionError("manifest artifact keys mismatch")

    for fn in expected_files:
        p = os.path.join(data_dir, fn)
        if not os.path.isfile(p):
            raise AssertionError(f"missing artifact {fn}")
        raw = open(p, "rb").read()
        sha = hashlib.sha256(raw).hexdigest()
        meta = artifacts[fn]
        if sha != meta["sha256"] or len(raw) != meta["bytes"]:
            raise AssertionError(f"digest/size mismatch for {fn}")

    # Check exact rational small-z series
    check_exact_series()

    # Load all 6 result files and verify every one of the 768 rows
    loaded = {}
    max_vir = {82: 0.0, 92: 0.0}
    max_E_err = 0.0
    max_g0_err = 0.0
    for task in range(6):
        with gzip.open(os.path.join(data_dir, f"results_{task}.json.gz"), "rt") as f:
            obj = json.load(f)
        if obj.get("pc") != 15584:
            raise AssertionError(f"task {task}: unexpected pc id")
        if obj.get("task") != task:
            raise AssertionError(f"task {task}: mismatched task index")
        if obj.get("target") != 128:
            raise AssertionError(f"task {task}: unexpected target")
        samples = obj.get("samples", {})
        if len(samples) != 128:
            raise AssertionError(f"task {task}: expected 128 samples, got {len(samples)}")
        Zmax = 82 if task % 2 == 0 else 92
        for j in range(128):
            key = str(j)
            if key not in samples:
                raise AssertionError(f"task {task}: missing sample {j}")
            r = samples[key]
            Zeff_exp = Zmax * (j + 1) / 128.0
            if abs(r["effective_Z"] - Zeff_exp) > 1e-12:
                raise AssertionError(f"task {task} j={j}: effective_Z mismatch")
            z = Decimal(Zmax) * ALPHA * Decimal(j + 1) / Decimal(128)
            gam = (Decimal(1) - z * z).sqrt()
            E_ref = ((Decimal(1) + gam) / Decimal(2)).sqrt()
            g0_ref = (Decimal(2) / Decimal(3)) * (Decimal(1) + Decimal(2) * E_ref)
            e_err = abs(r["E"] - float(E_ref))
            g_err = abs(r["g0"] - float(g0_ref))
            max_E_err = max(max_E_err, e_err)
            max_g0_err = max(max_g0_err, g_err)
            if e_err > 1e-14 or g_err > 1e-14:
                raise AssertionError(f"task {task} j={j}: Dirac E/g0 mismatch")
            if abs(r["virial_error"]) > 1e-14:
                raise AssertionError(f"task {task} j={j}: virial_error too large")
            if not (r["Uehling_E"] < 0.0 and r["Uehling_g"] < 0.0):
                raise AssertionError(f"task {task} j={j}: unexpected sign of Uehling term")
            max_vir[Zmax] = max(max_vir[Zmax], abs(r["virial_error"]))
        loaded[task] = samples

    # Independent Gauss-Legendre recomputation on representative rows (N=128)
    nodes128, weights128 = gauss_legendre(128)
    max_gl_dE_rel = 0.0
    max_gl_dg_rel = 0.0
    for task in (0, 1):
        Zmax = 82 if task == 0 else 92
        for j in (0, 31, 63, 127):
            r = loaded[task][str(j)]
            z = Zmax * ALPHA_F * (j + 1) / 128.0
            _, _, dE_ref, dg_ref, vir_ref = uehling_ref(z, ALPHA_F, nodes128, weights128)
            rel_e = abs(r["Uehling_E"] - dE_ref) / abs(dE_ref)
            rel_g = abs(r["Uehling_g"] - dg_ref) / abs(dg_ref)
            max_gl_dE_rel = max(max_gl_dE_rel, rel_e)
            max_gl_dg_rel = max(max_gl_dg_rel, rel_g)
            if rel_e > 1e-11 or rel_g > 1e-11:
                raise AssertionError(
                    f"task {task} j={j}: GL mismatch rel_e={rel_e:.3e} rel_g={rel_g:.3e}"
                )

    # Check exact small-z asymptotic limits (-4/15 + 5pi/48 z, -16/15 + 5pi/9 z)
    r0 = loaded[4]["0"]
    z0 = r0["effective_Z"] * ALPHA_F
    ce0 = r0["Uehling_E"] / ((ALPHA_F / math.pi) * (z0 ** 4) / 8.0)
    cg0 = r0["Uehling_g"] / ((ALPHA_F / math.pi) * (z0 ** 4) / 8.0)
    if abs(ce0 - (-4.0 / 15.0)) > 0.002 or abs(cg0 - (-16.0 / 15.0)) > 0.01:
        raise AssertionError(f"small-z leading coeff mismatch: ce={ce0}, cg={cg0}")
    if abs((ce0 + 4.0 / 15.0) / z0 - 5.0 * math.pi / 48.0) > 0.02:
        raise AssertionError("small-z O(z) dE_U mismatch")
    if abs((cg0 + 16.0 / 15.0) / z0 - 5.0 * math.pi / 9.0) > 0.06:
        raise AssertionError("small-z O(z) dg_U mismatch")

    # Quadrature convergence across N=128, 256, 512
    conv = {}
    for Zmax, (i0, i1, i2) in ((82, (0, 2, 4)), (92, (1, 3, 5))):
        dE01 = max(
            abs(loaded[i0][str(j)]["Uehling_E"] - loaded[i1][str(j)]["Uehling_E"])
            / abs(loaded[i1][str(j)]["Uehling_E"])
            for j in range(128)
        )
        dE12 = max(
            abs(loaded[i1][str(j)]["Uehling_E"] - loaded[i2][str(j)]["Uehling_E"])
            / abs(loaded[i2][str(j)]["Uehling_E"])
            for j in range(128)
        )
        dg01 = max(
            abs(loaded[i0][str(j)]["Uehling_g"] - loaded[i1][str(j)]["Uehling_g"])
            / abs(loaded[i1][str(j)]["Uehling_g"])
            for j in range(128)
        )
        dg12 = max(
            abs(loaded[i1][str(j)]["Uehling_g"] - loaded[i2][str(j)]["Uehling_g"])
            / abs(loaded[i2][str(j)]["Uehling_g"])
            for j in range(128)
        )
        if max(dE01, dE12, dg01, dg12) > 1e-12:
            raise AssertionError(f"Z={Zmax}: quadrature convergence exceeded 1e-12")
        conv[Zmax] = (dE01, dE12, dg01, dg12)

    return {
        "rows_verified": 768,
        "max_E_err": max_E_err,
        "max_g0_err": max_g0_err,
        "max_vir_82": max_vir[82],
        "max_vir_92": max_vir[92],
        "max_gl_dE_rel": max_gl_dE_rel,
        "max_gl_dg_rel": max_gl_dg_rel,
        "ce0": ce0,
        "cg0": cg0,
        "conv": conv,
        "z82_end": loaded[4]["127"],
        "z92_end": loaded[5]["127"],
    }


def run_tamper_tests(repo_dir):
    """Run 12 fail-closed tamper tests in isolated temporary copies."""
    def mutate_result(tmp, task, fn):
        p = os.path.join(tmp, "data", f"results_{task}.json.gz")
        with gzip.open(p, "rt") as f:
            obj = json.load(f)
        fn(obj)
        with open(p, "wb") as f:
            with gzip.GzipFile(filename="", mode="wb", fileobj=f, compresslevel=9, mtime=0) as gz:
                gz.write(json.dumps(obj).encode())
        # Refresh manifest so semantic check itself is tested (except for digest test)
        mp = os.path.join(tmp, "data", "manifest.json")
        m = json.load(open(mp))
        raw = open(p, "rb").read()
        m["artifacts"][f"results_{task}.json.gz"] = {
            "sha256": hashlib.sha256(raw).hexdigest(),
            "bytes": len(raw),
        }
        with open(mp, "w") as f:
            json.dump(m, f, indent=2)

    cases = [
        ("missing_manifest", lambda t: os.remove(os.path.join(t, "data", "manifest.json"))),
        (
            "bad_digest",
            lambda t: json.dump(
                {**json.load(open(os.path.join(t, "data", "manifest.json"))), "artifacts": {
                    **json.load(open(os.path.join(t, "data", "manifest.json")))["artifacts"],
                    "solve.py.gz": {"sha256": "0" * 64, "bytes": 1},
                }},
                open(os.path.join(t, "data", "manifest.json"), "w"),
            ),
        ),
        ("bad_problem_id", lambda t: json.dump(
            {**json.load(open(os.path.join(t, "data", "manifest.json"))), "problem_id": "PC-999999"},
            open(os.path.join(t, "data", "manifest.json"), "w"),
        )),
        ("missing_artifact", lambda t: os.remove(os.path.join(t, "data", "solve.py.gz"))),
        ("bad_pc_field", lambda t: mutate_result(t, 0, lambda o: o.__setitem__("pc", 12345))),
        ("bad_task_index", lambda t: mutate_result(t, 0, lambda o: o.__setitem__("task", 9))),
        ("missing_sample_row", lambda t: mutate_result(t, 0, lambda o: o["samples"].pop("0"))),
        ("bad_effective_Z", lambda t: mutate_result(t, 0, lambda o: o["samples"]["127"].__setitem__("effective_Z", 81.0))),
        ("altered_E", lambda t: mutate_result(t, 0, lambda o: o["samples"]["127"].__setitem__("E", 0.99))),
        ("altered_g0", lambda t: mutate_result(t, 1, lambda o: o["samples"]["127"].__setitem__("g0", 1.99))),
        ("altered_virial_error", lambda t: mutate_result(t, 0, lambda o: o["samples"]["0"].__setitem__("virial_error", 1e-6))),
        ("altered_Uehling_g", lambda t: mutate_result(t, 1, lambda o: o["samples"]["127"].__setitem__("Uehling_g", 1e-4))),
    ]
    passed = 0
    for name, mutator in cases:
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copytree(os.path.join(repo_dir, "data"), os.path.join(tmp, "data"))
            mutator(tmp)
            try:
                verify_repo(tmp)
            except AssertionError:
                passed += 1
            else:
                raise AssertionError(f"tamper test '{name}' unexpectedly passed")
    return passed, len(cases)


def main():
    repo_dir = os.path.dirname(os.path.abspath(__file__))
    res = verify_repo(repo_dir)
    passed, total = run_tamper_tests(repo_dir)
    z82 = res["z82_end"]
    z92 = res["z92_end"]
    print("PC-015584 VERIFICATION SUMMARY")
    print(f"exact_series_checked: E_2s and g_D(2s) through z^8 = PASS")
    print(f"rows_verified: {res['rows_verified']}")
    print(f"max_E_err_vs_decimal50: {res['max_E_err']:.3e}")
    print(f"max_g0_err_vs_decimal50: {res['max_g0_err']:.3e}")
    print(f"max_virial_error_Z82: {res['max_vir_82']:.3e}")
    print(f"max_virial_error_Z92: {res['max_vir_92']:.3e}")
    print(f"max_GL128_dE_rel_err: {res['max_gl_dE_rel']:.3e}")
    print(f"max_GL128_dg_rel_err: {res['max_gl_dg_rel']:.3e}")
    print(f"small_z_j0_dE_coeff: {res['ce0']:.8f} (limit -4/15 = {-4/15:.8f})")
    print(f"small_z_j0_dg_coeff: {res['cg0']:.8f} (limit -16/15 = {-16/15:.8f})")
    for Zmax in (82, 92):
        dE01, dE12, dg01, dg12 = res["conv"][Zmax]
        print(
            f"conv_Z{Zmax}: dE_128_256={dE01:.3e} dE_256_512={dE12:.3e} "
            f"dg_128_256={dg01:.3e} dg_256_512={dg12:.3e}"
        )
    print(
        f"Z82_N512_endpoint: E={z82['E']:.15f} g0={z82['g0']:.15f} "
        f"dE_U={z82['Uehling_E']:.15e} dg_U={z82['Uehling_g']:.15e}"
    )
    print(
        f"Z92_N512_endpoint: E={z92['E']:.15f} g0={z92['g0']:.15f} "
        f"dE_U={z92['Uehling_E']:.15e} dg_U={z92['Uehling_g']:.15e}"
    )
    print(f"tamper_tests: {passed}/{total} rejected")
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
