
from decimal import Decimal, localcontext
import csv
import sys
from pathlib import Path

def exact(s):
    return Decimal.from_float(float.fromhex(s))

with open(sys.argv[1]) as f:
    rows = [[exact(t) for t in line.split()] for line in f]

with open(sys.argv[2]) as f:
    records = [[exact(t) for t in line.split()] for line in f]

out = Path(sys.argv[3])

lam = records[0][0]

candidates = {
    "SVD": records[1],
    "Equilibrated_QR": records[2]
}

X = [r[:-1] for r in rows]
Y = [r[-1] for r in rows]

n = len(X)
p = len(X[0])

assert n == 160 and p == 18

def reference(precision):
    with localcontext() as ctx:

        ctx.prec = precision

        xm = [
            sum(row[j] for row in X) / n
            for j in range(p)
        ]

        ym = sum(Y) / n

        xc = [
            [row[j] - xm[j] for j in range(p)]
            for row in X
        ]

        yc = [y - ym for y in Y]

        M = [
            [
                sum(row[i] * row[j] for row in xc)
                + (n * lam if i == j else 0)
                for j in range(p)
            ]
            for i in range(p)
        ]

        rhs = [
            sum(xc[k][i] * yc[k] for k in range(n))
            for i in range(p)
        ]

        L = [
            [Decimal(0) for _ in range(p)]
            for _ in range(p)
        ]

        for i in range(p):
            for j in range(i + 1):

                v = M[i][j] - sum(
                    L[i][k] * L[j][k]
                    for k in range(j)
                )

                if i == j:
                    assert v > 0
                    L[i][j] = v.sqrt()
                else:
                    L[i][j] = v / L[j][j]

        w = [Decimal(0)] * p

        for i in range(p):
            w[i] = (
                rhs[i] - sum(
                    L[i][j] * w[j] for j in range(i)
                )
            ) / L[i][i]

        beta = [Decimal(0)] * p

        for i in reversed(range(p)):
            beta[i] = (
                w[i] - sum(
                    L[j][i] * beta[j]
                    for j in range(i + 1, p)
                )
            ) / L[i][i]

        intercept = ym - sum(
            xm[j] * beta[j] for j in range(p)
        )

        residual = [
            sum(M[i][j] * beta[j] for j in range(p))
            - rhs[i]
            for i in range(p)
        ]

        denom = (
            max(sum(abs(v) for v in row) for row in M)
            * max(abs(v) for v in beta)
            + max(abs(v) for v in rhs)
        )

        backward = max(abs(v) for v in residual) / denom

        assert backward < Decimal("1e-65")

        return [intercept] + beta, backward

ref80, res80 = reference(80)
ref110, res110 = reference(110)

with localcontext() as ctx:

    ctx.prec = 110

    agreement = max(
        abs(a-b) for a,b in zip(ref80, ref110)
    ) / max(abs(v) for v in ref110)

    assert agreement < Decimal("1e-45")

    with open(
        out / "current_reference_verification.csv",
        "w", newline=""
    ) as f:

        writer = csv.writer(f)
        writer.writerow(["metric", "value"])
        writer.writerow(["backward_80", str(res80)])
        writer.writerow(["backward_110", str(res110)])
        writer.writerow(["precision_agreement", str(agreement)])
        writer.writerow(["status", "PASS"])

    with open(
        out / "current_reference_coefficients.csv",
        "w", newline=""
    ) as f:

        writer = csv.writer(f)

        writer.writerow([
            "coefficient", "precision_80", "precision_110"
        ])

        for j, (a,b) in enumerate(zip(ref80, ref110)):

            label = "Intercept" if j == 0 else f"x{j}"

            writer.writerow([label, str(a), str(b)])

    result = []

    for name, candidate in candidates.items():

        delta = [
            a-b for a,b in zip(candidate, ref110)
        ]

        pred = [
            delta[0] + sum(
                row[j] * delta[j+1]
                for j in range(p)
            )
            for row in X
        ]

        coefficient_error = max(abs(v) for v in delta)

        relative_error = coefficient_error / max(
            abs(v) for v in ref110
        )

        prediction_error = max(abs(v) for v in pred)

        objective_gap = (
            sum(v*v for v in pred) / n
            + lam * sum(v*v for v in delta[1:])
        )

        result.append([
            name,
            coefficient_error,
            relative_error,
            prediction_error,
            objective_gap
        ])

    with open(
        out / "current_forward_accuracy.csv",
        "w", newline=""
    ) as f:

        writer = csv.writer(f)

        writer.writerow([
            "method",
            "coefficient_error",
            "relative_coefficient_error",
            "prediction_error",
            "objective_gap"
        ])

        writer.writerows(result)

    print("Precision agreement:", agreement)

    for row in result:
        print(*row)

    print("PASS: High-precision reference completed.")

