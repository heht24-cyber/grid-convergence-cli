"""Estimate spatial discretization error from a three-grid refinement study."""

import argparse
import csv
import json
import math
import sys
from decimal import Decimal, localcontext
from pathlib import Path

SAFETY_FACTOR = 1.25
RATIO_TOLERANCE = 1e-3


def read_grids(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, strict=True)
        if rows.fieldnames != ["spacing", "value"]:
            raise ValueError("expected the CSV header spacing,value")
        grids = []
        for row in rows:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"line {rows.line_num}: expected two columns")
            try:
                grids.append((float(row["spacing"]), float(row["value"])))
            except ValueError as exc:
                raise ValueError(f"line {rows.line_num}: expected two numbers") from exc
    return grids


def log_ratio(numerator, denominator):
    if isinstance(numerator, Decimal):
        return (numerator / denominator).ln()
    relative = (numerator - denominator) / denominator
    if -0.5 <= relative <= 1:
        return math.log1p(relative)
    return math.log(numerator) - math.log(denominator)


def log_exprel(x):
    """Evaluate log(expm1(x) / x), including its limit at zero."""
    if abs(x) < 1e-4:
        return x / 2 + x * x / 24
    if x > 50:
        return x - math.log(x)
    return math.log(math.expm1(x) / x)


def unequal_grid_order(fine_step, coarse_step, log_growth):
    # The increment ratio tends to coarse_step/fine_step as p approaches zero.
    target = float(log_growth - log_ratio(coarse_step, fine_step))
    if target <= 0:
        return None
    fine_step, coarse_step = float(fine_step), float(coarse_step)

    # The normalized log increment ratio is increasing in p. Its
    # coarse-grid term alone is at least p*coarse_step/2.
    lower, upper = 0.0, 2 * target / coarse_step
    for _ in range(64):
        middle = (lower + upper) / 2
        predicted = log_exprel(middle * coarse_step) - log_exprel(-middle * fine_step)
        if predicted < target:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def analyze(grids):
    """Return Richardson and GCI estimates for nearly uniform refinement ratios."""
    if len(grids) != 3:
        raise ValueError("exactly three grid results are required")
    if any(not (math.isfinite(h) and h > 0 and math.isfinite(q)) for h, q in grids):
        raise ValueError("spacings must be positive and all inputs must be finite")

    (h_f, q_f), (h_m, q_m), (h_c, q_c) = sorted(grids)
    if not h_f < h_m < h_c:
        raise ValueError("grid spacings must be distinct")
    r_f, r_c = h_m / h_f, h_c / h_m
    if min(r_f, r_c) <= 1 or not math.isfinite(max(r_f, r_c)):
        raise ValueError("refinement ratios must be finite and greater than 1")
    if not math.isclose(r_f, r_c, rel_tol=RATIO_TOLERANCE):
        raise ValueError(f"refinement ratios {r_f:.8g} and {r_c:.8g} differ by more than 0.1%")

    delta_f, delta_c = q_m - q_f, q_c - q_m
    if not all(map(math.isfinite, (delta_f, delta_c))):
        raise ValueError("differences overflowed; rescale the quantity before analysis")

    result = {
        "status": "converging",
        "fine_value": q_f,
        "fine_refinement_ratio": r_f,
        "coarse_refinement_ratio": r_c,
        "observed_order": None,
        "extrapolated_value": None,
        "fine_gci_absolute": None,
        "fine_gci_percent": None,
    }
    if delta_f == 0 or delta_c == 0:
        result["status"] = "repeated-values"
    elif (delta_f > 0) != (delta_c > 0):
        result["status"] = "oscillatory"

    if result["status"] != "converging":
        return result

    # For nearly identical spacings, float division can make distinct ratios
    # equal. Keep guard digits through the cancellation in unequal_grid_order.
    with localcontext() as ctx:
        ctx.prec = 60
        fine_step = log_ratio(Decimal(h_m), Decimal(h_f))
        coarse_step = log_ratio(Decimal(h_c), Decimal(h_m))
        growth = log_ratio(Decimal(abs(delta_c)), Decimal(abs(delta_f)))
        if fine_step == coarse_step:
            if growth <= 0:
                result["status"] = "differences-not-shrinking"
                return result
            order = float(growth / fine_step)
        else:
            order = unequal_grid_order(fine_step, coarse_step, growth)
            if order is None:
                result["status"] = "no-positive-order"
                return result
    if fine_step == coarse_step:
        # For equal ratios, r**p - 1 is the difference of the two
        # magnitudes divided by the fine-grid difference.
        correction = (abs(delta_f) / (abs(delta_c) - abs(delta_f))) * delta_f
    else:
        exponent = order * float(fine_step)
        if exponent > 700:
            correction = math.copysign(math.exp(math.log(abs(delta_f)) - exponent), delta_f)
        else:
            correction = delta_f / math.expm1(exponent)
    extrapolated = q_f - correction
    gci = SAFETY_FACTOR * abs(correction)
    gci_percent = (gci / abs(q_f)) * 100 if q_f != 0 else None
    if not all(math.isfinite(v) for v in (order, extrapolated, gci)):
        raise ValueError("estimates overflowed; inspect the grid differences or rescale the quantity")
    if gci_percent is not None and not math.isfinite(gci_percent):
        gci_percent = None
    result.update(
        observed_order=order,
        extrapolated_value=extrapolated,
        fine_gci_absolute=gci,
        fine_gci_percent=gci_percent,
    )
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="three rows with spacing,value columns")
    parser.add_argument("--json", action="store_true", help="emit machine-readable results")
    args = parser.parse_args(argv)
    try:
        result = analyze(read_grids(args.csv))
    except (OSError, csv.Error, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        for key, value in result.items():
            display = "n/a" if value is None else f"{value:.8g}" if isinstance(value, float) else value
            print(f"{key:>26}  {display}")
    return 0 if result["status"] == "converging" else 1


if __name__ == "__main__":
    sys.exit(main())
