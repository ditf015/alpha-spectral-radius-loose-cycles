"""Run all checks from the root of the reproducibility package."""

from endpoints import check_endpoints
from hypertrees import differences, examples, strict_differences


def main() -> None:
    values = check_endpoints()
    print("t = 1/2    (S_v: sum, S_e: Phi, G: Psi)")
    for name, value in values.items():
        print(f"  {name} = {value}")

    print("\n0 < t < 1/2")
    checked = negative = 0
    for name, tree in examples().items():
        residuals = differences(tree)
        strict = strict_differences(residuals)
        print(
            f"  {name}: {len(residuals)} differences, {len(strict)} strictly negative"
        )
        for location, value in strict.items():
            print(f"    {location}: {value}")
        checked += len(residuals)
        negative += len(strict)

    if (len(values), checked, negative) != (15, 48, 9):
        raise ValueError(
            "incomplete case list or unexpected number of strict inequalities"
        )
    print(
        f"\nVerified {len(values)} endpoint cases and {checked} differences "
        f"({negative} negative, {checked - negative} zero)."
    )


if __name__ == "__main__":
    main()
