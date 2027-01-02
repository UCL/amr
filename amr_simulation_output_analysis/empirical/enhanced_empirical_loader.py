"""Compatibility entry points for the former integrated overlay loader.

Source-shaped exports include generated rows. Aggregating them by source
would discard row provenance and could invent confidence intervals. All
public loaders therefore use the same observation policy.
"""

from pathlib import Path

if __name__ == "__main__":
    print("No file-based observations are registered for AMR.")
    raise SystemExit(0)

from .data_loader import load_empirical_calibration_data


class IntegratedEmpiricalLoader:
    """Keep historical callers on the approved overlay sources."""

    def __init__(self, data_dir: str = "data"):
        # Retain the constructor API. Passing a directory cannot authorize
        # its contents as observational evidence.
        self.data_dir = Path(data_dir)

    def load_integrated_empirical_data(self) -> dict[str, None]:
        return load_empirical_calibration_data()


def load_integrated_empirical_data() -> dict[str, None]:
    return load_empirical_calibration_data()
