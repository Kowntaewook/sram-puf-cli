"""Compare calibration stability with matched exclusions or estimate a panel at the observed stop."""

import natural48 as previous
from robust48_design import CHANGES, COHORTS
from robust48_external import calculate
from robust48_report import read

VIEWS = tuple(v for v in previous.VIEWS if v != "attribution") + (
    "matched",
    "stability",
    "movements",
    "parameters",
)
COLUMNS = (
    "phase",
    "robust_bias_pp",
    "robust_rmse_pp",
    "vs_natural_wins",
    "vs_natural_losses",
    "vs_natural_same",
    "mean_abs_shift_pp",
    "mean_rms_shift_pp",
    "max_rms_shift_pp",
    "rms_shift_pp",
    "early_contribution_pp",
    "early_loss",
    "late_loss",
    "ordinary",
    "historical",
)


def main():
    parser = previous.parser(
        __doc__,
        views=VIEWS,
        cohorts=COHORTS,
        changes=CHANGES,
        baseline="natural",
        groups="Choose ordinary, stops, 24, 36, 48, loss48, other152, stop24 or a target such as 24_0.5.",
        schemes=("full", "refit", "double"),
    )
    parser.add_argument("--phase", choices=("history", "replay"))
    previous.execute(parser, reader=read, calculator=calculate, extra_columns=COLUMNS)


if __name__ == "__main__":
    main()
