"""Compare bounded corrections, widths and stability on common allocations."""

import natural48 as previous
from range48_design import CHANGES, COHORTS
from range48_external import calculate
from range48_report import read

VIEWS = tuple(v for v in previous.VIEWS if v != "attribution") + ("matched", "gap", "stability", "movements")
COLUMNS = (
    "phase",
    "robust_bias_pp",
    "robust_rmse_pp",
    "range_bias_pp",
    "range_rmse_pp",
    "vs_robust_wins",
    "vs_robust_losses",
    "vs_robust_same",
    "mean_abs_shift_pp",
    "mean_rms_shift_pp",
    "max_rms_shift_pp",
    "rms_shift_pp",
    "early_mse",
    "late_mse",
    "late_loss",
    "shape_loss",
    "damped_loss",
)


def main():
    parser = previous.parser(
        __doc__,
        views=VIEWS,
        cohorts=COHORTS,
        changes=CHANGES,
        baseline="robust",
        groups="Choose ordinary, stops, 24, 36, 48, loss56, other144, loss48 or a target such as 24_0.5.",
        schemes=("full", "refit", "double"),
    )
    parser.add_argument("--phase", choices=("history", "replay"))
    previous.execute(parser, reader=read, calculator=calculate, extra_columns=COLUMNS)


if __name__ == "__main__":
    main()
