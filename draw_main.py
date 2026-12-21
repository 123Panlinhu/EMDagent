"""Redraw the statistical panels of Figures 2–5 into redrawn/main/."""
import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")

from main_figures import plot_benchmark, plot_long_runs, plot_quantum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Directory for the PDF and PNG files")
    out = parser.parse_args().output
    root = Path(__file__).resolve().parent
    out = out or root / "redrawn" / "main"
    out.mkdir(parents=True, exist_ok=True)
    for module in (plot_benchmark, plot_long_runs, plot_quantum):
        with matplotlib.rc_context({"pdf.fonttype": 42, "font.family": "DejaVu Sans"}):
            module.render(root, out)
    print(f"Wrote Figures 2, 3, 4 and 5c–h to {out}")


if __name__ == "__main__":
    main()
