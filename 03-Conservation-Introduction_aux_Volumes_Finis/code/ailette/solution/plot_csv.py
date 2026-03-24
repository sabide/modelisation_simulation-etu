#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def load_xy(csv_path: Path, x_col: str, y_col: str):
    with csv_path.open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError("CSV file has no header row.")
        if x_col not in reader.fieldnames or y_col not in reader.fieldnames:
            raise ValueError(
                f"Missing columns. Found {reader.fieldnames}, need '{x_col}' and '{y_col}'."
            )
        xs = []
        ys = []
        for row in reader:
            xs.append(float(row[x_col]))
            ys.append(float(row[y_col]))
    return xs, ys


def main():
    parser = argparse.ArgumentParser(description="Plot x/y columns from a CSV file.")
    parser.add_argument("csv", type=Path, help="CSV file to plot")
    parser.add_argument("--x", default="x", help="X column name (default: x)")
    parser.add_argument("--y", default="T", help="Y column name (default: T)")
    parser.add_argument("--out", type=Path, help="Output image path (e.g. plot.png)")
    parser.add_argument("--show", action="store_true", help="Show the plot window")
    args = parser.parse_args()

    xs, ys = load_xy(args.csv, args.x, args.y)

    fig, ax = plt.subplots()
    ax.plot(xs, ys, marker="o", markersize=3, linewidth=1)
    ax.set_xlabel(args.x)
    ax.set_ylabel(args.y)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()

    if args.out:
        fig.savefig(args.out, dpi=150)
    if args.show or not args.out:
        plt.show()


if __name__ == "__main__":
    main()
