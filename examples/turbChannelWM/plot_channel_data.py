#!/usr/bin/env python3
"""Plot the last block of NekAvgData_1D.csv in wall units against the DNS profiles in Re950_DNS.dat."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def last_block(fname):
    """Rows of the last '#time=' block of the csv written by the udf."""
    blocks, rows = [], None
    for line in open(fname):
        if line.startswith("#time="):
            rows = []
            blocks.append(rows)
        elif rows is not None and line.strip() and not line.startswith(("#", "Points")):
            rows.append([float(v) for v in line.split(",")])
    return np.array(blocks[-1])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--utau", type=float, required=True, help="friction velocity, e.g. the mean u_tau of the wall-model monitor")
    ap.add_argument("--nu", type=float, default=1.0 / 19000)
    ap.add_argument("--csv", default="NekAvgData_1D.csv")
    ap.add_argument("--dns", default="Re950_DNS.dat")
    ap.add_argument("--out", default="channel_profiles.png")
    args = ap.parse_args()

    d = last_block(args.csv)
    y, u, v, w = d[:, 1], d[:, 3], d[:, 4], d[:, 5]
    uu, vv, ww, uv = d[:, 7] - u * u, d[:, 8] - v * v, d[:, 9] - w * w, d[:, 10] - u * v

    # Fold the two halves of the channel onto the distance from the nearest wall
    yw = 1.0 - np.abs(y)
    sign = np.where(y < 0, 1.0, -1.0)
    order = np.argsort(yw)
    ut, nu = args.utau, args.nu
    yp = yw[order] * ut / nu

    dns = np.loadtxt(args.dns, delimiter=",")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    ax[0].semilogx(dns[:, 1], dns[:, 2], "k--", label="DNS")
    ax[0].semilogx(yp, u[order] / ut, "b.", label="WMLES")
    ax[0].set(xlabel="$y^+$", ylabel="$U^+$")
    for k, (col, q) in enumerate(((3, uu), (4, vv), (5, ww))):
        ax[1].plot(dns[:, 0], dns[:, col], "k--")
        ax[1].plot(yw[order], np.sqrt(np.maximum(q[order], 0)) / ut, ".", color="brg"[k])
    ax[1].set(xlabel=r"$y/\delta$", ylabel=r"$u'^+$ (b), $v'^+$ (r), $w'^+$ (g)", xlim=(0, 1))
    ax[2].plot(dns[:, 0], -dns[:, 10], "k--")
    ax[2].plot(yw[order], -(sign * uv)[order] / ut**2, "b.")
    ax[2].set(xlabel=r"$y/\delta$", ylabel=r"$-\overline{u'v'}^+$", xlim=(0, 1))
    ax[0].legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"Re_tau = {ut / nu:.1f}, centreline U+ = {u[np.argmin(np.abs(y))] / ut:.2f}; wrote {args.out}")


if __name__ == "__main__":
    main()
