#!/usr/bin/env python3
"""Plot the CSV files written by the C++ programs.

Run from the project root after running ./rocketsim and ./montecarlo in build/:
    python3 scripts/plot_results.py            # reads build/*.csv, writes docs/*.png
    python3 scripts/plot_results.py DATA_DIR OUT_DIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # draw to files, no window needed
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def plot_flight(data_dir, out_dir):
    d = load(data_dir / "flight.csv")
    speed = np.sqrt(d["vx"] ** 2 + d["vy"] ** 2 + d["vz"] ** 2)

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    ax[0, 0].plot(d["t"], d["z"])
    ax[0, 0].set(title="Altitude", xlabel="time (s)", ylabel="altitude (m)")

    ax[0, 1].plot(d["t"], speed)
    ax[0, 1].set(title="Speed", xlabel="time (s)", ylabel="speed (m/s)")
    ax2 = ax[0, 1].twinx()
    ax2.plot(d["t"], d["thrust"], color="tab:red", alpha=0.5)
    ax2.set_ylabel("thrust (N)", color="tab:red")

    ax[1, 0].plot(d["x"], d["z"])
    ax[1, 0].set(title="Trajectory (side view)", xlabel="downrange x (m)", ylabel="altitude (m)")
    ax[1, 0].set_aspect("equal", adjustable="datalim")

    fast = speed > 30
    ax[1, 1].plot(d["t"][fast], d["alpha_deg"][fast])
    ax[1, 1].set(title="Angle of attack (speed above 30 m/s)", xlabel="time (s)", ylabel="degrees")

    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_dir / "flight.png", dpi=130)
    plt.close(fig)


def plot_navigation(data_dir, out_dir):
    d = load(data_dir / "estimate.csv")
    err_z = d["est_z"] - d["true_z"]

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    ax[0, 0].plot(d["t"], d["true_z"], label="true")
    ax[0, 0].plot(d["t"], d["est_z"], "--", label="Kalman filter")
    ax[0, 0].set(title="Altitude", xlabel="time (s)", ylabel="m")
    ax[0, 0].legend()

    ax[0, 1].plot(d["t"], err_z, label="altitude error")
    ax[0, 1].fill_between(d["t"], -3 * d["sigma_z"], 3 * d["sigma_z"], alpha=0.25, label="filter's own 3-sigma")
    ax[0, 1].set(title="Altitude error vs the filter's uncertainty", xlabel="time (s)", ylabel="m")
    ax[0, 1].legend()

    ax[1, 0].plot(d["t"], d["true_vz"], label="true")
    ax[1, 0].plot(d["t"], d["est_vz"], "--", label="Kalman filter")
    ax[1, 0].set(title="Vertical velocity", xlabel="time (s)", ylabel="m/s")
    ax[1, 0].legend()

    for k in ("x", "y", "z"):
        ax[1, 1].plot(d["t"], d["bias_" + k], label="bias " + k)
    ax[1, 1].set(title="Estimated accelerometer bias (body frame)", xlabel="time (s)", ylabel="m/s^2")
    ax[1, 1].legend()

    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_dir / "navigation.png", dpi=130)
    plt.close(fig)


def plot_monte_carlo(data_dir, out_dir):
    d = load(data_dir / "monte_carlo.csv")
    n = len(d["apogee"])

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    ax[0, 0].hist(d["apogee"], bins=20)
    ax[0, 0].axvline(d["apogee"].mean(), color="k", linestyle="--")
    ax[0, 0].set(title="Apogee (%d flights)" % n, xlabel="m", ylabel="flights")

    sc = ax[0, 1].scatter(d["apogee_x"], d["apogee_y"], c=d["apogee"], s=14)
    ax[0, 1].plot(0, 0, "k^", label="pad")
    ax[0, 1].set(title="Where the rocket is at apogee (top view)", xlabel="east (m)", ylabel="north (m)")
    ax[0, 1].set_aspect("equal", adjustable="datalim")
    fig.colorbar(sc, ax=ax[0, 1], label="apogee (m)")
    ax[0, 1].legend()

    ax[1, 0].scatter(d["thrust_scale"], d["apogee"], s=14)
    ax[1, 0].set(title="Apogee vs motor thrust", xlabel="thrust scale (1.0 = nominal)", ylabel="apogee (m)")

    ax[1, 1].hist(d["nav_rms_pos"], bins=20)
    ax[1, 1].set(title="Kalman filter position error per flight", xlabel="rms error (m)", ylabel="flights")

    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_dir / "monte_carlo.png", dpi=130)
    plt.close(fig)


def main():
    data_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("build")
    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("docs")
    out_dir.mkdir(parents=True, exist_ok=True)

    plot_flight(data_dir, out_dir)
    plot_navigation(data_dir, out_dir)
    plot_monte_carlo(data_dir, out_dir)
    print("wrote flight.png, navigation.png, monte_carlo.png to", out_dir)


if __name__ == "__main__":
    main()
