"""Live-plot the Nucleo-G431RB stream without trying to draw every sample.

The MCU keeps sending at ~1500 Hz. This script drains that serial stream in a
background thread, but only keeps a downsampled rolling window for the figure
and redraws at a modest frame rate.
"""

from __future__ import annotations

import argparse
import threading
from collections import deque

import matplotlib.pyplot as plt
import numpy as np
import serial
import serial.tools.list_ports
from matplotlib.animation import FuncAnimation


BAUD = 2000000
DEFAULT_PORT = "COM6"
DEFAULT_WINDOW_S = 5.0
DEFAULT_PLOT_HZ = 50.0
DEFAULT_FPS = 10.0


def find_stlink_port() -> str | None:
    matches: list[str] = []
    for port in serial.tools.list_ports.comports():
        blob = " ".join(
            part
            for part in (port.device, port.description, port.manufacturer, port.hwid)
            if part
        ).lower()
        if any(token in blob for token in ("stlink", "st-link", "stmicro", "nucleo")):
            matches.append(port.device)
            if any(token in blob for token in ("g431", "g4")):
                return port.device
    if DEFAULT_PORT in matches:
        return DEFAULT_PORT
    return matches[0] if matches else None


def wrap_deg(angle: float) -> float:
    return angle % 360.0


def parse_sample(line: str) -> tuple[float, float, float, float, float, float, float, float] | None:
    line = line.strip()
    if not line or line.startswith("#"):
        return None
    if line.startswith("S,"):
        line = line[2:]
    parts = line.split(",")
    if len(parts) != 8:
        return None
    try:
        t_us = float(parts[0])
        ax1, ay1, az1, ax2, ay2, az2 = (float(p) / 1000.0 for p in parts[1:7])
        angle = float(parts[7]) / 100.0
    except ValueError:
        return None
    return t_us / 1e6, ax1, ay1, az1, ax2, ay2, az2, wrap_deg(angle)


class SensorStream:
    def __init__(self, port: str, baud: int, window_s: float, plot_hz: float) -> None:
        self.window_s = window_s
        self.min_dt = 1.0 / plot_hz
        self.maxlen = max(2, int(window_s * plot_hz) + 20)
        self.lock = threading.Lock()
        self.t: deque[float] = deque(maxlen=self.maxlen)
        self.ax1: deque[float] = deque(maxlen=self.maxlen)
        self.ay1: deque[float] = deque(maxlen=self.maxlen)
        self.az1: deque[float] = deque(maxlen=self.maxlen)
        self.ax2: deque[float] = deque(maxlen=self.maxlen)
        self.ay2: deque[float] = deque(maxlen=self.maxlen)
        self.az2: deque[float] = deque(maxlen=self.maxlen)
        self.ang: deque[float] = deque(maxlen=self.maxlen)
        self._last_keep_t = -1e9
        self.stop = threading.Event()
        self.ser = serial.Serial(port=port, baudrate=baud, timeout=0.05)
        self.thread = threading.Thread(target=self._reader, daemon=True)

    def start(self) -> None:
        self.thread.start()

    def close(self) -> None:
        self.stop.set()
        self.thread.join(timeout=1.0)
        if self.ser.is_open:
            self.ser.close()

    def snapshot(self) -> tuple[np.ndarray, ...]:
        with self.lock:
            return (
                np.array(self.t, dtype=float),
                np.array(self.ax1, dtype=float),
                np.array(self.ay1, dtype=float),
                np.array(self.az1, dtype=float),
                np.array(self.ax2, dtype=float),
                np.array(self.ay2, dtype=float),
                np.array(self.az2, dtype=float),
                np.array(self.ang, dtype=float),
            )

    def _keep(self, sample: tuple[float, ...]) -> None:
        t, ax1, ay1, az1, ax2, ay2, az2, ang = sample
        if t - self._last_keep_t < self.min_dt:
            return
        self._last_keep_t = t
        with self.lock:
            self.t.append(t)
            self.ax1.append(ax1)
            self.ay1.append(ay1)
            self.az1.append(az1)
            self.ax2.append(ax2)
            self.ay2.append(ay2)
            self.az2.append(az2)
            self.ang.append(ang)

    def _reader(self) -> None:
        leftover = ""
        while not self.stop.is_set():
            try:
                waiting = self.ser.in_waiting
                raw = self.ser.read(waiting if waiting else 1)
            except serial.SerialException:
                break
            if not raw:
                continue
            leftover += raw.decode("ascii", errors="ignore")
            if "\n" not in leftover:
                continue
            lines = leftover.split("\n")
            leftover = lines[-1]
            for line in lines[:-1]:
                sample = parse_sample(line)
                if sample is not None:
                    self._keep(sample)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Live-plot STM32 sensors at a stable display rate (MCU stays at full stream rate)."
    )
    parser.add_argument("-p", "--port", default=None, help="COM port (default: auto-detect ST-Link)")
    parser.add_argument("-b", "--baud", type=int, default=BAUD)
    parser.add_argument(
        "-w",
        "--window",
        type=float,
        default=DEFAULT_WINDOW_S,
        help="Visible time window in seconds (default: 5)",
    )
    parser.add_argument(
        "--plot-hz",
        type=float,
        default=DEFAULT_PLOT_HZ,
        help="Points per second kept for drawing (default: 50)",
    )
    parser.add_argument(
        "--fps",
        type=float,
        default=DEFAULT_FPS,
        help="Figure redraws per second (default: 10)",
    )
    args = parser.parse_args()

    port = args.port or find_stlink_port() or DEFAULT_PORT
    interval_ms = max(50, int(round(1000.0 / args.fps)))
    print(
        f"Opening {port} at {args.baud} baud. "
        f"Window={args.window:.1f}s, plot={args.plot_hz:.0f} Hz, redraw={1000 / interval_ms:.0f} fps. "
        "MCU stream is unchanged. Close the plot window to stop."
    )

    stream = SensorStream(port, args.baud, args.window, args.plot_hz)
    stream.start()

    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(10, 7))
    fig.suptitle(f"Nucleo-G431RB  (display {args.plot_hz:.0f} Hz, last {args.window:.0f} s)")
    ax_a1, ax_a2, ax_ang = axes

    (l1x,) = ax_a1.plot([], [], lw=1.2, label="x")
    (l1y,) = ax_a1.plot([], [], lw=1.2, label="y")
    (l1z,) = ax_a1.plot([], [], lw=1.2, label="z")
    ax_a1.set_ylabel("ADXL1 (g)")
    ax_a1.set_ylim(-2.0, 2.0)
    ax_a1.grid(True, alpha=0.3)
    ax_a1.legend(loc="upper right")

    (l2x,) = ax_a2.plot([], [], lw=1.2, label="x")
    (l2y,) = ax_a2.plot([], [], lw=1.2, label="y")
    (l2z,) = ax_a2.plot([], [], lw=1.2, label="z")
    ax_a2.set_ylabel("ADXL2 (g)")
    ax_a2.set_ylim(-2.0, 2.0)
    ax_a2.grid(True, alpha=0.3)
    ax_a2.legend(loc="upper right")

    (lang,) = ax_ang.plot([], [], lw=1.2, color="C3", label="angle")
    ax_ang.set_ylabel("AS5048A (deg)")
    ax_ang.set_ylim(0.0, 360.0)
    ax_ang.set_yticks([0, 90, 180, 270, 360])
    ax_ang.set_xlabel("time (s)")
    ax_ang.grid(True, alpha=0.3)
    ax_ang.legend(loc="upper right")

    def update(_frame: int):
        t, ax1, ay1, az1, ax2, ay2, az2, ang = stream.snapshot()
        if t.size < 2:
            return l1x, l1y, l1z, l2x, l2y, l2z, lang

        l1x.set_data(t, ax1)
        l1y.set_data(t, ay1)
        l1z.set_data(t, az1)
        l2x.set_data(t, ax2)
        l2y.set_data(t, ay2)
        l2z.set_data(t, az2)
        lang.set_data(t, ang)

        t0 = t[-1] - args.window
        ax_a1.set_xlim(max(t0, t[0]), t[-1] if t[-1] > t0 else t0 + 0.1)

        pad = 0.2
        ax_a1.set_ylim(float(np.min((ax1, ay1, az1)) - pad), float(np.max((ax1, ay1, az1)) + pad))
        ax_a2.set_ylim(float(np.min((ax2, ay2, az2)) - pad), float(np.max((ax2, ay2, az2)) + pad))
        ax_ang.set_ylim(0.0, 360.0)
        return l1x, l1y, l1z, l2x, l2y, l2z, lang

    _ani = FuncAnimation(fig, update, interval=interval_ms, blit=False, cache_frame_data=False)
    fig.tight_layout()
    try:
        plt.show()
    finally:
        stream.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
