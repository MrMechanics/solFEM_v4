"""Log ADXL345 x2 + AS5048A at a fixed dt to a pandas-friendly CSV.

Example (Jupyter):

    import pandas as pd
    df = pd.read_csv("log-files/sensors_YYYYMMDD_HHMMSS.csv", comment="#")
    df.head()
"""

from __future__ import annotations

import argparse
import re
import time
from datetime import datetime
from pathlib import Path

import serial
import serial.tools.list_ports


BAUD = 2000000
DEFAULT_PORT = "COM6"
DEFAULT_DT_US = 666
LOG_DIR = Path(__file__).resolve().parent / "log-files"
COLUMNS = "t_s,ax1_g,ay1_g,az1_g,ax2_g,ay2_g,az2_g,angle_deg"

STREAM_RE = re.compile(r"# stream hz=(\d+) dt_us=(\d+)")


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


def parse_sample(line: str) -> tuple[int, int, int, int, int, int, int, int] | None:
    line = line.strip()
    if not line.startswith("S,"):
        return None
    parts = line[2:].split(",")
    if len(parts) != 8:
        return None
    try:
        t_us, ax1, ay1, az1, ax2, ay2, az2, ang = (int(p) for p in parts)
    except ValueError:
        return None
    return t_us, ax1, ay1, az1, ax2, ay2, az2, ang


def write_header(fh, port: str, baud: int, dt_us: int | None, extra: list[str]) -> None:
    fh.write(f"# Nucleo-G431RB  port={port} baud={baud}\n")
    if dt_us:
        fh.write(f"# dt_s={dt_us / 1e6:.9f}  dt_us={dt_us}  rate_hz={1e6 / dt_us:.4f}\n")
    else:
        fh.write("# dt taken from sample timestamps\n")
    fh.write("# units: t_s in seconds from first sample, accelerations in g, angle in [0, 360) deg\n")
    fh.write("# pandas: pd.read_csv(path, comment='#')\n")
    for line in extra:
        fh.write(f"# {line}\n")
    fh.write(COLUMNS + "\n")
    fh.flush()


def format_row(t0_us: int, sample: tuple[int, ...]) -> str:
    t_us, ax1, ay1, az1, ax2, ay2, az2, ang = sample
    t_s = (t_us - t0_us) / 1e6
    return (
        f"{t_s:.6f},"
        f"{ax1 / 1000.0:.3f},{ay1 / 1000.0:.3f},{az1 / 1000.0:.3f},"
        f"{ax2 / 1000.0:.3f},{ay2 / 1000.0:.3f},{az2 / 1000.0:.3f},"
        f"{(ang / 100.0) % 360.0:.2f}\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Log STM32 ADXL345 x2 + AS5048A to a Jupyter-friendly CSV."
    )
    parser.add_argument("-p", "--port", default=None, help="COM port (default: auto-detect ST-Link)")
    parser.add_argument("-b", "--baud", type=int, default=BAUD)
    parser.add_argument(
        "-s",
        "--seconds",
        type=float,
        default=10.0,
        help="Capture duration in seconds (0 = until Ctrl+C)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output CSV path (default: log-files/sensors_<timestamp>.csv)",
    )
    args = parser.parse_args()

    port = args.port or find_stlink_port() or DEFAULT_PORT
    LOG_DIR.mkdir(exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    out_path = Path(args.output) if args.output else LOG_DIR / f"sensors_{stamp}.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"Opening {port} at {args.baud} baud", flush=True)
    print(f"Writing {out_path}", flush=True)
    if args.seconds > 0:
        print(f"Capturing {args.seconds:.1f} s  (Ctrl+C to stop early)", flush=True)
    else:
        print("Capturing until Ctrl+C", flush=True)

    meta: list[str] = []
    dt_us: int | None = None
    header_written = False
    t0_us: int | None = None
    n = 0
    gaps = 0
    last_t_us: int | None = None
    t_rec_start: float | None = None

    ser = serial.Serial(port=port, baudrate=args.baud, timeout=0.2)
    try:
        time.sleep(0.05)
        ser.reset_input_buffer()

        with out_path.open("w", encoding="utf-8", newline="\n") as fh:
            try:
                while True:
                    if header_written and args.seconds > 0 and t_rec_start is not None:
                        if (time.perf_counter() - t_rec_start) >= args.seconds:
                            break

                    raw = ser.readline()
                    if not raw:
                        continue
                    line = raw.decode("ascii", errors="ignore").strip()
                    if not line:
                        continue

                    if line.startswith("#"):
                        meta.append(line[2:] if line.startswith("# ") else line[1:])
                        stream = STREAM_RE.match(line)
                        if stream:
                            dt_us = int(stream.group(2))
                            print(
                                f"Firmware dt={dt_us} us  ({1e6 / dt_us:.2f} Hz)",
                                flush=True,
                            )
                        continue

                    sample = parse_sample(line)
                    if sample is None:
                        continue

                    if not header_written:
                        write_header(fh, port, args.baud, dt_us or DEFAULT_DT_US, meta)
                        header_written = True
                        t_rec_start = time.perf_counter()
                        t0_us = sample[0]
                        print("Logging samples", flush=True)

                    assert t0_us is not None
                    if last_t_us is not None:
                        step = sample[0] - last_t_us
                        if dt_us is None:
                            dt_us = step
                        elif step != dt_us:
                            gaps += 1
                    last_t_us = sample[0]
                    fh.write(format_row(t0_us, sample))
                    n += 1
                    if n == 1 or n % 1500 == 0:
                        fh.flush()
            except KeyboardInterrupt:
                print("\nStopped by Ctrl+C", flush=True)
    finally:
        ser.close()

    duration = (last_t_us - t0_us) / 1e6 if t0_us is not None and last_t_us is not None else 0.0
    hz = ((n - 1) / duration) if duration > 0 and n > 1 else 0.0
    print(f"Samples: {n}  duration: {duration:.4f} s  rate: {hz:.2f} Hz  dt gaps: {gaps}", flush=True)
    print("Jupyter:", flush=True)
    print("    import pandas as pd", flush=True)
    print(f'    df = pd.read_csv(r"{out_path}", comment="#")', flush=True)
    return 0 if n > 2 else 1


if __name__ == "__main__":
    raise SystemExit(main())
