"""Re-read numerical points in Figs. 1, 2, 5–7 of the OSTI Teng manuscript.

Requires the original local PDF and pypdf. No network, screenshots or OCR.
The source is identified by its hash so a revised plot cannot silently be
interpreted with old axes. Outputs are estimates from plotted coordinates.
"""
import csv
import hashlib
from pathlib import Path
import sys
from pypdf import PdfReader
from pypdf.generic import ContentStream

SOURCE = "https://www.osti.gov/servlets/purl/2002140"
DIGEST = "e51221e5e0559394dd9124d5f4faf8562bff942701b206684d29b1e2bfec247f"
ROOT = Path(__file__).resolve().parents[1] / "data"


def paths(reader, fig):
    page = reader.pages[1 if fig <= 2 else 3]
    obj = page["/Resources"]["/XObject"]["/Im" + str(fig)]
    plot = obj["/Resources"]["/XObject"]["/Im1"]
    path, color = [], None
    for args, op in ContentStream(plot, reader).operations:
        if op == b"RG":
            color = tuple(float(x) for x in args)
        if op in (b"m", b"l"):
            path.append(tuple(float(x) for x in args))
        if op in (b"S", b"s", b"f", b"f*", b"n"):
            if op == b"S":
                yield color, path
            path = []


def write(name, columns, rows):
    with (ROOT / (name + "37.csv")).open("w", newline="", encoding="utf-8") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def waveforms(reader, fig):
    source = list(paths(reader, fig))
    unit, column, x0, dx, i0, interval = (
        ("mA", "current", 215, 198, 20, 1) if fig == 1
        else ("pC", "charge", 179, 63, 16, 2)
    )
    y0, y1 = [source[i][1][0][1] for i in [i0, i0 + 1]]
    curves = {}
    for color, points in source:
        if len(points) < 100:
            continue
        vg = int(color[0] > 0.5)
        # Discard two edge clipping aids with fractional sampling times.
        curves[vg] = {round((x - x0) * 1000 / dx): round((y0 - y) * interval / (y0 - y1), 6)
                      for x, y in points[1:-1]}
    times = list(range(-500, 3001, 10) if fig == 1 else range(-1000, 10001, 10))
    if any(list(curves[v]) != times for v in (0, 1)):
        raise ValueError("Unexpected time axis")
    write("teng-" + column, ["time_ps", "vg0_" + unit, "vg1_" + unit],
          [(t, curves[0][t], curves[1][t]) for t in times])


def biases(reader):
    values = {}
    for fig, i0, interval, x0, width in [(5, 20, 2, 116, 692), (6, 16, 100, 133, 675),
                                         (7, 16, 200, 133, 674)]:
        source = list(paths(reader, fig))
        y0, y1 = [source[i][1][0][1] for i in [i0, i0 + 1]]
        for color, points in source:
            if len(points) < 5:
                continue
            vg = {0: 0, 851: 0.4, 929: 0.6, 494: 1}[round(color[0] * 1000)]
            for x, y in points:
                vd = round((x - x0) / width, 3)
                values.setdefault((vg, vd), {})[fig] = round((y0 - y) * interval / (y0 - y1), 4)
    if len(values) != 24 or sum(7 in v for v in values.values()) != 16:
        raise ValueError("Unexpected voltage grid")
    write("teng-bias", ["gate_V", "drain_V", "peak_mA", "fast_ps", "slow_ns"],
          [(*key, v[5], v[6], v.get(7)) for key, v in sorted(values.items())])


def main(file):
    if hashlib.sha256(file.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Expected PDF from " + SOURCE)
    reader = PdfReader(file)
    for fig in [1, 2]:
        waveforms(reader, fig)
    biases(reader)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
