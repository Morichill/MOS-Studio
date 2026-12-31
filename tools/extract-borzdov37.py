"""Read the six maxima in the raster plot of ICMNE 2021 P1-30, Fig. 1b.
Input is an archived local PDF, never downloaded. Ordinates are retained in
printed axis units. The relative peak is independent of the current prefix.
"""
import csv
import hashlib
from pathlib import Path
from statistics import median
import sys
from pypdf import PdfReader

SOURCE = "https://icmne.ftian.ru/wp-content/uploads/book_of_abstracts_2021.pdf#page=115"
DIGEST = "07863f93a3ad7d608f8d4754ea656053ce62f20e263a947d8d16c3ce80d2fda2"


def extract(source):
    if hashlib.sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unexpected ICMNE file")
    page = PdfReader(source).pages[114]
    img = page.images[1].image.convert("L")
    assert img.size == (696, 514)
    # Pixel centres for 250 and 550 on the vertical axis are 403 and 41.5.
    def ordinate(y):
        return 250 + (403 - y) * 300 / 361.5

    def trace(xmin, xmax, ymin, ymax):
        for x in range(xmin, xmax + 1):
            ys = [y for y in range(ymin, ymax + 1) if img.getpixel((x, y)) < 128]
            if ys:
                yield x, median(ys)

    rows, decay = [], []
    # Gated windows isolate each line from ticks and from its neighbour.
    for drain, base, green, red in [
        (.50, (410, 425), (328, 353), (365, 382)),
        (.75, (262, 278), (176, 202), (214, 233)),
        (1.0, (114, 129), (25, 52), (64, 82)),
    ]:
        first = median(y for x, y in trace(92, 100, *base))
        for wavelength, window in [(532, green), (650, red)]:
            candidates = list(trace(117, 124, *window))
            peak = min(y for x, y in candidates)
            x = median(x for x, y in candidates if y <= peak + 1)
            dark, maximum = ordinate(first), ordinate(peak)
            rows.append([wavelength, drain, first, x, peak, round((x-89)*40/590, 4),
                         round(dark, 3), round(maximum, 3), round((maximum-dark)/dark, 6)])
            if wavelength == 532:
                # The upper trace is continuous. Take the median of the
                # first dark pixels over 7 columns, then correct for half
                # the line width. Stop before the arrows and line overlap.
                for t in range(3, 13):
                    col = round(89 + t*590/40)
                    ys = [min(y for y in range(green[0], base[1]+1)
                              if img.getpixel((u, y)) < 128) for u in range(col-3, col+4)]
                    center = median(ys) + 0.5
                    decay.append([wavelength, drain, t, col, center, min(ys), max(ys),
                                  round((ordinate(center)-dark)/dark, 6),
                                  round((first-center)/(first-peak), 6)])
    return rows, decay


if __name__ == "__main__":
    data, decay = extract(Path(sys.argv[1]))
    target = Path(__file__).resolve().parents[1] / "data" / "icmne37.csv"
    with target.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow("lambda_nm drain_V dark_y peak_x peak_y peak_ps dark_axis peak_axis fractional".split())
        writer.writerows(data)
    with target.with_name("icmne-decay37.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow("lambda_nm drain_V t_ps x y ymin ymax fractional ratio".split())
        writer.writerows(decay)
