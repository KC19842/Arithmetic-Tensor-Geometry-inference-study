"""Display the separate-field optima and the grouped coding control."""
from pathlib import Path
import sys
sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "separability"))
from figures import Chart, read, BLUE, AMBER, GREEN, GRAY, NAVY, PALE


def draw(folder):
    root = folder / "results"
    lines = read(root / "storage.csv")
    grouped = read(root / "groups.csv")
    chart = Chart("Fewer linear channels can require more storage",
                  "Exact recovery of sixteen four-bit values. Each vector is sent separately in 32-bit words.", 555)
    chart.rect(28, 105, 645, 377, PALE, 14)
    chart.text(51, 140, "Minimum error budget for each rank", 20, NAVY, 700)
    for i, (color, label) in enumerate(((BLUE, "Direct integer fields"), (AMBER, "Separate compact codes"))):
        x = 54+i*234
        chart.rect(x, 160, 14, 14, color, 2)
        chart.text(x+21, 173, label, 16, color, 700)
    origin, scale = 144, 3.6
    for value in (0, 32, 64, 96, 128):
        x = round(origin+scale*value, 2)
        chart.line(x, 193, x, 405, "#aebfc9" if value else NAVY)
        chart.text(x, 428, value, 15, GRAY, 400, "middle")
    for i, r in enumerate((16, 15, 14)):
        y = 225+73*i
        chart.text(51, y-2, str(r), 19, NAVY, 700)
        chart.text(51, y+17, "channels", 14, GRAY)
        for j, (kind, color) in enumerate((("interval", BLUE), ("image", AMBER))):
            n = int(next(t["upper"] for t in lines if t["scheme"] == kind and int(t["channels"]) == r))
            x = round(scale*n, 2)
            chart.rect(origin, y-21+24*j, x, 18, color, 2)
            chart.text(origin+x+8, y-6+24*j, str(n), 16, color, 700)
    chart.text(371, 458, "Payload in bits", 16, GRAY, 400, "middle")
    chart.rect(689, 105, 403, 377, PALE, 14)
    chart.text(712, 140, "Sharing a code across channels", 20, NAVY, 700)
    chart.text(712, 173, "14 channels, two six-link chains", 16, GRAY)
    for label in (64, 80, 96, 112):
        y = 392-3.7*(label-64)
        chart.text(746, y+5, label, 14, GRAY, 400, "end")
        chart.line(762, y, 1064, y)
    prev = None
    for t in grouped:
        if int(t["channels"]) != 14:
            continue
        k, bits = int(t["max_group"]), int(t["bits"])
        x, y = 779+53*(k-1), round(392-3.7*(bits-64), 2)
        if prev:
            chart.line(*prev, x, y, GREEN, 3)
        chart.dot(x, y, GREEN, 5)
        chart.text(x, y-13, bits, 15, GREEN, 700, "middle")
        chart.text(x, 428, k, 15, GRAY, 400, "middle")
        prev = (x, y)
    chart.text(900, 458, "Maximum channels per group", 16, GRAY, 400, "middle")
    chart.text(36, 521, "Joint coding recovers the 64-bit counting limit. Ordinary four-bit packing already reaches it.", 18, NAVY)
    chart.write(folder/"storage.svg")
