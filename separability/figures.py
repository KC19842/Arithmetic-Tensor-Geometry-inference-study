"""Offline SVGs generated from checked CSV files, with no plotting dependency."""
import csv
from html import escape
from math import log2
from xml.etree.ElementTree import fromstring

NAVY = "#112b3c"
GRAY = "#466271"
MUTE = "#d6e2e8"
BLUE = "#1d5aa6"
AMBER = "#b24a18"
GREEN = "#006953"
PALE = "#f3f7f8"


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


class Chart:
    def __init__(self, title, subtitle, height=550):
        self.height = height
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 {height}" width="1120" height="{height}" role="img">',
            f'<title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
            '<style>text{font-family:Arial,Helvetica,sans-serif;font-variant-numeric:tabular-nums}</style>']
        self.rect(0, 0, 1120, height, "#ffffff", 16)
        self.text(36, 49, title, 29, NAVY, 700)
        self.text(36, 81, subtitle, 18, GRAY)

    def rect(self, x, y, w, h, color, radius=0, stroke="none"):
        self.parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{color}" stroke="{stroke}"/>')

    def text(self, x, y, label, size=16, fill=NAVY, weight=400, anchor="start"):
        self.parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{fill}">{escape(str(label))}</text>')

    def line(self, x, y, u, v, color=MUTE, thickness=1):
        self.parts.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{color}" stroke-width="{thickness}"/>')

    def dot(self, x, y, color, r=5):
        self.parts.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"/>')

    def write(self, path):
        value = "\n".join(self.parts+["</svg>"])+"\n"
        fromstring(value)
        path.write_text(value, encoding="utf8", newline="\n")


def comparison(data, path):
    t = Chart("When do arithmetic corrections change a decision?",
              "Two separate models. Lower is better in each. Neither axis represents time.", 542)
    rows = [r for r in read(data / "regimes.csv") if r["example"] == "binary"]
    k = next(r for r in read(data / "rank_bounds.csv") if r["contract"] == "all_digit_vectors_uncapped")
    t.rect(28, 105, 530, 365, PALE, 15)
    t.rect(574, 105, 518, 365, PALE, 15)
    t.text(48, 143, "Three sites, one binary label", 21, NAVY, 700)
    t.text(48, 171, "Minimum spectral price, two fractional bits", 16, GRAY)
    t.dot(56, 202, BLUE)
    t.text(70, 208, "P   (0, 2, 4)", 16, BLUE, 700)
    t.dot(232, 202, AMBER)
    t.text(246, 208, "Q   (0, 1, 5)", 16, AMBER, 700)
    t.text(596, 143, "16 four-bit input values", 21, NAVY, 700)
    t.text(596, 171, "Minimum linear channels before decoding", 16, GRAY)
    t.text(596, 206, "Five fractional bits, modulus 2²⁶", 16, GREEN, 700)
    for i, r in enumerate(rows):
        y = 245 + 50*i
        label = dict(exact="Exact", numerical="Numerical", modular="Modular", joint="Both")[r["mode"]]
        for x in (48, 596):
            t.text(x, y+6, label, 16, NAVY, 700 if i == 3 else 400)
        for j, (tag, color) in enumerate((("P", BLUE), ("Q", AMBER))):
            n = int(r["price_"+tag])
            dy = y-9+j*18
            t.rect(152, dy-6, 54*n, 12, color, 3)
            t.text(162+54*n, dy+6, n, 16, color, 700)
        t.text(536, y+6, r["price_winner"]+" wins", 16,
               BLUE if r["price_winner"] == "P" else AMBER, 700, "end")
        v = int(k["exact_min_rank"]) if i == 3 else int(k["d"])
        for j in range(16):
            t.rect(703+20*j, y-12, 15, 24, GREEN if j < v else "#ffffff", 2,
                   GREEN if j < v else "#a8bdc2")
        t.text(1068, y+6, v, 18, GREEN, 700, "end")
    t.text(48, 449, "Q wins only when both errors are allowed.", 16, NAVY, 700)
    t.text(596, 449, "ATG and a determinant bound agree.", 16, NAVY, 700)
    t.text(36, 512, "V6 keeps both corrections at zero. Its arithmetic and Euclidean scores coincide for every plan.", 18, NAVY)
    t.write(path)


def scaling(data, path):
    t = Chart("How the placement threshold changes with alphabet size",
              "One grid step at equal precision. Candidate P is balanced. Q spans one more unit with a closest gap of one.", 536)
    rows = read(data / "minimal_spans.csv")
    d = sorted(set(int(r["d"]) for r in rows))
    t.rect(28, 105, 640, 368, PALE, 14)
    t.rect(684, 105, 408, 368, PALE, 14)
    t.text(48, 142, "First integer span of P for a strict reversal", 20, NAVY, 700)
    for i, (tag, color, label) in enumerate((("price", BLUE, "Spectral price"), ("path", AMBER, "Path wire cost"))):
        t.rect(52+200*i, 160, 14, 14, color, 2)
        t.text(73+200*i, 173, label, 16, color, 700)
        for j, v in enumerate(d):
            n = min(int(r["w"]) for r in rows if int(r["d"]) == v and r[tag+"_winner"] == "Q")
            x = 97+118*j+i*36
            y = 407-1.86*n
            t.rect(x, round(y, 2), 30, round(407-y, 2), color, 3)
            t.text(x+15, round(y-8, 2), n, 16, color, 700, "middle")
            if i == 0:
                t.text(x+33, 430, v, 16, NAVY, 600, "middle")
    t.line(60,407,639,407)
    t.text(350, 456, "Alphabet size", 16, GRAY, 400, "middle")
    t.text(705, 142, "Finite-power proof check", 20, NAVY, 700)
    t.text(705, 174, "P = (0, 51, 102), 16 symbols", 16, GRAY)
    t.text(705, 199, "Gap to the limit, log₂ scale", 16, GRAY)
    points = [r for r in read(data / "power_limits.csv") if r["W"] == "102"]
    for v in (1, 4, 16, 64):
        y = 393 - 24*log2(v)
        t.line(748, y, 1057, y)
        t.text(738, y+5, v, 14, GRAY, 400, "end")
    prev = None
    for i, r in enumerate(points):
        x, y = 751+33*i, round(393-24*log2(float(r["gap"])), 3)
        assert 204 < y < 414
        if prev is not None:
            t.line(*prev, x, y, GREEN, 3)
        t.dot(x, y, GREEN, 4)
        prev = (x, y)
        if i % 3 == 0:
            t.text(x, 432, r["power"], 14, GRAY, 400, "middle")
    t.text(900, 456, "Tensor power", 16, GRAY, 400, "middle")
    t.text(36, 510, "The spectral and wire rankings can disagree. The tensor powers at right belong to the proof.", 18, NAVY)
    t.write(path)


def draw(data, dest):
    comparison(data, dest / "comparison.svg")
    scaling(data, dest / "scaling.svg")
