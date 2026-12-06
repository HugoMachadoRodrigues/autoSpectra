#!/usr/bin/env python3
"""Figure 1: the modelling pipeline (left) and the four validation designs (right),
each drawn as a small diagram of how the data are split.

Writes <FIG_DIR>/Fig_workflow.svg, .png (500 dpi) and .pdf. Needs rsvg-convert.
Usage: python3 tools/figures/fig_workflow.py   (FIG_DIR, default paper_figures)
"""
import math, os, subprocess
OUT = os.environ.get("FIG_DIR", "paper_figures")
os.makedirs(OUT, exist_ok=True)
INK, QUIET, EDGE, LIGHT, PAPER = '#1a1a1a', '#5a5a5a', '#9e9c94', '#e2e0d8', '#f6f5f1'
BLUE, ORANGE, GREEN, VIS, MIR, NEO = '#2a6fd1', '#d9822b', '#4f8a6b', '#7a52c7', '#2a9d8f', '#c8862a'
FONT = "Helvetica, Arial, sans-serif"
def esc(s): return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
def T(x, y, s, size=12, fill=INK, weight=400, anchor='start', italic=False):
    st = " font-style='italic'" if italic else ""
    return f"<text x='{x:.1f}' y='{y:.1f}' font-size='{size}' font-weight='{weight}' fill='{fill}' text-anchor='{anchor}'{st}>{esc(s)}</text>"
def R(x, y, w, h, fill='none', stroke=EDGE, sw=1.1, rx=0, op=1, dash=None):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    return f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' rx='{rx}' fill='{fill}' fill-opacity='{op}' stroke='{stroke}' stroke-width='{sw}'{d}/>"
def P(d, stroke=EDGE, sw=1.2, arrow=False, fill='none'):
    m = " marker-end='url(#a)'" if arrow else ""
    return f"<path d='{d}' fill='{fill}' stroke='{stroke}' stroke-width='{sw}' stroke-linejoin='round' stroke-linecap='round'{m}/>"
def poly(pts):
    return "M" + " L".join(f"{x:.1f} {y:.1f}" for x, y in pts)

b = [f"<defs><marker id='a' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='6' markerHeight='6' orient='auto-start-reverse'>"
     f"<path d='M0 0L10 5L0 10z' fill='{EDGE}'/></marker></defs>"]
b.append(T(24, 30, 'One pipeline, two regressions, four ways of testing them', 15, INK, 700))

def card(x, y, w, h, title, lines, main=False, dash=None):
    out = [R(x, y, w, h, fill=BLUE if main else 'white', stroke=BLUE if main else EDGE, sw=1.8 if main else 1.1, rx=8,
             op=0.10 if main else 1, dash=dash),
           T(x + 14, y + 22, title, 12.5, INK, 700)]
    for k, l in enumerate(lines):
        out.append(T(x + 14, y + 39 + 15 * k, l, 11, INK if main else QUIET))
    return ''.join(out)

# ---------------- left: pipeline ----------------
L, W = 24, 440
# 1 data, with a mini spectrum
b.append(card(L, 48, W, 66, 'OSSL v1.2 spectra and laboratory data',
              ['VisNIR 400–2500 nm reflectance', 'MIR 600–4000 cm⁻¹ absorbance']))
sx, sy, sw_, sh = 300, 60, 148, 44
spec = [(sx + sw_ * t / 60, sy + sh - sh * (0.25 + 0.55 * (1 - math.exp(-4 * t / 60)) - 0.18 * math.exp(-((t - 40) / 2.2) ** 2)
                                         - 0.10 * math.exp(-((t - 25) / 1.8) ** 2) - 0.1 * (t / 60) ** 3)) for t in range(61)]
b.append(R(sx - 4, sy - 4, sw_ + 8, sh + 8, fill=PAPER, stroke='none', rx=4))
b.append(P(poly(spec), stroke=VIS, sw=1.6))
b.append(P(poly([(x, y + 6 + 4 * math.sin(i / 4)) for i, (x, y) in enumerate(spec)]), stroke=MIR, sw=1.2))
b.append(P(f'M{L + W / 2} 114V128', arrow=True))
# 2 spectral range with window bars
b.append(card(L, 130, W, 70, 'Spectral range',
              ['Full range, or one instrument window', 'cut before preprocessing']))
wx, ww = 300, 148
for k, (frac, lab) in enumerate([(0.0, 'full'), (400 / 2100, '800'), (600 / 2100, '1000'), (950 / 2100, '1350–2500 nm')]):
    y = 146 + 11 * k
    b.append(P(f'M{wx + ww * frac:.1f} {y}H{wx + ww}', stroke=VIS if k == 0 else EDGE, sw=4))
    b.append(T(wx + ww * frac - 4, y + 3.5, lab, 8.5, QUIET, anchor='end'))
b.append(P(f'M{L + W / 2} 200V214', arrow=True))
# 3 SNV + PCA, with a small scatter
b.append(card(L, 216, W, 56, 'SNV, then PCA to 120 components',
              ['PCA fitted on the training spectra only']))
import random
random.seed(5)
for _ in range(40):
    u = random.gauss(0, 1); v = random.gauss(0, 0.35)
    b.append(f"<circle cx='{374 + 26 * u * 0.8 + 10 * v:.1f}' cy='{244 - 8 * u * 0.8 + 14 * v:.1f}' r='1.3' fill='{EDGE}'/>")
b.append(P(f'M{374 - 52} {244 + 16}L{374 + 52} {244 - 16}', stroke=INK, sw=0.9))
# split to three models
b.append(P(f'M{L + W / 2} 272V282H{L + 70}V294', arrow=True))
b.append(P(f'M{L + W / 2} 282V294', arrow=True))
b.append(P(f'M{L + W / 2} 282H{L + W - 70}V294', arrow=True))
cw = 140; gap = (W - 3 * cw) / 2
b.append(card(L, 296, cw, 70, 'Cubist', ['reference; rule-based', 'trees, committees']))
b.append(card(L + cw + gap, 296, cw, 70, 'PCA-VAE ×5', ['supervised VAEs,', 'mean of five (released)'], main=True))
b.append(card(L + 2 * (cw + gap), 296, cw, 70, 'Plain network ×5', ['same encoder and head,', 'no decoder (ablation)'], dash='4 3'))
b.append(P(f'M{L + 70} 366V378H{L + W / 2}V390', arrow=True))
b.append(P(f'M{L + W / 2} 366V390', arrow=False))
# 5 prediction
b.append(card(L, 392, W, 70, 'Prediction with interval and domain check',
              ['Conformal interval from the spread of the five members', 'Applicability domain: Q-statistic and Hotelling T²']))
px = 418
b.append(P(f'M{px} 408V448', stroke=BLUE, sw=1.4)); b.append(P(f'M{px - 6} 408H{px + 6}M{px - 6} 448H{px + 6}', stroke=BLUE, sw=1.4))
b.append(f"<circle cx='{px}' cy='428' r='3.6' fill='{BLUE}'/>")
# figure references on the left
b.append(T(L, 482, 'Data: Fig. 2.  Results of each test: right, with the figure that shows them.', 10, QUIET, italic=True))

# ---------------- right: validation designs ----------------
X, VW = 488, 248
b.append(T(X, 60, 'How the models are tested', 12.5, INK, 700))
b.append(P(f'M{L + W} 427H{X - 12}V100H{X - 2}', arrow=True))

def vcard(y, h, title, lines, fig):
    return (R(X, y, VW, h, fill='white', stroke=EDGE, rx=8) + T(X + 12, y + 19, title, 11.5, INK, 700)
            + T(X + VW - 12, y + 19, fig, 10.5, BLUE, 700, anchor='end')
            + ''.join(T(X + 12, y + h - 10 - 13 * (len(lines) - 1 - k), l, 10, QUIET) for k, l in enumerate(lines)))
# random 10-fold
y = 72
b.append(vcard(y, 92, 'Random 10-fold CV', ['Replication; PCA-VAE against Cubist;', 'ablation; spectral windows'], 'Figs 3–5'))
for k in range(10):
    b.append(R(X + 12 + k * 19, y + 28, 16, 14, fill=BLUE if k == 3 else LIGHT, stroke='none', rx=2))
b.append(T(X + 12 + 10 * 19 + 2, y + 39, '×10', 9.5, QUIET))
# held-out 80/20
y = 172
b.append(vcard(y, 80, 'Held-out 80/20 split', ['Interval coverage and width'], 'Fig. 6'))
b.append(R(X + 12, y + 28, 176, 14, fill=LIGHT, stroke='none', rx=2)); b.append(R(X + 12 + 176, y + 28, 44, 14, fill=BLUE, stroke='none', rx=2))
b.append(T(X + 100, y + 38.5, 'train 80%', 9, QUIET, anchor='middle')); b.append(T(X + 12 + 176 + 22, y + 38.5, 'test', 9, 'white', 700, anchor='middle'))
# leave one dataset out
y = 260
b.append(vcard(y, 92, 'Leave one dataset out', ['Train on all contributing datasets', 'but one; predict the one left out'], 'Figs 7–8'))
xs = X + 12
for k, (wd, lab) in enumerate([(92, 'KSSL'), (48, 'LUCAS'), (30, 'ICRAF'), (16, ''), (12, ''), (10, ''), (8, '')]):
    b.append(R(xs, y + 28, wd, 14, fill=BLUE if k == 2 else LIGHT, stroke='white', sw=1.2, rx=2))
    if lab: b.append(T(xs + wd / 2, y + 38.5, lab, 8.5, 'white' if k == 2 else QUIET, 700 if k == 2 else 400, anchor='middle'))
    xs += wd
# new instrument
y = 360
b.append(vcard(y, 102, 'A new instrument', ['Handheld scans: library model against', 'one trained on them; domain check'], 'Fig. 9'))
b.append(R(X + 14, y + 27, 22, 34, fill=NEO, stroke='none', rx=5, op=0.9)); b.append(R(X + 19, y + 31, 12, 10, fill='white', stroke='none', rx=2))
b.append(P(f'M{X + 42} {y + 44}H{X + 70}', arrow=True))
b.append(R(X + 74, y + 34, 70, 20, fill=PAPER, stroke=EDGE, rx=4)); b.append(T(X + 109, y + 47.5, 'library model', 9, QUIET, anchor='middle'))
b.append(T(X + 152, y + 48, 'inside the domain?', 9.5, NEO, 700))

W_, H_ = 760, 492
svg = (f"<svg xmlns='http://www.w3.org/2000/svg' width='7.48in' height='{7.48 * H_ / W_:.4f}in' viewBox='0 0 {W_} {H_}' "
       f"font-family='{FONT}'><rect width='{W_}' height='{H_}' fill='white'/>{''.join(b)}</svg>")
p = os.path.join(OUT, "Fig_workflow.svg")
open(p, "w").write(svg)
subprocess.run(["rsvg-convert", "--dpi-x", "500", "--dpi-y", "500", "-f", "png", "-o", os.path.join(OUT, "Fig_workflow.png"), p], check=True)
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(OUT, "Fig_workflow.pdf"), p], check=True)
