#!/usr/bin/env python3
"""Figure 1 of the manuscript: the modelling pipeline and validation design.

Writes <FIG_DIR>/Fig1.svg, Fig1.png (500 dpi at 6 in wide) and Fig1.pdf.
Needs rsvg-convert (librsvg). Usage: FIG_DIR=paper_figures python3 tools/figures/fig1_workflow.py
"""
import os, subprocess
OUT = os.environ.get("FIG_DIR", "paper_figures")
os.makedirs(OUT, exist_ok=True)
INK, QUIET, EDGE, GRID, MUTED, ACC, CRIT = '#1a1a1a', '#5a5a5a', '#9e9c94', '#e2e0d8', '#bdbbb1', '#2a6fd1', '#cf3f39'
FONT = "Helvetica, Arial, sans-serif"
def esc(s): return s.replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def T(x,y,s,size=13,fill=INK,weight=400,anchor='start'):
    return f"<text x='{x:.1f}' y='{y:.1f}' font-size='{size}' font-weight='{weight}' fill='{fill}' text-anchor='{anchor}'>{esc(s)}</text>"
def svg(w,h,body):
    return (f"<svg xmlns='http://www.w3.org/2000/svg' width='6in' height='{6*h/w:.4f}in' viewBox='0 0 {w} {h}' "
            f"font-family='{FONT}'><rect width='{w}' height='{h}' fill='white'/>{body}</svg>")
# ---------- Figure 1 ----------
def box(x,y,w,h,main=False):
    return (f"<rect x='{x}' y='{y}' width='{w}' height='{h}' rx='8' fill='{ACC if main else 'none'}' fill-opacity='{0.12 if main else 1}' "
            f"stroke='{ACC if main else EDGE}' stroke-width='{2 if main else 1.25}'/>")
b=[]
b.append(f"<defs><marker id='a' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='6' markerHeight='6' orient='auto-start-reverse'><path d='M0 0L10 5L0 10z' fill='{EDGE}'/></marker></defs>")
b.append(T(24,34,'The two models share every step except the regression',15,INK,600))
for d,m in [('M244 112V134',1),('M244 208V230',1),('M244 288V300H130V310',1),('M244 300H358V310',1),('M130 368V380H244V390',1),('M358 368V380H244',0),('M464 428H612V378',1)]:
    b.append(f"<path d='{d}' fill='none' stroke='{EDGE}' stroke-width='1.25'{' marker-end=\"url(#a)\"' if m else ''}/>")
b.append(T(538,420,'scored by',12,QUIET,anchor='middle'))
def node(x,y,w,h,name,lines,main=False):
    out=[box(x,y,w,h,main),T(x+16,y+24,name,13,INK,600)]
    for k,l in enumerate(lines): out.append(T(x+16,y+40+16*k,l,12,INK if main else QUIET))
    return ''.join(out)
b.append(node(24,56,440,56,'OSSL v1.2 spectra and laboratory data',['VisNIR 400–2500 nm reflectance; MIR 600–4000 cm⁻¹ absorbance']))
b.append(node(24,136,440,72,'Spectral range',['Full range, or one instrument window cut before preprocessing:','800, 1000 or 1350–2500 nm; 700–3800 cm⁻¹']))
b.append(node(24,232,440,56,'SNV, then PCA to 120 components',['PCA fitted on the library spectra outside the test set']))
b.append(node(24,312,212,56,'Cubist (reference)',['committees tuned by 5-fold CV']))
b.append(node(252,312,212,56,'PCA-VAE ensemble',['mean of five supervised VAEs'],True))
b.append(node(24,392,440,72,'Prediction, interval and domain check',['Normalised conformal interval (68, 90 and 95%)','Applicability domain: Q-statistic and Hotelling T²']))
b.append(f"<rect x='488' y='56' width='248' height='320' rx='8' fill='none' stroke='{EDGE}' stroke-width='1.25'/>")
b.append(T(504,80,'Validation',13,INK,600))
b.append(node(504,96,216,72,'Random 10-fold CV',['Replication; Cubist against','PCA-VAE; window models']))
b.append(node(504,184,216,72,'Held-out 80/20 split',['Windows on one test set;','interval coverage, domain']))
b.append(node(504,272,216,88,'Generalisation',['Leave-one-dataset-out;','NeoSpectra handheld scans,','no retraining']))
figs={'Fig1':svg(760,480,''.join(b))}
for k, v in figs.items():
    p = os.path.join(OUT, k + ".svg")
    open(p, "w").write(v)
    subprocess.run(["rsvg-convert", "--dpi-x", "500", "--dpi-y", "500", "-f", "png", "-o", os.path.join(OUT, k + ".png"), p], check=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(OUT, k + ".pdf"), p], check=True)
