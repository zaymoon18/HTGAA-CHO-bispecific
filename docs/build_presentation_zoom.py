"""The Zoom-readable three-slide deck.

Same story as build_presentation.py, built to the course's slide guidance:
text large enough to read inside a Zoom window on a laptop, and nothing
approaching a poster's worth of content. Every word cut from here is still
said out loud from docs/three_minute_script.md and recorded in
docs/HTGAA_project_page.md.
"""
from pathlib import Path

from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR

import build_presentation as bp
from build_presentation import (
    AMBER, AMBER_BR, AMBER_FILL, CORAL, CORAL_BR, CORAL_FILL, GREY, INK, LINE,
    PAGE, SLATE, SLATE_BR, SLATE_FILL, SOFT, TEAL, TEAL_BR, TEAL_FILL, WHITE,
    W, H, M, CW, AUTHOR_LINE,
    badge, block, card, cho_cell, icon, numdot, para, run, shape, textbox,
)

bp.FONT_SCALE = 1.0          # sizes below are already the final point sizes

OUT = Path(__file__).resolve().parent / "HTGAA2026_Almeyda_FinalProject_ZOOM.pptx"
FIG = Path(__file__).resolve().parent.parent / "figures" / "fig05_panelA_pareto.png"

TITLE, HEAD, BODY, SMALL = 38, 25, 20, 15


def page(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    shape(s, MSO_SHAPE.RECTANGLE, 0, 0, W, H, PAGE)
    shape(s, MSO_SHAPE.RECTANGLE, 0, 0, 0.13, H, AMBER)
    return s


def heading(s, n, title, sub=None):
    shape(s, MSO_SHAPE.OVAL, M, 0.40, 0.46, 0.46, AMBER)
    tf = textbox(s, M, 0.40, 0.46, 0.46, align=PP_ALIGN.CENTER)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    run(para(tf, True), n, size=16, color=WHITE, bold=True)

    tf = textbox(s, M + 0.66, 0.42, CW - 0.66, 0.60)
    run(para(tf, True), title, size=TITLE, color=INK, bold=True)
    if sub:
        tf = textbox(s, M + 0.66, 1.12, CW - 0.66, 0.34)
        run(para(tf, True), sub, size=BODY, color=GREY)


def footer(s, n):
    shape(s, MSO_SHAPE.RECTANGLE, M, 6.98, CW, 0.012, LINE)
    tf = textbox(s, M, 7.06, CW - 0.6, 0.26)
    run(para(tf, True), AUTHOR_LINE, size=12, color=SOFT)
    tf = textbox(s, M + CW - 0.6, 7.06, 0.6, 0.26, align=PP_ALIGN.RIGHT)
    run(para(tf, True), "%d / 3" % n, size=12, color=SOFT)


def notes(s, text):
    s.notes_slide.notes_text_frame.text = text


# --- slide 1 ------------------------------------------------------------------

def slide_one(prs):
    s = page(prs)
    heading(s, "1", "Programming the CHO production state",
            "AI-guided discovery of combinatorial genetic programs")

    card(s, M, 1.86, 7.20, 2.30, CORAL_FILL, CORAL_BR)
    tf = textbox(s, M + 0.34, 2.10, 6.52, 1.80)
    p = para(tf, True)
    p.line_spacing = 1.12
    run(p, "The state that makes a CHO cell ", size=HEAD, color=INK)
    run(p, "grow", size=HEAD, color=CORAL, bold=True)
    run(p, " is not the state that makes it ", size=HEAD, color=INK)
    run(p, "produce", size=HEAD, color=TEAL, bold=True)
    run(p, ".", size=HEAD, color=INK)

    rx = M + 7.20 + 0.26
    card(s, rx, 1.86, CW - 7.46, 2.30, TEAL_FILL, TEAL_BR)
    bp.FONT_SCALE = 1.5          # the cell drawing's own labels, legible on Zoom
    cho_cell(s, rx + 0.40, 2.26, 3.60, 1.40)
    bp.FONT_SCALE = 1.0
    tf = textbox(s, rx + 0.30, 3.76, CW - 8.06, 0.28, align=PP_ALIGN.CENTER)
    run(para(tf, True), "a bispecific is hard to fold, pair and secrete",
        size=SMALL, color=GREY, italic=True)

    aims = [("1", "DEFINE", TEAL, TEAL_FILL, "the production state"),
            ("2", "PRIORITISE", CORAL, CORAL_FILL, "genetic programs"),
            ("3", "SWITCH", AMBER, AMBER_FILL, "when the cell enters it")]
    aw = (CW - 2 * 0.26) / 3
    for i, (n, tag, c, fill, body) in enumerate(aims):
        ax = M + i * (aw + 0.26)
        card(s, ax, 4.46, aw, 2.12, fill, LINE)
        numdot(s, ax + 0.52, 4.98, 0.56, n, c, size=20)
        tf = textbox(s, ax + 0.30, 5.42, aw - 0.60, 0.36)
        run(para(tf, True), tag, size=HEAD, color=c, bold=True, spacing=0.6)
        tf = textbox(s, ax + 0.30, 5.86, aw - 0.60, 0.56)
        run(para(tf, True), body, size=BODY, color=INK)

    footer(s, 1)
    notes(s, "Start with the manufacturing problem, not the method. CHO cells "
             "make most antibody drugs; a bispecific grabs two targets at once "
             "and is much harder to make. Growth is not the enemy, the demands "
             "compete, so the target is a balanced production state. Three "
             "aims: define it, rank programs that reach it, propose a switch.")
    return s


# --- slide 2 ------------------------------------------------------------------

def slide_two(prs):
    s = page(prs)
    heading(s, "2", "Compute the state",
            "public CHO data, every claim carrying its evidence grade")

    fw = 4.55
    card(s, M, 1.80, fw, 4.30)
    s.shapes.add_picture(str(FIG), Inches(M + 0.18), Inches(2.02),
                         Inches(fw - 0.36), Inches((fw - 0.36) / 1.269))
    tf = textbox(s, M + 0.18, 5.52, fw - 0.36, 0.48)
    p = para(tf, True)
    p.line_spacing = 1.05
    run(p, "every two-gene program scored.\norange = Pareto-optimal",
        size=SMALL, color=GREY, italic=True)

    rx = M + fw + 0.30
    rw = CW - fw - 0.30

    card(s, rx, 1.80, rw, 1.94, CORAL_FILL, CORAL_BR)
    tf = textbox(s, rx + 0.30, 1.96, rw - 0.60, 0.30)
    run(para(tf, True), "TOP RANKED PROGRAM", size=SMALL, color=CORAL,
        bold=True, spacing=0.8)
    tf = textbox(s, rx + 0.30, 2.30, rw - 0.60, 0.62, align=PP_ALIGN.CENTER)
    run(para(tf, True), "Akt1 ↓   +   Stk11 ↓", size=36, color=INK,
        bold=True)
    tf = textbox(s, rx + 0.30, 3.04, rw - 0.60, 0.56, align=PP_ALIGN.CENTER)
    p = para(tf, True)
    p.line_spacing = 1.05
    run(p, "both measured knockouts in CHO\nadditive — not synergy",
        size=BODY, color=INK)

    card(s, rx, 3.96, rw, 1.14, AMBER_FILL, AMBER_BR)
    tf = textbox(s, rx + 0.30, 4.14, rw - 0.60, 0.30)
    run(para(tf, True), "ALSO IN THE CIRCUIT", size=SMALL, color=AMBER,
        bold=True, spacing=0.8)
    tf = textbox(s, rx + 0.30, 4.46, rw - 0.60, 0.52)
    run(para(tf, True), "XBP1s ↑ — from the literature, "
        "not from the model", size=BODY, color=INK, bold=True)

    sh = block(s, rx, 5.30, rw, 0.80, WHITE, TEAL_BR)
    tf = sh.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    run(p, "measured  >  predicted  >  observational", size=BODY, color=TEAL,
        bold=True)

    footer(s, 2)
    notes(s, "I did not run a screen. Public CHO data do the searching: a "
             "published knockout screen says what a perturbation does, and "
             "production cultures say which states track good manufacturing. "
             "Every two-gene combination is scored on several objectives at "
             "once; orange marks the Pareto front, where you cannot improve "
             "the host without giving up the product. Top: Akt1 and Stk11 "
             "repressed, both measured, combined additively, not synergy. "
             "XBP1s comes from my Week 2 design and the literature — the "
             "model did not pick it.")
    return s


# --- slide 3 ------------------------------------------------------------------

def slide_three(prs):
    s = page(prs)
    heading(s, "3", "Control when the cell enters it",
            "one doxycycline switch, two arms — proposed, not built")

    pw = (CW - 0.30) / 2
    phases = [("NO DOXYCYCLINE", "GROW", TEAL, TEAL_FILL, TEAL_BR,
               "the circuit is silent\nthe culture builds biomass"),
              ("+ DOXYCYCLINE", "PRODUCE", CORAL, CORAL_FILL, CORAL_BR,
               "one inducer, both arms\nthe cell shifts to production")]
    for i, (tag, head, c, fill, br, body) in enumerate(phases):
        px = M + i * (pw + 0.30)
        card(s, px, 1.80, pw, 1.92, fill, br)
        tf = textbox(s, px + 0.32, 1.96, pw - 0.64, 0.28)
        run(para(tf, True), tag, size=SMALL, color=c, bold=True, spacing=0.8)
        tf = textbox(s, px + 0.32, 2.26, pw - 0.64, 0.46)
        run(para(tf, True), head, size=32, color=INK, bold=True)
        tf = textbox(s, px + 0.32, 2.82, pw - 0.64, 0.74)
        p = para(tf, True)
        p.line_spacing = 1.1
        run(p, body, size=BODY, color=INK)

    arms = [("ARM 1  ·  ACTIVATION", "XBP1s ↑", AMBER, AMBER_FILL,
             AMBER_BR, "secretory capacity"),
            ("ARM 2  ·  REPRESSION", "Akt1 ↓  +  Stk11 ↓",
             CORAL, CORAL_FILL, CORAL_BR, "growth and energy")]
    for i, (tag, genes, c, fill, br, body) in enumerate(arms):
        ax = M + i * (pw + 0.30)
        card(s, ax, 3.96, pw, 1.70, fill, br)
        tf = textbox(s, ax + 0.32, 4.12, pw - 0.64, 0.28)
        run(para(tf, True), tag, size=SMALL, color=c, bold=True, spacing=0.8)
        tf = textbox(s, ax + 0.32, 4.44, pw - 0.64, 0.50)
        run(para(tf, True), genes, size=28, color=INK, bold=True)
        tf = textbox(s, ax + 0.32, 5.02, pw - 0.64, 0.42)
        run(para(tf, True), body, size=BODY, color=GREY)

    shape(s, MSO_SHAPE.ROUNDED_RECTANGLE, M, 5.86, CW, 0.86, WHITE, LINE,
          width=1.25, radius=0.16)
    glyphs = [("plate", "screen", TEAL), ("flask", "fed-batch", TEAL),
              ("reactor", "reactor", CORAL), ("vial", "product", CORAL)]
    gx = M + 0.34
    for i, (kd, lab, c) in enumerate(glyphs):
        icon(s, kd, gx, 6.04, 0.46, c)
        tf = textbox(s, gx + 0.52, 6.14, 1.05, 0.30)
        run(para(tf, True), lab, size=17, color=INK, bold=True)
        if i < 3:
            bp.arrow(s, gx + 1.64, 6.18, 0.17, 0.17, SOFT)
        gx += 1.95

    tf = textbox(s, gx + 0.12, 6.14, M + CW - gx - 0.24, 0.30,
                 align=PP_ALIGN.RIGHT)
    run(para(tf, True), "DESIGN → BUILD → TEST → LEARN",
        size=15, color=SLATE, bold=True)

    footer(s, 3)
    notes(s, "The computation says what state I want, not when. Without "
             "doxycycline the construct is silent and the culture grows; add "
             "it and one inducer engages both arms. Two arms because the "
             "program is mixed in direction: XBP1s up for secretory capacity, "
             "Akt1 and Stk11 down for growth and energy — that one at "
             "architecture level only, CRISPRi being one way to build it. "
             "Nothing has been built or tested. The test is a manufacturing "
             "test: induced versus uninduced in fed-batch, viability, "
             "productivity and correct assembly. Then those measurements "
             "become new evidence and the ranking updates.")
    return s


def main():
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)
    slide_one(prs)
    slide_two(prs)
    slide_three(prs)
    assert len(prs.slides) == 3
    prs.save(OUT)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
