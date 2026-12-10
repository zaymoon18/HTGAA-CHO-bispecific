"""Build the three-slide HTGAA final-project presentation as an editable PPTX.

Visual system: dark full-width title band, light card grid, coloured section
badges, dark summary bar at the foot, and the genetic circuit drawn as a
contiguous construct map.

The deck is a three-minute biomanufacturing engineering story:

    biomanufacturing problem -> design -> build / switch -> production state

Quantitative results (composite scores, percentages of control, program counts,
lambda and mu, dataset sample counts, model performance) live in
docs/HTGAA_project_page.md and in the speaker notes, never on the slides.

    python docs/build_presentation.py
"""

from __future__ import annotations

from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Emu, Inches, Pt

OUT = Path(__file__).resolve().parent / "HTGAA2026_Almeyda_FinalProject.pptx"
FIGDIR = Path(__file__).resolve().parent.parent / "figures"

# --- palette ------------------------------------------------------------------
DARK = RGBColor(0x17, 0x20, 0x33)          # title band / summary bar
INK = RGBColor(0x2E, 0x3C, 0x53)
GREY = RGBColor(0x2E, 0x3C, 0x53)
SOFT = RGBColor(0x7A, 0x87, 0x98)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
PAGE = RGBColor(0xFB, 0xFC, 0xFD)
LINE = RGBColor(0xDF, 0xE6, 0xED)

# the four project accents, taken from the existing deck
TEAL, TEAL_FILL, TEAL_BR = (RGBColor(0x1A, 0x6C, 0xA6),      # blue
                            RGBColor(0xEA, 0xF5, 0xFD),
                            RGBColor(0xA9, 0xD6, 0xF5))
CORAL, CORAL_FILL, CORAL_BR = (RGBColor(0xC0, 0x64, 0x2C),   # orange
                               RGBColor(0xFD, 0xF1, 0xE8),
                               RGBColor(0xF6, 0xB3, 0x8A))
AMBER, AMBER_FILL, AMBER_BR = (RGBColor(0x4C, 0x81, 0x14),   # lime green
                               RGBColor(0xF1, 0xFA, 0xE0),
                               RGBColor(0xB7, 0xE8, 0x6A))
SLATE, SLATE_FILL, SLATE_BR = (RGBColor(0x5C, 0x3F, 0xA6),   # purple
                               RGBColor(0xF2, 0xED, 0xFB),
                               RGBColor(0xB8, 0xA1, 0xE3))

FONT = "Calibri"

AUTHOR_LINE = ("Jennifer Zayetsy Almeyda Tejada  |  Bioinformatics Group in "
               "Multiomics and Immunology, NY  |  HTGAA 2026  |  "
               "jalmeydatz@gmail.com")
FOOTER = "CHO PRODUCTION STATE  |  Jennifer Zayetsy Almeyda Tejada  |  "\
         "HTGAA 2026"

FONT_SCALE = 1.16          # type size relative to the class deck
W, H = 13.333, 7.5
M = 0.62                                    # page margin
CW = W - 2 * M                              # content width


# --- primitives ---------------------------------------------------------------

def textbox(slide, x, y, w, h, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    tf.paragraphs[0].alignment = align
    return tf


def run(par, text, size=12, color=INK, bold=False, italic=False, spacing=None):
    r = par.add_run()
    r.text = text
    f = r.font
    f.name = FONT
    f.size = Pt(round(size * FONT_SCALE, 1))
    f.color.rgb = color
    f.bold = bold
    f.italic = italic
    if spacing is not None:
        r.font._rPr.set("spc", str(int(spacing * 100)))
    return r


def para(tf, first=False):
    return tf.paragraphs[0] if first else tf.add_paragraph()


def shape(slide, kind, x, y, w, h, fill, border=None, width=1.0, radius=None):
    sh = slide.shapes.add_shape(kind, Inches(x), Inches(y), Inches(w),
                                Inches(h))
    if radius is not None and kind == MSO_SHAPE.ROUNDED_RECTANGLE:
        sh.adjustments[0] = radius
    sh.fill.solid()
    sh.fill.fore_color.rgb = fill
    if border is None:
        sh.line.fill.background()
    else:
        sh.line.color.rgb = border
        sh.line.width = Pt(width)
    sh.shadow.inherit = False
    tf = sh.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.13)
    tf.margin_top = tf.margin_bottom = Inches(0.09)
    return sh


def card(slide, x, y, w, h, fill=WHITE, border=LINE, radius=0.06):
    return shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, x, y, w, h, fill, border,
                 width=1.0, radius=radius)


def block(slide, x, y, w, h, fill, border=None, radius=0.10):
    return shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, x, y, w, h, fill, border,
                 width=1.25, radius=radius)


def arrow(slide, x, y, w, h, color, kind=MSO_SHAPE.RIGHT_ARROW):
    sh = slide.shapes.add_shape(kind, Inches(x), Inches(y), Inches(w),
                                Inches(h))
    sh.fill.solid()
    sh.fill.fore_color.rgb = color
    sh.line.fill.background()
    sh.shadow.inherit = False
    return sh


def rule(slide, x, y, w, color=LINE, thick=0.012):
    return shape(slide, MSO_SHAPE.RECTANGLE, x, y, w, thick, color)


def vrule(slide, x, y, h, color=LINE, thick=0.012):
    return shape(slide, MSO_SHAPE.RECTANGLE, x, y, thick, h, color)


def connector(slide, x1, y1, x2, y2, color, width=2.0):
    c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1),
                                   Inches(y1), Inches(x2), Inches(y2))
    c.line.color.rgb = color
    c.line.width = Pt(width)
    return c


def badge(slide, x, y, w, h, text, color, fill, size=9):
    sh = shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, x, y, w, h, fill,
               radius=0.22)
    tf = sh.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    run(p, text, size=size, color=color, bold=True, spacing=0.7)
    return sh


def numdot(slide, cx, cy, d, text, color, text_color=WHITE, size=10):
    sh = shape(slide, MSO_SHAPE.OVAL, cx - d / 2, cy - d / 2, d, d, color)
    tf = sh.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    run(p, text, size=size, color=text_color, bold=True)
    return sh


def label(slide, x, y, w, text, color, size=9.5, spacing=0.8):
    tf = textbox(slide, x, y, w, 0.24)
    run(para(tf, True), text, size=size, color=color, bold=True,
        spacing=spacing)
    return tf



# --- manufacturing icons, drawn as vector shapes ------------------------------

def icon(slide, kind, x, y, s, color, fill=None):
    """A small manufacturing glyph, s inches tall, drawn in the project palette."""
    fill = fill if fill is not None else WHITE

    def box(kd, bx, by, bw, bh, fl, bd=None, w=1.1, rad=None):
        return shape(slide, kd, bx, by, bw, bh, fl, bd, width=w, radius=rad)

    if kind == "plate":                       # multiwell plate
        box(MSO_SHAPE.ROUNDED_RECTANGLE, x, y + s * 0.18, s * 1.18, s * 0.64,
            fill, color, rad=0.18)
        d = s * 0.13
        for r in range(2):
            for c in range(4):
                box(MSO_SHAPE.OVAL, x + s * (0.12 + c * 0.26),
                    y + s * (0.30 + r * 0.22), d, d, color)

    elif kind == "flask":                     # shake flask
        box(MSO_SHAPE.RECTANGLE, x + s * 0.40, y + s * 0.02, s * 0.18,
            s * 0.26, fill, color)
        box(MSO_SHAPE.TRAPEZOID, x + s * 0.06, y + s * 0.26, s * 0.86,
            s * 0.66, fill, color)
        box(MSO_SHAPE.TRAPEZOID, x + s * 0.20, y + s * 0.58, s * 0.58,
            s * 0.34, color)

    elif kind == "reactor":                   # stirred-tank bioreactor
        box(MSO_SHAPE.ROUNDED_RECTANGLE, x + s * 0.14, y + s * 0.14,
            s * 0.70, s * 0.78, fill, color, rad=0.16)
        box(MSO_SHAPE.RECTANGLE, x + s * 0.06, y + s * 0.04, s * 0.86,
            s * 0.13, color)
        box(MSO_SHAPE.RECTANGLE, x + s * 0.46, y + s * 0.17, s * 0.06,
            s * 0.46, color)
        box(MSO_SHAPE.RECTANGLE, x + s * 0.28, y + s * 0.56, s * 0.42,
            s * 0.07, color)
        box(MSO_SHAPE.ROUNDED_RECTANGLE, x + s * 0.20, y + s * 0.70,
            s * 0.58, s * 0.18, color, rad=0.3)

    elif kind == "vial":                      # product vial
        box(MSO_SHAPE.RECTANGLE, x + s * 0.28, y + s * 0.02, s * 0.36,
            s * 0.14, color)
        box(MSO_SHAPE.ROUNDED_RECTANGLE, x + s * 0.22, y + s * 0.16,
            s * 0.48, s * 0.76, fill, color, rad=0.14)
        box(MSO_SHAPE.ROUNDED_RECTANGLE, x + s * 0.28, y + s * 0.52,
            s * 0.36, s * 0.34, color, rad=0.18)

    elif kind == "cells":                     # a small cell cluster
        for cx, cy, d in ((0.10, 0.30, 0.42), (0.48, 0.16, 0.34),
                          (0.44, 0.52, 0.38)):
            box(MSO_SHAPE.OVAL, x + s * cx, y + s * cy, s * d, s * d,
                fill, color)

    elif kind == "chart":                     # a readout
        for i, hh in enumerate((0.30, 0.52, 0.76)):
            box(MSO_SHAPE.RECTANGLE, x + s * (0.12 + i * 0.28),
                y + s * (0.90 - hh), s * 0.18, s * hh, color)
    return None


# --- slide furniture ----------------------------------------------------------

def page(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    shape(s, MSO_SHAPE.RECTANGLE, 0, 0, W, H, PAGE)
    shape(s, MSO_SHAPE.RECTANGLE, 0, 0, 0.11, H, AMBER)   # accent edge
    return s


def title_band(slide, eyebrow, title_text, right=None, h=1.42, size=27,
               number="01", accent=AMBER):
    """Light header, as in the existing deck: numbered circle, eyebrow,
    big navy title, author block on the right."""
    sh = shape(slide, MSO_SHAPE.OVAL, M, 0.34, 0.36, 0.36, accent)
    tf = sh.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    run(p, number, size=12, color=WHITE, bold=True)

    tf = textbox(slide, M + 0.50, 0.41, 7.4, 0.24, anchor=MSO_ANCHOR.MIDDLE)
    run(para(tf, True), eyebrow, size=10, color=INK, bold=True, spacing=2.0)

    shape(slide, MSO_SHAPE.RECTANGLE, W - M - 4.30, 0.32, 0.045, 0.62, AMBER)
    tf = textbox(slide, W - M - 4.12, 0.32, 4.12, 0.62)
    p = para(tf, True)
    run(p, "Jennifer Zayetsy Almeyda Tejada", size=10, color=INK, bold=True)
    p = para(tf)
    p.space_before = Pt(1)
    run(p, "Bioinformatics Group in Multiomics and Immunology, NY", size=8,
        color=SOFT)
    p = para(tf)
    run(p, "HTGAA 2026  ·  jalmeydatz@gmail.com", size=8, color=SOFT)

    tf = textbox(slide, M, 0.92, CW, h - 0.40)
    p = para(tf, True)
    p.line_spacing = 1.06
    for i, chunk in enumerate(title_text.split("||")):
        if i:
            run(p, "\n", size=size)
        run(p, chunk.strip(), size=size, color=(INK if i == 0 else CORAL),
            bold=True)
    if right:
        tf = textbox(slide, M, 0.92 + h - 0.42, CW, 0.24,
                     align=PP_ALIGN.RIGHT)
        run(para(tf, True), right, size=9, color=SOFT, bold=True, spacing=1.0)
    return 0.34 + h


def summary_bar(slide, y, tag, text, h=0.56, fill=AMBER_FILL,
                tag_color=AMBER, text_color=INK, size=12.5, border=AMBER_BR):
    sh = shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, M, y, CW, h, fill, border,
               width=1.1, radius=0.20)
    tf = sh.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.margin_left = Inches(0.24)
    p = tf.paragraphs[0]
    run(p, tag + "      ", size=9, color=tag_color, bold=True, spacing=1.3)
    run(p, text, size=size, color=text_color, bold=True)
    return sh


def footer(slide, n):
    rule(slide, M, 7.06, CW)
    tf = textbox(slide, M, 7.16, CW - 1.0, 0.24)
    run(para(tf, True), FOOTER, size=8, color=SOFT)
    tf = textbox(slide, W - M - 1.0, 7.16, 1.0, 0.24, align=PP_ALIGN.RIGHT)
    run(para(tf, True), f"{n} / 3", size=8, color=SOFT)


def notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


# --- the CHO cell -------------------------------------------------------------

def cho_cell(slide, x, y, w, h):
    def oval(ox, oy, ow, oh, fill, border, width=1.2):
        return shape(slide, MSO_SHAPE.OVAL, ox, oy, ow, oh, fill, border,
                     width=width)

    cw = w - 0.88

    # cytoplasm
    oval(x, y, cw, h, TEAL_FILL, TEAL, width=1.6)

    # nucleus
    nw, nh = cw * 0.34, h * 0.40
    nx, ny = x + cw * 0.11, y + h * 0.20
    oval(nx, ny, nw, nh, SLATE_FILL, SLATE, width=1.2)
    tf = textbox(slide, nx, ny + nh / 2 - 0.09, nw, 0.18, align=PP_ALIGN.CENTER)
    run(para(tf, True), "nucleus", size=7.5, color=SLATE, bold=True)

    # ER / secretory stacks
    for i, (sx, sw) in enumerate(((0.50, 0.46), (0.47, 0.42), (0.45, 0.34))):
        shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, x + cw * sx,
              y + h * (0.26 + i * 0.17), cw * sw, h * 0.10, AMBER_FILL,
              AMBER, width=1.0, radius=0.5)
    tf = textbox(slide, x + cw * 0.40, y + h * 0.78, cw * 0.70, 0.18)
    run(para(tf, True), "ER / secretory", size=7.5, color=AMBER, bold=True)

    # secretory vesicles leaving the cell
    for vx, vy in ((0.80, 0.26), (0.92, 0.16), (1.02, 0.06)):
        oval(x + cw * vx, y + h * vy, 0.13, 0.13, CORAL_FILL, CORAL)

    # the bispecific product: two different arms
    px, py = x + cw + 0.34, y + h * 0.26
    connector(slide, px, py + 0.36, px, py + 0.12, CORAL, 2.6)
    connector(slide, px, py + 0.12, px - 0.19, py - 0.09, CORAL, 2.6)
    connector(slide, px, py + 0.12, px + 0.19, py - 0.09, CORAL, 2.6)
    oval(px - 0.26, py - 0.18, 0.15, 0.15, CORAL, CORAL)
    oval(px + 0.11, py - 0.18, 0.15, 0.15, TEAL, TEAL)
    tf = textbox(slide, px - 0.58, py + 0.40, 1.16, 0.38, align=PP_ALIGN.CENTER)
    p = para(tf, True)
    p.line_spacing = 1.0
    run(p, "bispecific\nantibody", size=7.5, color=CORAL, bold=True)


# --- slide 1 ------------------------------------------------------------------

def slide_one(prs):
    s = page(prs)
    title_band(s, "HTGAA FALL 2026  /  FINAL PROJECT  /  01",
               "AI-Guided Discovery of Combinatorial Genetic Programs for "
               "CHO Bispecific-Antibody Manufacturing", size=24)

    tf = textbox(s, M + 0.04, 1.90, CW - 0.08, 0.26)
    run(para(tf, True),
        "A computational framework for prioritizing CHO cell states for "
        "productivity and bispecific product quality.",
        size=12.5, color=GREY)
    # --- the problem ----------------------------------------------------------
    lw = 5.30
    card(s, M, 2.56, lw, 2.14)
    label(s, M + 0.22, 2.72, lw - 0.44, "THE PRODUCTION-STATE PROBLEM", CORAL)
    tf = textbox(s, M + 0.22, 2.96, lw - 0.44, 0.60)
    p = para(tf, True)
    p.line_spacing = 1.04
    run(p, "The state that supports CHO growth is not\nthe state that supports "
           "protein production.", size=14, color=INK, bold=True)
    tf = textbox(s, M + 0.22, 3.62, lw - 0.44, 1.00)
    for txt in ("Production also demands metabolic and biosynthetic capacity, "
                "secretory capacity and proteostasis.",
                "Pushing any one of these costs another, so the target is a "
                "balanced state, not a maximised one.",
                "Host fitness still has to be maintained throughout."):
        p = para(tf, tf.paragraphs[0].runs == ())
        p.space_before = Pt(3)
        run(p, "•  ", size=9, color=CORAL, bold=True)
        run(p, txt, size=9, color=GREY)

    # --- project concept ------------------------------------------------------
    rx = M + lw + 0.22
    rw = CW - lw - 0.22
    card(s, rx, 2.56, rw, 2.14, TEAL_FILL, TEAL_BR)
    label(s, rx + 0.22, 2.72, rw - 0.44, "PROJECT CONCEPT", TEAL)

    cho_cell(s, rx + 0.26, 3.02, 2.06, 1.10)

    flow = [("PUBLIC\nCHO DATA", SLATE, SLATE_FILL, SLATE_BR),
            ("CANDIDATE\nGENETIC PROGRAM", CORAL, CORAL_FILL, CORAL_BR),
            ("INDUCIBLE SWITCH\n→ PRODUCTION STATE", AMBER, AMBER_FILL,
             AMBER_BR)]
    fx = rx + 2.46
    bw = ((rx + rw - 0.24 - fx) - 2 * 0.18) / 3
    bx = fx
    for i, (txt, c, fill, br) in enumerate(flow):
        sh = block(s, bx, 3.16, bw, 0.72, fill, br)
        tf = sh.text_frame
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = tf.paragraphs[0]
        p.alignment = PP_ALIGN.CENTER
        p.line_spacing = 1.0
        run(p, txt, size=8, color=c, bold=True)
        bx += bw
        if i < len(flow) - 1:
            arrow(s, bx + 0.01, 3.44, 0.16, 0.16, SOFT)
            bx += 0.18

    tf = textbox(s, rx + 0.26, 4.22, rw - 0.52, 0.30)
    run(para(tf, True),
        "Compute the state we want  →  translate it into a circuit  →  "
        "control when the cell enters it.", size=10, color=GREY, italic=True)

    # --- central question -----------------------------------------------------
    sh = shape(s, MSO_SHAPE.ROUNDED_RECTANGLE, M, 4.84, CW, 0.50, AMBER_FILL,
               AMBER_BR, radius=0.22)
    tf = sh.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.margin_left = Inches(0.24)
    p = tf.paragraphs[0]
    run(p, "C E N T R A L   Q U E S T I O N      ", size=9, color=AMBER,
        bold=True, spacing=1.0)
    run(p, "Can we compute a desirable CHO production state — and control "
           "when the cell enters it?",
        size=13, color=INK, bold=True)

    # --- the three aims -------------------------------------------------------
    aims = [("AIM 1  |  DEFINE", TEAL, TEAL_FILL,
             "Define the production state",
             "Name the competing demands a CHO cell must balance to make a "
             "difficult-to-express bispecific."),
            ("AIM 2  |  PRIORITISE", CORAL, CORAL_FILL,
             "Prioritise genetic programs",
             "Use public CHO data to rank combinations of perturbations "
             "associated with that state."),
            ("AIM 3  |  SWITCH", AMBER, AMBER_FILL,
             "Propose an inducible switch",
             "Translate the program into a circuit that controls the "
             "growth-to-production transition.")]
    aw = (CW - 2 * 0.22) / 3
    glyphs = ("cells", "chart", "reactor")
    for i, (tag, c, fill, head, body) in enumerate(aims):
        ax = M + i * (aw + 0.22)
        card(s, ax, 5.48, aw, 1.46)
        badge(s, ax + 0.20, 5.62, 2.00, 0.26, tag, c, fill, size=8.5)
        icon(s, glyphs[i], ax + aw - 0.66, 5.96, 0.40, c)
        tf = textbox(s, ax + 0.20, 6.00, aw - 1.12, 0.28)
        run(para(tf, True), head, size=13, color=INK, bold=True)
        tf = textbox(s, ax + 0.20, 6.34, aw - 0.40, 0.52)
        run(para(tf, True), body, size=9, color=GREY)

    footer(s, 1)
    notes(s,
          "Start with the manufacturing problem, not the method.\n\n"
          "CHO cells are the industry workhorse, and bispecifics are among the "
          "hardest things to make in them. The cell has to transcribe and "
          "translate more chains, fold and pair them correctly, and secrete "
          "the result without a terminal stress response.\n\n"
          "The state that does that is not the state that expands biomass. "
          "Growth is not the enemy — you need the biomass. The demands simply "
          "compete, so the target is a balanced production state.\n\n"
          "Three aims: define the state, prioritise programs that reach it, "
          "and propose a switch that controls the timing.\n\n"
          "Backup: about two-fifths of expressed bispecific material in the "
          "public developability data is not the intended species.")
    return s


# --- slide 2 ------------------------------------------------------------------

def slide_two(prs):
    s = page(prs)
    title_band(s, "HTGAA FALL 2026  /  FINAL PROJECT  /  02",
               "Compute the state: data → evidence → ranked genetic programs",
               number="02")

    tf = textbox(s, M + 0.04, 1.92, CW - 0.08, 0.26)
    run(para(tf, True),
        "Every claim keeps its evidence grade, and genes are prioritised in "
        "combination — not one best gene.", size=12, color=GREY)

    # --- the pipeline ---------------------------------------------------------
    card(s, M, 2.26, CW, 1.92)
    label(s, M + 0.24, 2.40, 5.0, "COMPUTATIONAL PIPELINE", TEAL)

    stages = [("INPUT DATA", "CHO DATA",
               "perturbation screens,\ntranscriptomes,\nproduction cultures",
               SLATE, SLATE_FILL, SLATE_BR),
              ("CELL-STATE MODEL", "PERTURBATION\n+ STATE EVIDENCE",
               "what a perturbation does;\nwhich states track good\n"
               "manufacturing behaviour",
               TEAL, TEAL_FILL, TEAL_BR),
              ("BISPECIFIC-AWARE SCORING", "MULTI-OBJECTIVE\nSCORE",
               "host fitness, product\nsupport, viability and\n"
               "manufacturing state",
               CORAL, CORAL_FILL, CORAL_BR),
              ("COMBINATIONS", "GENE × GENE\nPROGRAMS",
               "activation / repression,\neach component carrying\n"
               "its own evidence class",
               AMBER, AMBER_FILL, AMBER_BR),
              ("PRIORITIZED PROGRAMS", "RANKED\nCANDIDATES",
               "a short, evidence-tiered\ncandidate list",
               TEAL, WHITE, TEAL_BR)]
    gap = 0.20
    bw = (CW - 0.48 - gap * (len(stages) - 1)) / len(stages)
    for i, (top, head, body, c, fill, br) in enumerate(stages):
        bx = M + 0.24 + i * (bw + gap)
        tf = textbox(s, bx, 2.66, bw, 0.22, align=PP_ALIGN.CENTER)
        run(para(tf, True), top, size=8, color=c, bold=True, spacing=0.5)
        sh = block(s, bx, 2.90, bw, 0.92, fill, br)
        tf = sh.text_frame
        p = tf.paragraphs[0]
        p.alignment = PP_ALIGN.CENTER
        p.line_spacing = 1.0
        run(p, head, size=9.5, color=c, bold=True)
        p = tf.add_paragraph()
        p.alignment = PP_ALIGN.CENTER
        p.space_before = Pt(3)
        p.line_spacing = 1.0
        run(p, body, size=7.5, color=GREY)
        if i < len(stages) - 1:
            arrow(s, bx + bw + 0.02, 3.28, gap - 0.04, 0.16, SOFT)

    # the loop back: computational validation feeds the model again
    sh = block(s, M + 0.24, 3.88, CW - 0.48, 0.22, WHITE, SLATE_BR)
    tf = sh.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.margin_left = tf.margin_right = Inches(0.08)
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    run(p, "learn  →  update  →  re-rank      ", size=8, color=SLATE,
        bold=True)
    run(p, "computational validation (held-out, retrospective, vs. random) "
           "feeds back into the model  ·  experimental validation sits "
           "outside this project", size=7.5, color=GREY, italic=True)

    # --- what comes out: the search, the winner, the two sources -------------
    fw, pw2 = 2.58, 3.80
    rx = M + fw + 0.22 + pw2 + 0.22
    rw = CW - fw - pw2 - 0.44

    # the search itself, as real output
    card(s, M, 4.18, fw, 2.22)
    label(s, M + 0.20, 4.32, fw - 0.40, "THE SEARCH", SLATE, size=9)
    s.shapes.add_picture(str(FIGDIR / "fig05_panelA_pareto.png"),
                         Inches(M + 0.20), Inches(4.56),
                         Inches(2.18), Inches(1.72))
    tf = textbox(s, M + 0.20, 6.26, fw - 0.40, 0.18)
    run(para(tf, True), "orange = Pareto-optimal", size=7.5, color=SOFT,
        italic=True)

    # the winner
    px = M + fw + 0.22
    card(s, px, 4.18, pw2, 2.22, CORAL_FILL, CORAL_BR)
    label(s, px + 0.20, 4.32, pw2 - 0.40, "TOP RANKED PROGRAM", CORAL, size=9)
    tf = textbox(s, px + 0.16, 4.58, pw2 - 0.32, 0.40, align=PP_ALIGN.CENTER)
    run(para(tf, True), "Akt1 ↓   +   Stk11 ↓", size=18, color=INK,
        bold=True)
    tf = textbox(s, px + 0.16, 5.02, pw2 - 0.32, 0.20, align=PP_ALIGN.CENTER)
    run(para(tf, True), "top experimentally supported pair", size=9.5,
        color=CORAL, bold=True)
    tf = textbox(s, px + 0.20, 5.32, pw2 - 0.40, 0.86)
    p = para(tf, True)
    run(p, "MODULE   ", size=7.5, color=SOFT, bold=True, spacing=0.6)
    run(p, "growth / energy / biosynthetic", size=9.5, color=INK, bold=True)
    p = tf.add_paragraph(); p.space_before = Pt(4)
    run(p, "STILL NEEDED   ", size=7.5, color=SOFT, bold=True, spacing=0.6)
    run(p, "a secretory / proteostasis module", size=9.5, color=INK,
        bold=True)
    p = tf.add_paragraph(); p.space_before = Pt(4)
    run(p, "Effects combine additively — nothing here is synergistic.",
        size=7.5, color=GREY, italic=True)

    # where each component came from
    card(s, rx, 4.18, rw, 2.22)
    label(s, rx + 0.20, 4.32, rw - 0.40, "TWO SOURCES, KEPT APART", TEAL,
          size=9)
    srcs = [("01", "COMPUTATIONALLY PRIORITISED", TEAL,
             "Genes and programs ranked from the available CHO evidence. The "
             "growth and metabolic axis is where that evidence is strongest."),
            ("02", "HW2 / LITERATURE-DERIVED", AMBER,
             "XBP1s — the ER / secretory / proteostasis module, carried "
             "over from the Week 2 design. It was not selected by the model.")]
    y = 4.60
    for num, head, c, body in srcs:
        numdot(s, rx + 0.40, y + 0.16, 0.32, num, c, size=8.5)
        tf = textbox(s, rx + 0.66, y, rw - 0.88, 0.22)
        run(para(tf, True), head, size=8.5, color=c, bold=True, spacing=0.6)
        tf = textbox(s, rx + 0.66, y + 0.23, rw - 0.88, 0.56)
        run(para(tf, True), body, size=8.5, color=GREY)
        y += 0.80
    tf = textbox(s, rx + 0.20, 6.12, rw - 0.40, 0.22)
    run(para(tf, True),
        "computational program  +  secretory component  →  "
        "production-state circuit", size=9.5, color=CORAL, bold=True)

    summary_bar(s, 6.56, "E V I D E N C E   G A T E",
                "A measured perturbation outranks a model prediction, which "
                "outranks an expression association.", size=12, h=0.44)

    footer(s, 2)
    notes(s,
          "Public CHO data do the searching. Perturbation evidence and "
          "cell-state evidence go in; combinations of perturbations come out, "
          "prioritised on host fitness, product support, viability and "
          "manufacturing state.\n\n"
          "An example of what comes out: repressing Akt1 together with Stk11. "
          "Both were actually perturbed in CHO, which is why this is the top "
          "experimentally supported program. The claim is about the evidence "
          "behind the pair, not that either gene individually does something "
          "dramatic — and the effects are additive, not synergistic.\n\n"
          "Those two sit on the growth and energy axis, which leaves the "
          "secretory and proteostasis module unaddressed.\n\n"
          "And here is the honest distinction: XBP1s covers that module, but "
          "it comes from my Week 2 design and the literature. The model did "
          "not pick it. I checked the computational pool for a "
          "better-supported component for that module; the alternatives there "
          "rest on expression association only, so none is a stronger "
          "engineering choice.\n\n"
          "Akt1 and Stk11 do not replace XBP1s — different axes.")
    return s


# --- slide 3 ------------------------------------------------------------------

def slide_three(prs):
    s = page(prs)
    title_band(s, "HTGAA FALL 2026  /  FINAL PROJECT  /  03",
               "Control when the cell enters the production state",
               number="03")

    tf = textbox(s, M + 0.04, 1.92, CW - 0.08, 0.26)
    run(para(tf, True),
        "One inducer, two regulatory arms. Proposed design — not a built or "
        "tested circuit.", size=12, color=GREY)

    lw = 7.95
    card(s, M, 2.26, lw, 4.20)
    label(s, M + 0.24, 2.40, 5.4, "WHAT THE CIRCUIT DOES", TEAL)
    tf = textbox(s, M + 0.24, 2.62, lw - 0.48, 0.22)
    run(para(tf, True),
        "A single doxycycline-inducible construct, extended from the Week 2 "
        "design  ·  proposed, not built or tested", size=8.5, color=SOFT)

    # --- the two phases the circuit separates --------------------------------
    pgap = 0.22
    pw = (lw - 0.48 - pgap) / 2
    phases = [("NO DOXYCYCLINE", "GROWTH PHASE", TEAL, TEAL_FILL, TEAL_BR,
               ("the construct stays silent",
                "cells expand biomass normally",
                "no production burden carried early")),
              ("+ DOXYCYCLINE", "PRODUCTION PHASE", CORAL, CORAL_FILL,
               CORAL_BR,
               ("one inducer engages both arms",
                "the cell shifts into the production state",
                "secretory capacity up, growth drive down"))]
    for i, (tag, head, c, fill, br, bullets) in enumerate(phases):
        px = M + 0.24 + i * (pw + pgap)
        block(s, px, 2.88, pw, 1.14, fill, br)
        tf = textbox(s, px + 0.18, 2.96, pw - 0.36, 0.20)
        run(para(tf, True), tag, size=8, color=c, bold=True, spacing=0.6)
        tf = textbox(s, px + 0.18, 3.16, pw - 0.36, 0.26)
        run(para(tf, True), head, size=13.5, color=INK, bold=True)
        tf = textbox(s, px + 0.18, 3.44, pw - 0.36, 0.54)
        for b in bullets:
            p = para(tf, tf.paragraphs[0].runs == ())
            p.space_before = Pt(2)
            run(p, "•  ", size=8, color=c, bold=True)
            run(p, b, size=8, color=GREY)

    # --- the two arms, and which genes sit on each ---------------------------
    tf = textbox(s, M + 0.24, 4.10, lw - 0.48, 0.20)
    run(para(tf, True), "THE TWO ARMS  ·  WHERE OUR GENES SIT", size=8.5,
        color=SOFT, bold=True, spacing=0.8)

    arms = [("ARM 1  ·  ACTIVATION", "XBP1s ↑", AMBER, AMBER_FILL, AMBER_BR,
             "ER / secretory / proteostasis capacity",
             "literature- and HW2-derived component — not selected by the "
             "computational model"),
            ("ARM 2  ·  REPRESSION", "Akt1 ↓   +   Stk11 ↓", CORAL,
             CORAL_FILL, CORAL_BR,
             "growth / energy / biosynthetic regulation",
             "the top-ranked experimentally supported two-gene program · "
             "architecture level: an inducible repression module")]
    for i, (tag, genes, c, fill, br, module, note) in enumerate(arms):
        ax = M + 0.24 + i * (pw + pgap)
        block(s, ax, 4.30, pw, 1.02, fill, br)
        tf = textbox(s, ax + 0.18, 4.37, pw - 0.36, 0.20)
        run(para(tf, True), tag, size=8, color=c, bold=True, spacing=0.6)
        tf = textbox(s, ax + 0.18, 4.57, pw - 0.36, 0.28)
        run(para(tf, True), genes, size=15, color=INK, bold=True)
        tf = textbox(s, ax + 0.18, 4.86, pw - 0.36, 0.20)
        run(para(tf, True), module, size=8.5, color=INK, bold=True)
        tf = textbox(s, ax + 0.18, 5.05, pw - 0.36, 0.24)
        run(para(tf, True), note, size=7.5, color=GREY, italic=True)

    rule(s, M + 0.24, 5.48, lw - 0.48)

    # --- how the arms converge ------------------------------------------------
    chain = [("DOXYCYCLINE", AMBER, AMBER_FILL, AMBER_BR),
             ("BOTH ARMS ON", SLATE, SLATE_FILL, SLATE_BR),
             ("CHO PRODUCTION STATE", TEAL, TEAL_FILL, TEAL_BR),
             ("BISPECIFIC ANTIBODY", CORAL, CORAL_FILL, CORAL_BR)]
    gap = 0.22
    cwd = (lw - 0.48 - gap * 3) / 4
    bx = M + 0.24
    for i, (txt, c, fill, br) in enumerate(chain):
        sh = block(s, bx, 5.60, cwd, 0.40, fill, br)
        tf = sh.text_frame
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = tf.paragraphs[0]
        p.alignment = PP_ALIGN.CENTER
        run(p, txt, size=8.5, color=c, bold=True)
        bx += cwd
        if i < 3:
            arrow(s, bx + 0.03, 5.73, gap - 0.06, 0.14, SOFT)
            bx += gap

    tf = textbox(s, M + 0.24, 6.08, lw - 0.48, 0.20)
    run(para(tf, True),
        "The two arms act on different modules and do not replace each other; "
        "neither has been built or tested.", size=8, color=SOFT, italic=True)

    # --- design / build / test / learn ---------------------------------------
    rx = M + lw + 0.22
    rw = CW - lw - 0.22
    card(s, rx, 2.26, rw, 4.20, TEAL_FILL, TEAL_BR)
    label(s, rx + 0.22, 2.40, rw - 0.44, "DESIGN → BUILD → TEST → LEARN",
          TEAL)

    steps = [("01", "Design", "done", TEAL,
              "Computationally identify the production state and a "
              "candidate program."),
             ("02", "Build", "proposed", CORAL,
              "Translate it into a timed activation + repression "
              "architecture."),
             ("03", "Test", "future validation", AMBER,
              "Induced vs uninduced in fed-batch: viability, qP, final "
              "titre (g/L), correct assembly."),
             ("04", "Learn", "closes the loop", TEAL,
              "Measured outcomes become new perturbation evidence; the "
              "ranking updates.")]
    y = 2.66
    for num, head, flag, c, body in steps:
        numdot(s, rx + 0.42, y + 0.15, 0.34, num, c, size=9)
        tf = textbox(s, rx + 0.70, y, rw - 0.92, 0.22)
        run(para(tf, True), head, size=12, color=INK, bold=True)
        run(para(tf), "", size=1)
        tf2 = textbox(s, rx + 0.70, y + 0.22, rw - 0.92, 0.20)
        run(para(tf2, True), flag.upper(), size=7.5, color=c, bold=True,
            spacing=0.6)
        tf3 = textbox(s, rx + 0.70, y + 0.42, rw - 0.92, 0.34)
        run(para(tf3, True), body, size=8.5, color=GREY)
        y += 0.76

    label(s, rx + 0.22, 5.74, rw - 0.44, "AUTOMATION", CORAL, size=9)
    auto = ["public-data\npipeline", "program\nranking",
            "construct\nassembly", "plate-scale\nscreen"]
    agap = 0.12
    abw = (rw - 0.44 - agap * 3) / 4
    bx = rx + 0.22
    for i, txt in enumerate(auto):
        sh = block(s, bx, 5.96, abw, 0.40, WHITE, CORAL_BR)
        tf = sh.text_frame
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        tf.margin_left = tf.margin_right = Inches(0.03)
        p = tf.paragraphs[0]
        p.alignment = PP_ALIGN.CENTER
        p.line_spacing = 0.95
        run(p, txt, size=7.5, color=INK, bold=True)
        bx += abw
        if i < 3:
            arrow(s, bx + 0.015, 6.10, agap - 0.03, 0.12, SOFT)
            bx += agap

    # --- the manufacturing scale path, as icons ------------------------------
    shape(s, MSO_SHAPE.ROUNDED_RECTANGLE, M, 6.52, CW, 0.56, AMBER_FILL,
          AMBER_BR, width=1.25, radius=0.18)
    tf = textbox(s, M + 0.26, 6.68, 1.30, 0.24)
    run(para(tf, True), "S C A L E", size=9, color=AMBER, bold=True,
        spacing=1.0)

    steps = [("plate", "multiwell\nscreen", TEAL),
             ("flask", "shake-flask\nfed-batch", TEAL),
             ("reactor", "bench\nbioreactor", CORAL)]
    ix = M + 1.52
    for i, (kd, lab, c) in enumerate(steps):
        icon(s, kd, ix, 6.62, 0.36, c)
        tf = textbox(s, ix + 0.46, 6.62, 1.28, 0.38)
        pp = para(tf, True)
        pp.line_spacing = 0.92
        run(pp, lab, size=8.5, color=INK, bold=True)
        ix += 1.80
        if i < 2:
            arrow(s, ix - 0.16, 6.73, 0.14, 0.14, SOFT)

    vrule(s, ix + 0.02, 6.62, 0.36, AMBER_BR)
    icon(s, "vial", ix + 0.22, 6.62, 0.36, CORAL)
    tf = textbox(s, ix + 0.70, 6.70, CW - (ix - M) - 0.80, 0.24)
    run(para(tf, True),
        "more correctly assembled product per litre, per run",
        size=11, color=INK, bold=True)

    footer(s, 3)
    notes(s,
          "The computation says what state we want. It does not say when the "
          "cell should be in it — and timing matters, because you want "
          "biomass first and product second.\n\n"
          "So I am showing what the circuit does rather than the part map. "
          "Without doxycycline the construct is silent and the culture just "
          "grows. Add doxycycline and one inducer engages both arms, and the "
          "cell moves into the production state. The underlying design is a "
          "single doxycycline-inducible construct extended from my Week 2 "
          "build — the full part-level map is in the project page.\n\n"
          "The circuit needs two arms, because the computational program is "
          "mixed in direction. The activation arm is what I built in Week 2. "
          "The repression arm is what the computational result asks for: Akt1 "
          "and Stk11 down, under the same inducer. I specify it at "
          "architecture level only — a dCas9-based implementation is one "
          "future option, not a component I am claiming to have.\n\n"
          "Nothing here has been built or tested. The test is the next step, "
          "and it is a manufacturing test: qP, titre in grams per litre, and "
          "whether the product is correctly assembled. Then learn — those "
          "measurements become new perturbation evidence and the ranking "
          "updates.")
    return s


def main():
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)

    slide_one(prs)
    slide_two(prs)
    slide_three(prs)

    assert len(prs.slides) == 3, "the deck is capped at three slides"
    prs.save(OUT)
    print("wrote", OUT, "with", len(prs.slides), "slides")


if __name__ == "__main__":
    main()
