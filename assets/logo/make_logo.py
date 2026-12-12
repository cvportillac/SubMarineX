"""SubMarineX logo generator: icon, horizontal logos (dark/light backgrounds), favicon and GitHub social preview.

Concept: a sea surface (white wave) above a subsurface temperature record (white line) around its climatology (green dashed
line); the warm excursion is filled with the marine-heatwave categories and the cold one with the marine-cold-spell
categories (I-IV, Hobday et al. 2018 colours). The X of the wordmark keeps the warm-cold split. Text is converted to outlines (Inter, SIL Open Font License) so the
SVGs look the same everywhere. Writes every file next to this script; the app copies favicon.png, apple-touch-icon.png,
submarinex_icon.svg and submarinex_logo_dark.svg to 06_App/SubMarineX/www/.
Usage:  python assets/logo/make_logo.py   (needs fontTools and rsvg-convert; Inter .otf files in SMX_FONT_DIR)"""
import os, subprocess
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen

OUT = os.path.dirname(os.path.abspath(__file__))
FONT_DIR = os.environ.get("SMX_FONT_DIR", "/usr/share/fonts/opentype/inter")
F_BOLD = os.path.join(FONT_DIR, "Inter-ExtraBold.otf")
F_MED = os.path.join(FONT_DIR, "Inter-SemiBold.otf")

def text_path(text, font_file, size, x, y, tracking=0.0):
    """SVG path data of `text` (baseline at y), and its advance width."""
    f = TTFont(font_file); gs = f.getGlyphSet(); cmap = f.getBestCmap(); upm = f["head"].unitsPerEm
    s = size / upm; pen = SVGPathPen(gs); cx = 0.0
    for ch in text:
        g = cmap[ord(ch)]
        gs[g].draw(TransformPen(pen, (s, 0, 0, -s, x + cx, y)))
        cx += gs[g].width * s + tracking * size
    return pen.getCommands(), cx - tracking * size

DEFS = """
  <linearGradient id="bg" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#123647"/><stop offset="0.32" stop-color="#0D2230"/><stop offset="1" stop-color="#070C10"/></linearGradient>
  <linearGradient id="warm" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#FFC866"/><stop offset="0.45" stop-color="#FF6900"/><stop offset="1" stop-color="#B3121B"/></linearGradient>
  <linearGradient id="cold" x1="1" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#C7ECF2"/><stop offset="0.45" stop-color="#3D8BFD"/><stop offset="1" stop-color="#1F3D9E"/></linearGradient>
  <linearGradient id="xfill" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#FF8A3D"/><stop offset="0.49" stop-color="#E8553E"/><stop offset="0.51" stop-color="#3D8BFD"/><stop offset="1" stop-color="#5BC8F5"/></linearGradient>
  <linearGradient id="mhw" gradientUnits="userSpaceOnUse" x1="0" y1="300" x2="0" y2="150">
    <stop offset="0" stop-color="#FFC866"/><stop offset="0.26" stop-color="#FFC866"/><stop offset="0.26" stop-color="#FF6900"/>
    <stop offset="0.52" stop-color="#FF6900"/><stop offset="0.52" stop-color="#C21414"/><stop offset="0.76" stop-color="#C21414"/>
    <stop offset="0.76" stop-color="#5E0B0B"/><stop offset="1" stop-color="#5E0B0B"/></linearGradient>
  <linearGradient id="mcs" gradientUnits="userSpaceOnUse" x1="0" y1="300" x2="0" y2="440">
    <stop offset="0" stop-color="#C7ECF2"/><stop offset="0.27" stop-color="#C7ECF2"/><stop offset="0.27" stop-color="#85B7CC"/>
    <stop offset="0.54" stop-color="#85B7CC"/><stop offset="0.54" stop-color="#4A7AC8"/><stop offset="0.8" stop-color="#4A7AC8"/>
    <stop offset="0.8" stop-color="#2B3F9E"/><stop offset="1" stop-color="#2B3F9E"/></linearGradient>
  <clipPath id="card"><rect x="16" y="16" width="480" height="480" rx="108"/></clipPath>
  <clipPath id="sea"><path d="M16 150 L40 150 C 104 118, 168 118, 232 150 S 360 182, 472 144 L 496 144 L 496 496 L 16 496 Z"/></clipPath>
"""

def series():
    """Synthetic daily temperature anomaly: noise, one warm event (MHW) and one cold event (MCS)."""
    import math, random
    random.seed(7)
    xs = list(range(52, 462, 5)); base = 300; ys = []; n = 0.0
    for x in xs:
        n = 0.7 * n + random.gauss(0, 7)
        warm = -150 * math.exp(-((x - 178) / 38) ** 2) - 40 * math.exp(-((x - 120) / 14) ** 2)
        cold = 128 * math.exp(-((x - 352) / 44) ** 2) + 30 * math.exp(-((x - 410) / 12) ** 2)
        ys.append(base + n + warm + cold)
    return xs, ys, base

def icon_body():
    """Icon drawn in a 512 x 512 box: sea surface (white wave) over a subsurface temperature record whose warm excursion is
    filled by marine-heatwave categories (Hobday et al. 2018 colours) and its cold excursion by marine-cold-spell categories."""
    xs, ys, b = series()
    line = " ".join(f"{x},{y:.1f}" for x, y in zip(xs, ys))
    above = f"M{xs[0]},{b} " + " ".join(f"L{x},{min(y, b):.1f}" for x, y in zip(xs, ys)) + f" L{xs[-1]},{b} Z"
    below = f"M{xs[0]},{b} " + " ".join(f"L{x},{max(y, b):.1f}" for x, y in zip(xs, ys)) + f" L{xs[-1]},{b} Z"
    return f"""
  <rect x="16" y="16" width="480" height="480" rx="108" fill="url(#bg)"/>
  <g clip-path="url(#card)"><g clip-path="url(#sea)">
    <rect x="16" y="140" width="480" height="356" fill="#0A1A24" opacity="0.55"/>
    <g stroke="#1FB5C9" stroke-width="3" opacity="0.25" stroke-dasharray="2 12" stroke-linecap="round">
      <line x1="40" y1="372" x2="472" y2="372"/><line x1="40" y1="432" x2="472" y2="432"/>
    </g>
    <path d="{above}" fill="url(#mhw)"/>
    <path d="{below}" fill="url(#mcs)"/>
    <line x1="40" y1="{b}" x2="472" y2="{b}" stroke="#2ECC71" stroke-width="5" stroke-dasharray="14 9" stroke-linecap="round" opacity="0.9"/>
    <polyline points="{line}" fill="none" stroke="#FFFFFF" stroke-width="6" stroke-linejoin="round" stroke-linecap="round"/>
  </g></g>
  <path d="M40 150 C 104 118, 168 118, 232 150 S 360 182, 472 144" fill="none" stroke="#E6EDF0" stroke-width="12" stroke-linecap="round"/>
"""

def svg(w, h, body, bg=None):
    rect = f'<rect width="{w}" height="{h}" fill="{bg}"/>' if bg else ""
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}"><defs>{DEFS}</defs>{rect}{body}</svg>\n'

def wordmark(x, y, size, ink, muted, tagline=True):
    sub, w1 = text_path("SubMarine", F_BOLD, size, x, y, tracking=-0.02)
    xx, w2 = text_path("X", F_BOLD, size, x + w1 + 0.01 * size, y)
    out = f'<path d="{sub}" fill="{ink}"/><path d="{xx}" fill="url(#xfill)"/>'
    width = w1 + w2
    if tagline:
        tg, w3 = text_path("4D MARINE HEATWAVES AND COLD SPELLS", F_MED, size * 0.205, x + 3, y + size * 0.46, tracking=0.12)
        out += f'<path d="{tg}" fill="{muted}"/>'
        width = max(width, w3)
    return out, width

def logo(ink, muted, bg=None):
    s = 0.40                                                   # icon at 205 px high
    mark, w = wordmark(250, 152, 118, ink, muted)
    W = int(250 + w + 40)
    return svg(W, 240, f'<g transform="translate(18 18) scale({s})">{icon_body()}</g>{mark}', bg), W

write = lambda name, txt: open(os.path.join(OUT, name), "w").write(txt)
write("submarinex_icon.svg", svg(512, 512, icon_body()))
d, W = logo("#FFFFFF", "#8A9BA6"); write("submarinex_logo_dark.svg", d)     # for dark backgrounds
l, _ = logo("#0B1116", "#4A5A63"); write("submarinex_logo_light.svg", l)    # for light backgrounds
# GitHub social preview 1280 x 640 (dark)
mark, w = wordmark(0, 0, 150, "#FFFFFF", "#8A9BA6")
gx = (1280 - (330 + w)) / 2
soc = svg(1280, 640, f'''<rect width="1280" height="640" fill="#0B1116"/>
  <g transform="translate({gx:.0f} 175) scale(0.56)">{icon_body()}</g>
  <g transform="translate({gx + 330:.0f} 330)">{mark}</g>
  <path d="M0 600 C 213 570, 427 570, 640 600 S 1067 630, 1280 596 L1280 640 L0 640 Z" fill="#123647" opacity="0.6"/>''')
write("submarinex_social_preview.svg", soc)

def png(src, dst, w, h=None):
    cmd = ["rsvg-convert", "-w", str(w)] + (["-h", str(h)] if h else []) + ["-o", os.path.join(OUT, dst), os.path.join(OUT, src)]
    subprocess.run(cmd, check=True)
png("submarinex_icon.svg", "submarinex_icon_512.png", 512)
png("submarinex_icon.svg", "favicon.png", 64)
png("submarinex_icon.svg", "apple-touch-icon.png", 180)
png("submarinex_logo_dark.svg", "submarinex_logo_dark.png", 1200)
png("submarinex_social_preview.svg", "submarinex_social_preview.png", 1280, 640)
print("ok", W)
