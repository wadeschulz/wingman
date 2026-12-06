# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate the wingman logo SVGs into assets/. Output is deterministic.

    python scripts/generate_logo.py [OUT_DIR]
    python scripts/generate_logo.py --png     # also social-preview.png (needs Firefox on PATH)
"""

import argparse
import math
import random
import shutil
import subprocess
import sys
from pathlib import Path

DEFAULT_DIR = Path(__file__).resolve().parents[1] / "assets"

NAME="wingman"
INK="#1B1033"; WHITE="#FFFFFF"
PINK="#FF4FA3"; LIME="#C6FF3D"; LILAC="#B69CFF"; CYAN="#4DE1FF"; SUN="#FFD83D"
EYE=["#FF3B6B","#FF5C8A","#E02458","#FF4F7A","#FFD83D"]
CELLS=[PINK,CYAN,SUN,LILAC,"#7CFFB2"]
FONT="'Poppins','Rubik','Nunito','Arial Rounded MT Bold','DejaVu Sans',sans-serif"

def eye_cells(cx,cy,R,cell,gap,classes,seed,bias=0.55):
    rnd=random.Random(seed); step=cell+gap
    n=int(2*R/step)+2
    if n%2==0: n+=1
    half=n//2; cols=[]
    for c in range(n):
        d=abs(c-half)/max(half,1)
        base=classes[0] if rnd.random()<bias else rnd.choice(classes[1:])
        cons=0.98 if (c%3==0 and d<0.8) else (0.8 if d<0.55 else 0.55)
        cols.append((base,cons))
    out=[]
    for r in range(n):
        for c in range(n):
            x=cx+(c-half)*step-cell/2; y=cy+(r-half)*step-cell/2
            if math.hypot(x+cell/2-cx,y+cell/2-cy)>R-cell*0.2: continue
            base,cons=cols[c]
            col=base if (r==0 or rnd.random()<cons) else rnd.choice([k for k in classes if k!=base])
            out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{cell:.1f}" height="{cell:.1f}" rx="{cell*0.3:.1f}" fill="{col}"/>')
    return "".join(out)

def spark(x,y,r,fill=WHITE,rot=0):
    k=r*0.22
    return f'<path transform="rotate({rot} {x} {y})" d="M{x} {y-r} Q{x+k} {y-k} {x+r} {y} Q{x+k} {y+k} {x} {y+r} Q{x-k} {y+k} {x-r} {y} Q{x-k} {y-k} {x} {y-r} Z" fill="{fill}"/>'

def wing():
    return f'''<g>
<path d="M214 236 C116 140 18 188 38 290 C52 352 160 348 212 290 Z" fill="url(#wg)" fill-opacity=".85" stroke="{INK}" stroke-width="7" stroke-linejoin="round"/>
<g fill="none" stroke="{WHITE}" stroke-width="3.5" stroke-linecap="round" opacity=".85">
<path d="M208 242 C150 214 90 220 60 274"/>
<path d="M206 252 C160 252 110 276 88 318"/>
<path d="M204 262 C170 282 140 306 130 336"/>
</g>
<path d="M92 214 C70 226 56 250 54 270" fill="none" stroke="{WHITE}" stroke-width="6" stroke-linecap="round" opacity=".6"/>
</g>'''

def legs():
    paths=["M214 214 L170 198 L154 222","M208 250 L152 262 L142 292","M220 286 L182 322 L176 350"]
    s="".join(f'<path d="{p}"/>' for p in paths)
    return f'<g fill="none" stroke-linecap="round" stroke-linejoin="round"><g stroke="{INK}" stroke-width="15">{s}</g><g stroke="{LIME}" stroke-width="6.5">{s}</g></g>'

def fly(seed=5):
    s=[]
    s.append(f'''<defs>
<linearGradient id="wg" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="{CYAN}"/><stop offset=".5" stop-color="{LILAC}"/><stop offset="1" stop-color="{PINK}"/></linearGradient>
<radialGradient id="eg" cx=".4" cy=".35" r=".8"><stop offset="0" stop-color="#FF6F94"/><stop offset="1" stop-color="#B3123F"/></radialGradient>
<clipPath id="abd"><ellipse cx="256" cy="338" rx="50" ry="78"/></clipPath>
<filter id="sticker" x="-15%" y="-15%" width="130%" height="130%">
<feMorphology in="SourceAlpha" operator="dilate" radius="11" result="d"/>
<feFlood flood-color="{WHITE}" result="wf"/><feComposite in="wf" in2="d" operator="in" result="w"/>
<feGaussianBlur in="d" stdDeviation="7" result="b"/><feOffset in="b" dy="9" result="o"/>
<feFlood flood-color="#000" flood-opacity=".35" result="sf"/><feComposite in="sf" in2="o" operator="in" result="sh"/>
<feMerge><feMergeNode in="sh"/><feMergeNode in="w"/><feMergeNode in="SourceGraphic"/></feMerge>
</filter></defs>''')
    s.append('<g filter="url(#sticker)">')
    s.append(wing()); s.append(f'<g transform="translate(512 0) scale(-1 1)">{wing()}</g>')
    s.append(legs()); s.append(f'<g transform="translate(512 0) scale(-1 1)">{legs()}</g>')
    # abdomen
    s.append(f'<ellipse cx="256" cy="338" rx="50" ry="78" fill="{LIME}"/>')
    rnd=random.Random(seed); colx=[222,239,256,273,290]; colbase=[rnd.choice(CELLS) for _ in colx]
    bands=[]
    for y in range(290,420,30):
        bands.append(f'<rect x="196" y="{y}" width="120" height="18" fill="{INK}"/>')
        for x,b in zip(colx,colbase):
            col=b if rnd.random()<0.8 else rnd.choice(CELLS)
            bands.append(f'<rect x="{x-6}" y="{y+3}" width="12" height="12" rx="3.2" fill="{col}"/>')
    s.append(f'<g clip-path="url(#abd)">{"".join(bands)}</g>')
    s.append(f'<ellipse cx="256" cy="338" rx="50" ry="78" fill="none" stroke="{INK}" stroke-width="8"/>')
    s.append(f'<ellipse cx="236" cy="308" rx="9" ry="22" fill="{WHITE}" opacity=".35" transform="rotate(12 236 308)"/>')
    # thorax
    s.append(f'<circle cx="256" cy="246" r="54" fill="{LIME}" stroke="{INK}" stroke-width="8"/>')
    s.append(f'<ellipse cx="236" cy="222" rx="14" ry="22" fill="{WHITE}" opacity=".45" transform="rotate(25 236 222)"/>')
    # head
    s.append(f'<ellipse cx="256" cy="176" rx="70" ry="56" fill="{LIME}" stroke="{INK}" stroke-width="8"/>')
    # antennae
    s.append(f'<g stroke="{INK}" stroke-width="7" stroke-linecap="round" fill="none"><path d="M240 128 Q232 100 214 92"/><path d="M272 128 Q280 100 298 92"/></g>')
    s.append(f'<circle cx="212" cy="91" r="9" fill="{PINK}" stroke="{INK}" stroke-width="6"/><circle cx="300" cy="91" r="9" fill="{PINK}" stroke="{INK}" stroke-width="6"/>')
    # big glossy eyes with cell grids
    for ex in (220,292):
        s.append(f'<circle cx="{ex}" cy="168" r="40" fill="url(#eg)" stroke="{INK}" stroke-width="7"/>')
        s.append(f'<g opacity=".95">{eye_cells(ex,168,35,7.2,1.6,EYE,seed+ex)}</g>')
        s.append(f'<circle cx="{ex-12}" cy="154" r="9" fill="{WHITE}" opacity=".95"/><circle cx="{ex+10}" cy="182" r="4.5" fill="{WHITE}" opacity=".9"/>')
    # cheeks + smile
    s.append(f'<circle cx="196" cy="206" r="10" fill="{PINK}" opacity=".75"/><circle cx="316" cy="206" r="10" fill="{PINK}" opacity=".75"/>')
    s.append(f'<path d="M240 208 Q256 224 272 208" fill="none" stroke="{INK}" stroke-width="6" stroke-linecap="round"/>')
    s.append('</g>')
    return "\n".join(s)

def bg(w,h,rx=0):
    return f'''<defs><linearGradient id="bgg" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#4B1FA3"/><stop offset=".55" stop-color="#2A1166"/><stop offset="1" stop-color="{INK}"/></linearGradient></defs>
<rect width="{w}" height="{h}" rx="{rx}" fill="url(#bgg)"/>'''

def svg(w,h,body):
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{NAME}">\n<title>{NAME}</title>\n{body}</svg>\n'

def wordmark(x,y,size):
    return (f'<text x="{x+size*0.05:.0f}" y="{y+size*0.06:.0f}" font-family="{FONT}" font-size="{size}" font-weight="800" fill="{PINK}" letter-spacing="-2">{NAME}</text>\n'
            f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" font-weight="800" fill="{WHITE}" letter-spacing="-2">{NAME}</text>\n')

def icon(transparent=False):
    b="" if transparent else bg(512,512,112)
    b+=f'<g transform="translate(256 262) scale(0.98) translate(-256 -256)">{fly()}</g>\n'
    if not transparent:
        b+=spark(70,92,22,SUN)+spark(450,120,16,CYAN,12)+spark(432,430,24,WHITE)+spark(78,420,13,PINK)
    return svg(512,512,b)

def lockup(w=1000,h=300):
    b=bg(w,h)
    b+=f'<g transform="translate({h*0.5:.0f} {h*0.52:.0f}) rotate(-10) scale({h/540:.3f}) translate(-256 -256)">{fly()}</g>\n'
    b+=spark(h*0.93,h*0.2,18,SUN)+spark(h*0.08,h*0.82,12,CYAN)+spark(w-70,h*0.22,16,WHITE,10)
    b+=wordmark(h+10,h*0.60,128)
    return svg(w,h,b)

def banner(w=1280,h=640):
    b=bg(w,h)
    b+=f'<g transform="translate({w-285} {h/2+6:.0f}) rotate(-14) scale(1.08) translate(-256 -256)">{fly()}</g>\n'
    b+=spark(w-70,86,26,SUN)+spark(w-520,110,16,CYAN,10)+spark(w-70,h-90,18,WHITE)+spark(70,h-80,14,PINK)+spark(w-520,h-110,12,SUN)
    b+=wordmark(90,h*0.56,120)
    return svg(w,h,b)

# filename -> (builder, where it is used)
LOGOS = {
    "logo-icon.svg": (icon, "app page icon; square repo avatar"),
    "logo-icon-transparent.svg": (lambda: icon(True), "app sidebar logo when collapsed"),
    "logo-lockup.svg": (lockup, "app sidebar logo; README header"),
    "social-preview.svg": (banner, "source for social-preview.png"),
}
PREVIEW_SIZE = (1280, 640)


def render_png(svg, png, size):
    """Screenshot an SVG with headless Firefox.

    A browser is used because the logo relies on SVG filters (the white sticker
    outline and shadow) that cairo-based converters such as cairosvg drop.
    """
    firefox = shutil.which("firefox")
    if firefox is None:
        raise RuntimeError("--png needs Firefox on PATH")
    subprocess.run(
        [firefox, "--headless", "--screenshot", str(png.resolve()),
         f"--window-size={size[0]},{size[1]}", svg.resolve().as_uri()],
        check=True, capture_output=True, timeout=120,
    )
    if not png.is_file():
        raise RuntimeError(f"Firefox did not write {png}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", nargs="?", type=Path, default=DEFAULT_DIR,
                        help="output directory (default: assets/ in the repository root)")
    parser.add_argument("--png", action="store_true",
                        help="also render social-preview.png (GitHub does not accept SVG)")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, (build, use) in LOGOS.items():
        (args.out / name).write_text(build(), encoding="utf-8")
        print(f"{args.out / name}  ({use})")
    if args.png:
        png = args.out / "social-preview.png"
        try:
            render_png(args.out / "social-preview.svg", png, PREVIEW_SIZE)
        except (RuntimeError, subprocess.SubprocessError) as e:
            print(f"error: {e}", file=sys.stderr)
            return 1
        print(f"{png}  (repo social preview; upload in the GitHub repository settings)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
