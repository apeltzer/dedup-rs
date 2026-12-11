#!/usr/bin/env python3
"""Draws the dedup-rs logo: a crab, after Ferris (the Rust mascot, CC0), holding one DNA
read in its claws while the duplicate copies fade away below it.

Writes logo.svg (square icon) and logo-wordmark.svg (icon and name) next to this script.
Render PNGs with: rsvg-convert -w 512 logo.svg -o logo.png
"""
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent

SHELL_LIGHT = "#FF8A3D"
SHELL_DARK = "#E2520A"
LIMB = "#C2410C"
INK = "#1B1F2A"
BACKGROUND = "#1E2230"
STRAND_A = "#2DD4BF"
STRAND_B = "#60A5FA"
RUNG = "#E2E8F0"
GHOST = "#94A3B8"


def f(x):
    return f"{x:.1f}".rstrip("0").rstrip(".")


def helix(x0, x1, cy, amp, period):
    """Two strands as smooth paths, and the rungs between them."""
    n = 160
    pts_a, pts_b = [], []
    for i in range(n + 1):
        x = x0 + (x1 - x0) * i / n
        s = math.sin(2 * math.pi * (x - x0) / period)
        pts_a.append((x, cy - amp * s))
        pts_b.append((x, cy + amp * s))
    path = lambda pts: "M" + " L".join(f"{f(x)},{f(y)}" for x, y in pts)
    rungs = []
    step = period / 6
    x = x0 + step / 2
    while x < x1:
        s = math.sin(2 * math.pi * (x - x0) / period)
        if abs(s) > 0.3:
            rungs.append(
                f'<line x1="{f(x)}" y1="{f(cy - amp * s)}" x2="{f(x)}" y2="{f(cy + amp * s)}"/>'
            )
        x += step
    return path(pts_a), path(pts_b), rungs


def bezier(p0, p1, p2, p3, t):
    u = 1 - t
    return tuple(
        u**3 * a + 3 * u * u * t * b + 3 * u * t * t * c + t**3 * d
        for a, b, c, d in zip(p0, p1, p2, p3)
    )


def spikes(curves, count, size):
    """Small triangles pointing outwards along the top of the shell."""
    out = []
    for k in range(count):
        t_all = (k + 0.5) / count
        seg = min(int(t_all * len(curves)), len(curves) - 1)
        t = t_all * len(curves) - seg
        p = bezier(*curves[seg], t)
        q = bezier(*curves[seg], min(t + 0.01, 1.0))
        dx, dy = q[0] - p[0], q[1] - p[1]
        norm = math.hypot(dx, dy)
        tx, ty = dx / norm, dy / norm
        nx, ny = ty, -tx  # outward (up) for a left-to-right top curve
        w = size * 0.75
        a = (p[0] - tx * w + nx * -3, p[1] - ty * w + ny * -3)
        b = (p[0] + tx * w + nx * -3, p[1] + ty * w + ny * -3)
        c = (p[0] + nx * size, p[1] + ny * size)
        out.append(f'<path d="M{f(a[0])},{f(a[1])} L{f(c[0])},{f(c[1])} L{f(b[0])},{f(b[1])} Z"/>')
    return out


def claw(cx, cy, r, facing_deg, mouth_deg):
    """A pincer: a disc with a wedge cut out, opening towards facing_deg."""
    a1 = math.radians(facing_deg + mouth_deg / 2)
    a2 = math.radians(facing_deg - mouth_deg / 2)
    p1 = (cx + r * math.cos(a1), cy + r * math.sin(a1))
    p2 = (cx + r * math.cos(a2), cy + r * math.sin(a2))
    inner = (cx + r * 0.18 * math.cos(math.radians(facing_deg)), cy + r * 0.18 * math.sin(math.radians(facing_deg)))
    return (
        f'<path d="M{f(inner[0])},{f(inner[1])} L{f(p1[0])},{f(p1[1])} '
        f'A{f(r)},{f(r)} 0 1 1 {f(p2[0])},{f(p2[1])} Z"/>'
    )


def icon_body():
    """The icon's drawing in a 512 x 512 box (without background)."""
    parts = []
    # Duplicate reads: dashed ghosts of the kept one, fading out.
    for i, (y, opacity) in enumerate([(184, 0.55), (214, 0.3)]):
        parts.append(
            f'<rect x="{150 + 6 * i}" y="{y}" width="{212 - 12 * i}" height="16" rx="8" fill="none" '
            f'stroke="{GHOST}" stroke-width="3.5" stroke-dasharray="9 7" opacity="{opacity}"/>'
        )

    # Legs, behind the shell.
    legs_left = [
        [(158, 352), (116, 364), (100, 398)],
        [(166, 370), (132, 392), (124, 426)],
        [(190, 384), (168, 412), (166, 444)],
    ]
    leg_paths = []
    for leg in legs_left:
        for side in (1, -1):
            pts = [(x if side == 1 else 512 - x, y) for x, y in leg]
            leg_paths.append("M" + " L".join(f"{f(x)},{f(y)}" for x, y in pts))
    parts.append(
        f'<g fill="none" stroke="{LIMB}" stroke-width="15" stroke-linecap="round" stroke-linejoin="round">'
        + "".join(f'<path d="{d}"/>' for d in leg_paths)
        + "</g>"
    )

    # Arms up to the claws.
    parts.append(
        f'<g fill="none" stroke="{LIMB}" stroke-width="17" stroke-linecap="round" stroke-linejoin="round">'
        f'<path d="M168,318 Q118,282 104,196"/><path d="M344,318 Q394,282 408,196"/></g>'
    )

    # Shell: a wide dome with spikes along its top.
    top = [
        ((136, 338), (136, 282), (190, 258), (256, 258)),
        ((256, 258), (322, 258), (376, 282), (376, 338)),
    ]
    shell = (
        "M136,338 C136,282 190,258 256,258 C322,258 376,282 376,338 "
        "C376,376 326,394 256,394 C186,394 136,376 136,338 Z"
    )
    parts.append(f'<g fill="url(#shell)">' + "".join(spikes(top, 9, 17)) + "</g>")
    parts.append(f'<path d="{shell}" fill="url(#shell)"/>')
    # a soft highlight on the shell
    parts.append(
        '<path d="M170,312 C178,286 214,272 256,272 C298,272 334,286 342,312" fill="none" '
        'stroke="#FFFFFF" stroke-opacity="0.18" stroke-width="8" stroke-linecap="round"/>'
    )

    # Face.
    for cx in (222, 290):
        parts.append(f'<circle cx="{cx}" cy="318" r="17" fill="{INK}"/>')
        parts.append(f'<circle cx="{cx - 6}" cy="312" r="6" fill="#FFFFFF"/>')
    parts.append(f'<path d="M238,350 Q256,374 274,350 Z" fill="{INK}"/>')

    # Claws, holding the kept read.
    parts.append(
        '<g fill="url(#shell)">'
        + claw(100, 150, 34, -10, 64)
        + claw(412, 150, 34, 190, 64)
        + "</g>"
    )

    # The kept read: a short double helix between the claws.
    a, b, rungs = helix(118, 394, 142, 20, 69)
    parts.append(
        f'<g stroke="{RUNG}" stroke-opacity="0.75" stroke-width="4" stroke-linecap="round">'
        + "".join(rungs)
        + "</g>"
    )
    parts.append(f'<path d="{b}" fill="none" stroke="{STRAND_B}" stroke-width="9" stroke-linecap="round"/>')
    parts.append(f'<path d="{a}" fill="none" stroke="{STRAND_A}" stroke-width="9" stroke-linecap="round"/>')
    return "\n    ".join(parts)


DEFS = f"""<defs>
    <linearGradient id="shell" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="{SHELL_LIGHT}"/>
      <stop offset="1" stop-color="{SHELL_DARK}"/>
    </linearGradient>
  </defs>"""


def logo_svg():
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512" width="512" height="512" role="img" aria-label="dedup-rs logo">
  <title>dedup-rs</title>
  {DEFS}
  <circle cx="256" cy="256" r="250" fill="{BACKGROUND}"/>
  <g>
    {icon_body()}
  </g>
</svg>
"""


def wordmark_svg():
    font = "'JetBrains Mono', 'Fira Code', ui-monospace, SFMono-Regular, Menlo, Consolas, monospace"
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1280 400" width="1280" height="400" role="img" aria-label="dedup-rs: PCR duplicate removal for ancient DNA">
  <title>dedup-rs</title>
  {DEFS}
  <rect width="1280" height="400" rx="36" fill="{BACKGROUND}"/>
  <g transform="translate(28,8) scale(0.75)">
    {icon_body()}
  </g>
  <text x="452" y="214" font-family="{font}" font-weight="700" font-size="132" fill="#F1F5F9" letter-spacing="-2">dedup<tspan fill="{SHELL_LIGHT}">-rs</tspan></text>
  <text x="458" y="280" font-family="{font}" font-size="31" fill="{GHOST}">PCR duplicate removal for ancient DNA</text>
</svg>
"""


if __name__ == "__main__":
    (HERE / "logo.svg").write_text(logo_svg())
    (HERE / "logo-wordmark.svg").write_text(wordmark_svg())
    print("wrote logo.svg and logo-wordmark.svg")
