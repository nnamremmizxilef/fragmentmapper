"""Generate the minimal macOS-style FragmentMapper application icon (.png, .ico, .icns).

Renders a precision 4x-supersampled Apple-style graphite-slate squircle icon with
subtle brushed metallic depth, crisp architectural bin hairlines, a clean baseline
axis, and three slender capillary-electrophoresis trace peaks.
"""
from __future__ import annotations

import math
import os
from typing import Tuple

import numpy as np
from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
RES_DIR = os.path.join(ROOT, "fragmentmapper", "resources")
DOCS_IMG_DIR = os.path.join(ROOT, "docs", "images")
ICON_DIR = os.path.join(ROOT, "icon")


def _squircle_mask(dim: int, pad_frac: float = 0.055, exp_n: float = 4.6) -> np.ndarray:
    """Continuous-curvature Apple superellipse mask in [0, 255]."""
    lin = np.linspace(-1.0, 1.0, dim, dtype=np.float64)
    scale = 1.0 - 2.0 * pad_frac
    u = lin / (scale / 1.0)
    gx, gy = np.meshgrid(u, u)
    # Continuous superellipse distance: <= 1 inside
    r = (np.abs(gx) ** exp_n + np.abs(gy) ** exp_n) ** (1.0 / exp_n)
    # Smooth 1.5-pixel anti-aliased edge in supersampled space
    px_w = 2.2 / dim
    alpha = np.clip((1.0 - r) / px_w + 0.5, 0.0, 1.0)
    return alpha


def render_icon(size: int = 1024) -> Image.Image:
    ss = 3
    dim = size * ss

    # 1. Brushed graphite-slate vertical gradient background (Apple Pro dark slate)
    lin_y = np.linspace(0.0, 1.0, dim, dtype=np.float64)[:, None]
    lin_x = np.linspace(-1.0, 1.0, dim, dtype=np.float64)[None, :]
    radial = np.clip(1.0 - 0.32 * (lin_x ** 2 + (lin_y - 0.22) ** 2), 0.65, 1.0)

    top_rgb = np.array([58.0, 61.0, 68.0])[None, None, :]
    bot_rgb = np.array([30.0, 32.0, 37.0])[None, None, :]
    bg_rgb = (top_rgb * (1.0 - lin_y[:, :, None]) + bot_rgb * lin_y[:, :, None]) * radial[:, :, None]
    bg_arr = np.zeros((dim, dim, 4), dtype=np.uint8)
    bg_arr[:, :, :3] = np.clip(np.rint(bg_rgb), 0, 255).astype(np.uint8)
    bg_arr[:, :, 3] = 255
    img = Image.fromarray(bg_arr, mode="RGBA")

    # 2. Architectural grid & allele bin columns
    overlay = Image.new("RGBA", (dim, dim), (0, 0, 0, 0))
    d = ImageDraw.Draw(overlay)

    x_left = int(dim * 0.165)
    x_right = int(dim * 0.855)
    y_top = int(dim * 0.19)
    y_base = int(dim * 0.775)

    # Subtle vertical allele-bin bands centered exactly on the three main peaks
    for cu in (0.245, 0.535, 0.805):
        cx = x_left + (x_right - x_left) * cu
        bw = dim * 0.028
        bx0, bx1 = int(cx - bw), int(cx + bw)
        d.rectangle([bx0, y_top, bx1, y_base], fill=(255, 255, 255, 16))
        d.line([(bx0, y_top), (bx0, y_base)], fill=(255, 255, 255, 30), width=max(1, ss))
        d.line([(bx1, y_top), (bx1, y_base)], fill=(255, 255, 255, 30), width=max(1, ss))

    # Subtle horizontal reference hairlines
    for frac in (0.34, 0.50, 0.65):
        yy = int(dim * frac)
        d.line([(x_left, yy), (x_right, yy)], fill=(255, 255, 255, 18), width=max(1, ss))

    img = Image.alpha_composite(img, overlay)

    # 3. Slender, realistic capillary-electrophoresis trace peaks + subtle under-curve fill
    xs = np.linspace(x_left, x_right, 900)
    u = (xs - x_left) / (x_right - x_left)

    # (center_u, height_frac, width_u, stutter_ratio, stroke_rgba, fill_rgba)
    peaks = [
        (0.245, 0.39, 0.032, 0.11, (94, 168, 255, 250), (94, 168, 255, 42)),   # Refined steel-blue
        (0.535, 0.56, 0.034, 0.09, (68, 208, 128, 250), (68, 208, 128, 40)),   # Muted sage-emerald
        (0.805, 0.31, 0.033, 0.08, (242, 112, 98, 248), (242, 112, 98, 38)),   # Refined coral-red
    ]

    span_h = y_base - int(dim * 0.14)
    stroke_w = max(2, int(round(dim * 0.0145)))

    for cu, h_frac, wu, stut, s_col, f_col in peaks:
        # Main Gaussian peak + subtle -1 repeat stutter shoulder on the left
        main_env = h_frac * np.exp(-0.5 * ((u - cu) / wu) ** 2)
        stut_env = (h_frac * stut) * np.exp(-0.5 * ((u - (cu - 2.4 * wu)) / (0.80 * wu)) ** 2)
        tot_env = main_env + stut_env
        active = np.where(tot_env > 0.003)[0]
        if len(active) < 2:
            continue
        i0, i1 = int(active[0]), int(active[-1])
        pxs = xs[i0 : i1 + 1]
        pys = y_base - span_h * tot_env[i0 : i1 + 1]

        layer = Image.new("RGBA", (dim, dim), (0, 0, 0, 0))
        ld = ImageDraw.Draw(layer)
        poly = [(float(pxs[0]), float(y_base))] + list(zip(pxs.tolist(), pys.tolist())) + [(float(pxs[-1]), float(y_base))]
        ld.polygon(poly, fill=f_col)
        pts = list(zip(pxs.tolist(), pys.tolist()))
        ld.line(pts, fill=s_col, width=stroke_w, joint="curve")
        img = Image.alpha_composite(img, layer)

    # 4. Crisp L-shaped scientific axes & micro-ticks
    axes_layer = Image.new("RGBA", (dim, dim), (0, 0, 0, 0))
    ad = ImageDraw.Draw(axes_layer)
    ax_w = max(2, int(round(dim * 0.011)))
    tick_w = max(2, int(round(dim * 0.008)))
    ax_col = (228, 230, 235, 235)

    ad.line([(x_left, int(dim * 0.20)), (x_left, y_base)], fill=ax_col, width=ax_w)
    ad.line([(x_left, y_base), (x_right, y_base)], fill=ax_col, width=ax_w)

    tick_len = int(dim * 0.022)
    for tx_frac in (0.245, 0.39, 0.535, 0.67, 0.805):
        tx = int(x_left + (x_right - x_left) * tx_frac)
        ad.line([(tx, y_base), (tx, y_base + tick_len)], fill=(195, 198, 206, 210), width=tick_w)
    for ty_frac in (0.34, 0.50, 0.65):
        ty = int(dim * ty_frac)
        ad.line([(x_left - tick_len, ty), (x_left, ty)], fill=(195, 198, 206, 210), width=tick_w)

    img = Image.alpha_composite(img, axes_layer)

    # 5. Apply continuous-curvature Apple squircle alpha mask + subtle 1px inner metallic rim
    sq_alpha = _squircle_mask(dim, pad_frac=0.055, exp_n=4.6)
    rim_outer = _squircle_mask(dim, pad_frac=0.055, exp_n=4.6)
    rim_inner = _squircle_mask(dim, pad_frac=0.060, exp_n=4.6)
    rim_band = np.clip(rim_outer - rim_inner, 0.0, 1.0) * (1.0 - 0.55 * lin_y)

    arr = np.array(img, dtype=np.float64)
    for c in range(3):
        arr[:, :, c] = np.clip(arr[:, :, c] + rim_band * 65.0, 0.0, 255.0)
    arr[:, :, 3] = np.clip(np.rint(sq_alpha * 255.0), 0.0, 255.0)
    arr[arr[:, :, 3] == 0, :3] = 0

    hi = Image.fromarray(arr.astype(np.uint8), mode="RGBA")
    return hi.resize((size, size), Image.Resampling.LANCZOS)


def _render_chevron(direction: str, color_rgba: Tuple[int, int, int, int], size: int = 24) -> Image.Image:
    """Render a crisp 2x-supersampled up/down chevron PNG for QSpinBox and QComboBox controls."""
    ss = 3
    dim = size * ss
    im = Image.new("RGBA", (dim, dim), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    w = max(2, int(round(dim * 0.13)))
    if direction == "up":
        pts = [(dim * 0.24, dim * 0.64), (dim * 0.50, dim * 0.34), (dim * 0.76, dim * 0.64)]
    else:
        pts = [(dim * 0.24, dim * 0.36), (dim * 0.50, dim * 0.66), (dim * 0.76, dim * 0.36)]
    d.line(pts, fill=color_rgba, width=w, joint="curve")
    return im.resize((size, size), Image.Resampling.LANCZOS)


def main() -> None:
    os.makedirs(RES_DIR, exist_ok=True)
    os.makedirs(DOCS_IMG_DIR, exist_ok=True)
    os.makedirs(ICON_DIR, exist_ok=True)

    master = render_icon(size=1024)

    master.save(os.path.join(ICON_DIR, "icon_fragmentmapper.png"))
    master.resize((512, 512), Image.Resampling.LANCZOS).save(os.path.join(RES_DIR, "icon.png"))
    master.resize((256, 256), Image.Resampling.LANCZOS).save(os.path.join(DOCS_IMG_DIR, "app_icon.png"))
    master.resize((512, 512), Image.Resampling.LANCZOS).save(os.path.join(HERE, "icon_512.png"))
    master.save(
        os.path.join(HERE, "icon.ico"),
        sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)],
    )
    try:
        master.save(os.path.join(HERE, "icon.icns"))
    except Exception:
        pass

    # Crisp UI chevron assets for QSpinBox, QDoubleSpinBox, and QComboBox (light & dark themes)
    _render_chevron("up", (58, 58, 60, 240)).save(os.path.join(RES_DIR, "chevron_up.png"))
    _render_chevron("down", (58, 58, 60, 240)).save(os.path.join(RES_DIR, "chevron_down.png"))
    _render_chevron("up", (174, 174, 178, 220)).save(os.path.join(RES_DIR, "chevron_up_disabled.png"))
    _render_chevron("down", (174, 174, 178, 220)).save(os.path.join(RES_DIR, "chevron_down_disabled.png"))
    _render_chevron("up", (226, 226, 232, 240)).save(os.path.join(RES_DIR, "chevron_up_dark.png"))
    _render_chevron("down", (226, 226, 232, 240)).save(os.path.join(RES_DIR, "chevron_down_dark.png"))
    _render_chevron("up", (112, 112, 120, 210)).save(os.path.join(RES_DIR, "chevron_up_dark_disabled.png"))
    _render_chevron("down", (112, 112, 120, 210)).save(os.path.join(RES_DIR, "chevron_down_dark_disabled.png"))
    print("Minimal macOS-style FragmentMapper icons and UI chevrons generated.")


if __name__ == "__main__":
    main()
