"""Generate FragmentMapper application icons (.png, .ico, .icns) from icon/icon_fragmentmapper.png.

Uses the native RGBA transparency of icon/icon_fragmentmapper.png (or flood-fills
white corners if falling back to JPEG), trims to the squircle bounds, and adds standard
macOS/Windows icon padding.
"""
from __future__ import annotations

import os
from collections import deque

import numpy as np
from PIL import Image
from scipy.ndimage import binary_erosion, binary_fill_holes, gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
SRC_PNG = os.path.join(ROOT, "icon", "icon_fragmentmapper.png")
SRC_JPG = os.path.join(ROOT, "icon", "icon_fragmentmapper.jpeg")
RES_DIR = os.path.join(ROOT, "fragmentmapper", "resources")
DOCS_IMG_DIR = os.path.join(ROOT, "docs", "images")


def prepare_icon(src_path: str, size: int = 1024) -> Image.Image:
    """Prepare a clean RGBA squircle icon with smooth transparent corners."""
    im = Image.open(src_path).convert("RGBA")
    arr = np.array(im, dtype=np.float32)
    rgb = arr[:, :, :3]
    alpha_in = arr[:, :, 3]
    h, w = alpha_in.shape

    # Check whether the source image already has transparent corners
    if alpha_in[0, 0] < 16 and alpha_in[0, -1] < 16 and alpha_in[-1, 0] < 16:
        # Clean any stray low-alpha edge speckles from the existing alpha mask
        fg = binary_fill_holes(alpha_in > 128)
        fg_clean = binary_erosion(fg, iterations=2)
        alpha = gaussian_filter(fg_clean.astype(np.float32) * 255.0, sigma=1.0)
        alpha = np.where(alpha < 8.0, 0.0, np.clip(alpha * 1.04, 0.0, 255.0))
    else:
        # JPEG / opaque white background fallback: flood-fill from image borders
        whiteness_dist = np.linalg.norm(255.0 - rgb, axis=2)
        bg_threshold = 75.0
        visited = np.zeros((h, w), dtype=bool)
        q: deque[tuple[int, int]] = deque()
        for x in range(w):
            for y in (0, h - 1):
                if whiteness_dist[y, x] < bg_threshold and not visited[y, x]:
                    visited[y, x] = True
                    q.append((y, x))
        for y in range(h):
            for x in (0, w - 1):
                if whiteness_dist[y, x] < bg_threshold and not visited[y, x]:
                    visited[y, x] = True
                    q.append((y, x))
        while q:
            cy, cx = q.popleft()
            for ny, nx in ((cy - 1, cx), (cy + 1, cx), (cy, cx - 1), (cy, cx + 1)):
                if 0 <= ny < h and 0 <= nx < w and not visited[ny, nx]:
                    if whiteness_dist[ny, nx] < bg_threshold:
                        visited[ny, nx] = True
                        q.append((ny, nx))
        fg = binary_fill_holes(~visited)
        fg_clean = binary_erosion(fg, iterations=2)
        alpha = gaussian_filter(fg_clean.astype(np.float32) * 255.0, sigma=1.0)
        alpha = np.where(alpha < 8.0, 0.0, np.clip(alpha * 1.04, 0.0, 255.0))

    out = arr.copy()
    out[:, :, 3] = alpha
    out[out[:, :, 3] == 0, :3] = 0

    ys, xs = np.where(out[:, :, 3] > 8)
    y0, y1 = int(ys.min()), int(ys.max()) + 1
    x0, x1 = int(xs.min()), int(xs.max()) + 1
    cropped = Image.fromarray(out[y0:y1, x0:x1].astype(np.uint8), mode="RGBA")

    canvas = Image.new("RGBA", (size, size), (0, 0, 0, 0))
    pad = int(round(size * 0.045))
    inner = size - 2 * pad
    resized = cropped.resize((inner, inner), Image.Resampling.LANCZOS)
    canvas.paste(resized, (pad, pad), resized)
    return canvas


def main() -> None:
    src = SRC_PNG if os.path.exists(SRC_PNG) else SRC_JPG
    if not os.path.exists(src):
        raise FileNotFoundError(f"Icon source not found at {SRC_PNG} or {SRC_JPG}")

    os.makedirs(RES_DIR, exist_ok=True)
    os.makedirs(DOCS_IMG_DIR, exist_ok=True)

    master = prepare_icon(src, size=1024)

    master.resize((512, 512), Image.Resampling.LANCZOS).save(os.path.join(RES_DIR, "icon.png"))
    master.resize((256, 256), Image.Resampling.LANCZOS).save(os.path.join(DOCS_IMG_DIR, "app_icon.png"))
    master.resize((512, 512), Image.Resampling.LANCZOS).save(os.path.join(HERE, "icon_512.png"))
    master.save(
        os.path.join(HERE, "icon.ico"),
        sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)],
    )
    master.save(os.path.join(HERE, "icon.icns"))
    print("FragmentMapper icons generated successfully.")


if __name__ == "__main__":
    main()
