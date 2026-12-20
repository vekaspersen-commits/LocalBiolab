#!/usr/bin/env python3
"""Generate LocalBiolab Windows .ico and NSIS Modern UI 2 wizard bitmaps using stdlib only."""

from __future__ import annotations

import math
import struct
import zlib
from pathlib import Path

ASSETS_DIR = Path(__file__).resolve().parent


def _blend(bg: tuple[int, int, int], fg: tuple[int, int, int], alpha: float) -> tuple[int, int, int]:
    a = max(0.0, min(1.0, alpha))
    return (
        int(round(bg[0] * (1.0 - a) + fg[0] * a)),
        int(round(bg[1] * (1.0 - a) + fg[1] * a)),
        int(round(bg[2] * (1.0 - a) + fg[2] * a)),
    )


def _dist_point_to_segment(px: float, py: float, x1: float, y1: float, x2: float, y2: float) -> float:
    dx, dy = x2 - x1, y2 - y1
    seg_len_sq = dx * dx + dy * dy
    if seg_len_sq == 0.0:
        return math.hypot(px - x1, py - y1)
    t = max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / seg_len_sq))
    proj_x = x1 + t * dx
    proj_y = y1 + t * dy
    return math.hypot(px - proj_x, py - proj_y)


def _aa_coverage(dist: float, radius: float, feather: float = 1.2) -> float:
    if dist <= radius - feather * 0.5:
        return 1.0
    if dist >= radius + feather * 0.5:
        return 0.0
    return (radius + feather * 0.5 - dist) / feather


def render_brand_rgba(size: int) -> bytearray:
    """Render an RGBA image of the LocalBiolab Obsidian Bio-Bench 3-node emerald mark."""
    buf = bytearray(size * size * 4)
    bg_top = (19, 27, 34)
    bg_bot = (12, 17, 22)
    border_col = (16, 185, 129)
    emerald = (16, 185, 129)
    dim_emerald = (12, 124, 88)
    bright = (52, 211, 153)

    cx, cy = size * 0.5, size * 0.5
    pad = size * 0.06
    corner_r = size * 0.22
    half_box = size * 0.5 - pad - corner_r

    # Three molecular nodes matching desktop/src/icons.rs proportions
    top = (cx, cy - size * 0.23)
    left = (cx - size * 0.24, cy + size * 0.17)
    right = (cx + size * 0.24, cy + size * 0.17)
    node_r = max(1.6, size * 0.105)
    line_r = max(0.8, size * 0.036)

    for y in range(size):
        gy = y / max(1, size - 1)
        grad_bg = _blend(bg_top, bg_bot, gy)
        for x in range(size):
            px, py = x + 0.5, y + 0.5
            # Rounded-square SDF
            qx = abs(px - cx) - half_box
            qy = abs(py - cy) - half_box
            out_d = math.hypot(max(qx, 0.0), max(qy, 0.0)) + min(max(qx, qy), 0.0) - corner_r
            outer_alpha = _aa_coverage(out_d, 0.0, 1.25)
            if outer_alpha <= 0.0:
                continue

            rgb = grad_bg
            # Subtle inner rim highlight
            rim_dist = abs(out_d + max(1.0, size * 0.02))
            rim_alpha = _aa_coverage(rim_dist, max(0.5, size * 0.014), 1.0) * 0.35
            rgb = _blend(rgb, border_col, rim_alpha)

            # Bottom subtle bond (left -> right)
            d_lr = _dist_point_to_segment(px, py, *left, *right)
            rgb = _blend(rgb, dim_emerald, _aa_coverage(d_lr, line_r * 0.85, 1.1) * 0.85)

            # Primary bonds (left -> top, top -> right)
            d_lt = _dist_point_to_segment(px, py, *left, *top)
            d_tr = _dist_point_to_segment(px, py, *top, *right)
            rgb = _blend(rgb, emerald, _aa_coverage(min(d_lt, d_tr), line_r, 1.1))

            # Nodes
            for (nx, ny) in (top, left, right):
                nd = math.hypot(px - nx, py - ny)
                n_alpha = _aa_coverage(nd, node_r, 1.15)
                if n_alpha > 0.0:
                    rgb = _blend(rgb, emerald, n_alpha)
                    inner_alpha = _aa_coverage(nd, node_r * 0.44, 1.0) * 0.9
                    rgb = _blend(rgb, bright, inner_alpha)

            idx = (y * size + x) * 4
            buf[idx] = rgb[0]
            buf[idx + 1] = rgb[1]
            buf[idx + 2] = rgb[2]
            buf[idx + 3] = int(round(outer_alpha * 255))

    return buf


def _png_chunk(tag: bytes, data: bytes) -> bytes:
    crc = zlib.crc32(tag + data) & 0xFFFFFFFF
    return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", crc)


def encode_png_rgba(width: int, height: int, rgba: bytes) -> bytes:
    raw = bytearray()
    stride = width * 4
    for y in range(height):
        raw.append(0)
        raw.extend(rgba[y * stride : (y + 1) * stride])
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 6, 0, 0, 0)
    idat = zlib.compress(bytes(raw), level=9)
    return (
        b"\x89PNG\r\n\x1a\n"
        + _png_chunk(b"IHDR", ihdr)
        + _png_chunk(b"IDAT", idat)
        + _png_chunk(b"IEND", b"")
    )


def build_ico(sizes: list[int], out_path: Path) -> None:
    png_blobs = [encode_png_rgba(s, s, render_brand_rgba(s)) for s in sizes]
    header = struct.pack("<HHH", 0, 1, len(sizes))
    offset = 6 + 16 * len(sizes)
    entries = bytearray()
    for s, blob in zip(sizes, png_blobs):
        dim = 0 if s >= 256 else s
        entries.extend(struct.pack("<BBBBHHII", dim, dim, 0, 0, 1, 32, len(blob), offset))
        offset += len(blob)
    out_path.write_bytes(header + bytes(entries) + b"".join(png_blobs))


def write_bmp24(width: int, height: int, pixels_rgb: list[tuple[int, int, int]], out_path: Path) -> None:
    """Write an uncompressed 24-bit bottom-up Windows BMP."""
    row_bytes = width * 3
    pad_bytes = (4 - (row_bytes % 4)) % 4
    stride = row_bytes + pad_bytes
    pixel_data_size = stride * height
    file_size = 14 + 40 + pixel_data_size

    bmp_header = struct.pack("<2sIHHI", b"BM", file_size, 0, 0, 54)
    dib_header = struct.pack(
        "<IIIHHIIIIII",
        40,
        width,
        height,
        1,
        24,
        0,
        pixel_data_size,
        2835,
        2835,
        0,
        0,
    )
    body = bytearray()
    pad = b"\x00" * pad_bytes
    for y in range(height - 1, -1, -1):
        row_start = y * width
        for x in range(width):
            r, g, b = pixels_rgb[row_start + x]
            body.extend((b, g, r))
        body.extend(pad)
    out_path.write_bytes(bmp_header + dib_header + bytes(body))


def build_wizard_sidebar(out_path: Path) -> None:
    w, h = 164, 314
    top_col = (12, 17, 22)
    bot_col = (17, 45, 38)
    emerald = (16, 185, 129)
    bright = (52, 211, 153)

    icon_size = 76
    icon_rgba = render_brand_rgba(icon_size)
    ix0 = (w - icon_size) // 2
    iy0 = 56

    pixels: list[tuple[int, int, int]] = []
    for y in range(h):
        t = y / (h - 1)
        base = _blend(top_col, bot_col, t)
        for x in range(w):
            col = base
            # Subtle diagonal decorative nodes in lower half
            if x >= w - 2:
                col = _blend(col, emerald, 0.35)
            d1 = math.hypot(x - 32, y - 245)
            d2 = math.hypot(x - 130, y - 210)
            d3 = math.hypot(x - 86, y - 275)
            line_d = min(
                _dist_point_to_segment(x, y, 32, 245, 130, 210),
                _dist_point_to_segment(x, y, 32, 245, 86, 275),
                _dist_point_to_segment(x, y, 130, 210, 86, 275),
            )
            col = _blend(col, emerald, _aa_coverage(line_d, 1.0, 1.2) * 0.28)
            for d, c in ((d1, emerald), (d2, bright), (d3, emerald)):
                col = _blend(col, c, _aa_coverage(d, 4.5, 1.2) * 0.38)

            if ix0 <= x < ix0 + icon_size and iy0 <= y < iy0 + icon_size:
                idx = ((y - iy0) * icon_size + (x - ix0)) * 4
                a = icon_rgba[idx + 3] / 255.0
                if a > 0.0:
                    col = _blend(col, (icon_rgba[idx], icon_rgba[idx + 1], icon_rgba[idx + 2]), a)
            pixels.append(col)
    write_bmp24(w, h, pixels, out_path)


def build_wizard_header(out_path: Path) -> None:
    w, h = 150, 57
    bg_left = (244, 247, 251)
    bg_right = (232, 242, 252)
    icon_size = 41
    icon_rgba = render_brand_rgba(icon_size)
    ix0 = w - icon_size - 10
    iy0 = (h - icon_size) // 2

    pixels: list[tuple[int, int, int]] = []
    for y in range(h):
        for x in range(w):
            col = _blend(bg_left, bg_right, x / (w - 1))
            if y == h - 1:
                col = (210, 222, 236)
            if ix0 <= x < ix0 + icon_size and iy0 <= y < iy0 + icon_size:
                idx = ((y - iy0) * icon_size + (x - ix0)) * 4
                a = icon_rgba[idx + 3] / 255.0
                if a > 0.0:
                    col = _blend(col, (icon_rgba[idx], icon_rgba[idx + 1], icon_rgba[idx + 2]), a)
            pixels.append(col)
    write_bmp24(w, h, pixels, out_path)


def main() -> None:
    ASSETS_DIR.mkdir(parents=True, exist_ok=True)
    ico = ASSETS_DIR / "localbiolab.ico"
    sidebar = ASSETS_DIR / "wizard-sidebar.bmp"
    header = ASSETS_DIR / "wizard-header.bmp"

    build_ico([16, 32, 48, 256], ico)
    build_wizard_sidebar(sidebar)
    build_wizard_header(header)

    print(f"Generated {ico} ({ico.stat().st_size} bytes)")
    print(f"Generated {sidebar} ({sidebar.stat().st_size} bytes)")
    print(f"Generated {header} ({header.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
