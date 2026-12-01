"""Render a rough preview of a deck without opening PowerPoint.

Draws each slide at a fixed scale: pictures at their real position and
size, text frames wrapped at the measured font size. It is not a faithful
render - it has none of the template's branding - but it is enough to see
whether a figure is placed sensibly and whether a block of text overflows
its placeholder, which is what usually goes wrong when slides are built
from a script.

    python scripts/preview_deck.py "presentation/<deck>.pptx" <out_dir>
"""

from __future__ import annotations

import io
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE
from pptx.util import Emu, Pt

PPI = 110  # preview resolution

NAVY = (15, 35, 51)
GREY = (91, 94, 103)
RULE = (218, 217, 217)
WARN = (200, 40, 40)


def load_font(size_px, bold=False):
    names = (
        ["seguisb.ttf", "segoeuib.ttf", "arialbd.ttf"]
        if bold
        else ["segoeui.ttf", "arial.ttf"]
    )
    for name in names:
        try:
            return ImageFont.truetype(name, size_px)
        except OSError:
            continue
    return ImageFont.load_default()


def effective_size(para, default_pt):
    for run in para.runs:
        if run.font.size is not None:
            return run.font.size.pt
    return default_pt


def wrap(draw, text, font, max_px):
    words, lines, line = text.split(), [], ""
    for word in words:
        trial = f"{line} {word}".strip()
        if draw.textlength(trial, font=font) <= max_px or not line:
            line = trial
        else:
            lines.append(line)
            line = word
    if line:
        lines.append(line)
    return lines


def render(src: Path, out_dir: Path):
    prs = Presentation(str(src))
    sw, sh = Emu(prs.slide_width).inches, Emu(prs.slide_height).inches
    W, H = int(sw * PPI), int(sh * PPI)
    out_dir.mkdir(parents=True, exist_ok=True)

    problems = []

    for idx, slide in enumerate(prs.slides, 1):
        canvas = Image.new("RGB", (W, H), "white")
        draw = ImageDraw.Draw(canvas)
        draw.rectangle([0, 0, W - 1, H - 1], outline=RULE)

        for shape in slide.shapes:
            if shape.left is None:
                continue
            x = Emu(shape.left).inches * PPI
            y = Emu(shape.top).inches * PPI
            w = Emu(shape.width).inches * PPI
            h = Emu(shape.height).inches * PPI

            if (
                Emu(shape.left).inches < -0.02
                or Emu(shape.top).inches < -0.02
                or Emu(shape.left + shape.width).inches > sw + 0.02
                or Emu(shape.top + shape.height).inches > sh + 0.02
            ):
                problems.append(
                    f"slide {idx}: {shape.name!r} sits outside the slide"
                )

            if shape.shape_type == MSO_SHAPE_TYPE.PICTURE:
                img = Image.open(io.BytesIO(shape.image.blob))
                img = img.convert("RGB").resize((max(int(w), 1), max(int(h), 1)))
                canvas.paste(img, (int(x), int(y)))
                draw.rectangle([x, y, x + w, y + h], outline=RULE)
                continue

            if not shape.has_text_frame:
                continue

            is_title = shape.is_placeholder and shape.placeholder_format.idx == 0
            default_pt = 20 if is_title else 16
            cursor = y + 2
            for para in shape.text_frame.paragraphs:
                text = "".join(r.text for r in para.runs) or para.text
                if not text.strip():
                    continue
                pt = effective_size(para, default_pt)
                font = load_font(int(pt * PPI / 72), bold=is_title)
                before = (para.space_before.pt if para.space_before else 0)
                cursor += before * PPI / 72
                for line in wrap(draw, text, font, max(w - 6, 10)):
                    draw.text(
                        (x + 3, cursor),
                        line,
                        font=font,
                        fill=NAVY if is_title else GREY,
                    )
                    cursor += pt * 1.22 * PPI / 72

            overflow_in = (cursor - (y + h)) / PPI
            if overflow_in > 0.05:
                problems.append(
                    f"slide {idx}: text in {shape.name!r} overflows its box "
                    f"by {overflow_in:.2f} in"
                )
                draw.rectangle([x, y, x + w, y + h], outline=WARN, width=2)
                draw.line([x, y + h, x + w, y + h], fill=WARN, width=2)

        canvas.save(out_dir / f"slide{idx:02d}.png")

    print(f"rendered {len(prs.slides._sldIdLst)} slides to {out_dir}")
    if problems:
        print("\nproblems:")
        for p in problems:
            print(" -", p)
    else:
        print("no overflow or out-of-bounds shapes found")


if __name__ == "__main__":
    render(Path(sys.argv[1]), Path(sys.argv[2]))
