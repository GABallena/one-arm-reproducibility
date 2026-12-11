from io import BytesIO
from pathlib import Path

from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas


revision = Path(__file__).resolve().parent
figs = revision / 'figures_main'
supp = revision / 'supplementary_extended' / 'supplementary_information'
components = revision / 'figure_components'
archived = components / 'archived'


def load_page(path):
    if path.suffix == '.pdf':
        return PdfReader(path).pages[0]
    with Image.open(path) as source:
        width, height = source.size
    stream = BytesIO()
    page = canvas.Canvas(stream, pagesize=(width, height))
    page.drawImage(str(path), 0, 0, width, height)
    page.showPage()
    page.save()
    return PdfReader(stream).pages[0]


def placement(target, path, rectangle, crop=None):
    source = load_page(path)
    width, height = float(source.mediabox.width), float(source.mediabox.height)
    if crop:
        left, top, right, bottom, preview_w, preview_h = crop
        x0, x1 = left / preview_w * width, right / preview_w * width
        y0, y1 = (1 - bottom / preview_h) * height, (1 - top / preview_h) * height
        source.cropbox = RectangleObject((x0, y0, x1, y1))
    else:
        x0 = y0 = 0
        x1, y1 = width, height
    tx, ty, tw, th = rectangle
    scale = min(tw / (x1 - x0), th / (y1 - y0))
    offset_x = tx + (tw - scale * (x1 - x0)) / 2
    offset_y = ty + th - scale * (y1 - y0)
    transform = Transformation().translate(-x0, -y0).scale(scale, scale).translate(offset_x, offset_y)
    target.merge_transformed_page(source, transform)


def compose(path, size, contents):
    writer = PdfWriter()
    target = writer.add_blank_page(*size)
    for source, rectangle, crop in contents:
        placement(target, source, rectangle, crop)
    with path.open('wb') as stream:
        writer.write(stream)


compose(figs / 'Fig2-reviewer2.pdf', (620, 620), [
    (components / 'Fig2a.pdf', (0, 420, 620, 200), None),
    (components / 'Fig2b.pdf', (0, 0, 360, 420), None),
    (archived / 'Fig2c.png', (365, 206, 253, 212), None),
])
compose(supp / 'Supp_FigS7-reviewer2.pdf', (565, 315), [
    (archived / 'Supp_FigS7.png', (0, 0, 565, 315), None),
])
compose(figs / 'Fig3-reviewer2.pdf', (625, 598), [
    (components / 'Fig3a.pdf', (0, 385, 312, 213), None),
    (components / 'Fig3b.pdf', (313, 385, 312, 213), None),
    (components / 'Fig3c-f.pdf', (0, 0, 625, 385), None),
])
compose(figs / 'Fig4-reviewer2.pdf', (625, 615), [
    (components / 'Fig4a.pdf', (0, 424, 312, 191), None),
    (components / 'Fig4b.pdf', (313, 424, 312, 191), None),
    (archived / 'Fig4c.png', (0, 173, 308, 252), None),
    (archived / 'Fig4df.png', (311, 173, 314, 252), None),
    (archived / 'Fig4e.png', (0, 0, 625, 177), None),
])
