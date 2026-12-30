"""Vector drawing primitives shared by all report sections. Coordinates start at top left."""
from contextvars import ContextVar
from io import BytesIO
from pathlib import Path
import re
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

W, H = 1008, 648
SP = ["human", "chimp", "bonobo", "chinobo", "orangutan"]
_context = ContextVar("current_report")

def read(name):
    return _context.get().tables.get(name, [])

def by(rows, col="donor"):
    return {r[col]: r for r in rows}

def pct(v, n=2):
    return f"{v:.{n}f}%" if v is not None else "NA"

def num(n):
    return f"{int(n):,}" if n is not None else "NA"

def sig(n):
    return f"{int(n):+,}" if n else "0"

def add(rows,k):
    return sum(q[k] for q in rows)

def _page():
    return _context.get().canvas

navy = '#152E46'
body = '#294258'
gray = '#52697F'
rule = '#D6E1E8'
pale = '#F3F7FA'
white = '#FFFFFF'
old = '#687B97'
new = '#00796D'
blue = '#1B66A4'
sky = '#91CBE2'
aqua = '#E1F4F0'
rust = '#A44225'
gold = '#D78C29'
plum = '#8255A1'
SC = dict(zip(SP, [blue, '#008876', plum, '#C35C2D', '#9B4772']))
names = ['Human', 'Chimpanzee', 'Bonobo', 'Chinobo', 'Orangutan']
EC = [blue, '#76C8CB', '#E59F42', plum, '#BF5269']


def color(k):
    return HexColor(k) if isinstance(k, str) else k


def box(x, y, w, h, k):
    _page().setFillColor(color(k))
    _page().rect(x, H - y - h, w, h, stroke=0, fill=1)


def line(x, y, X, Y, k=rule, l=0.7):
    _page().setStrokeColor(color(k))
    _page().setLineWidth(l)
    _page().line(x, H - y, X, H - Y)


def dot(x, y, r, k, edge=None, l=1):
    _page().setFillColor(color(k))
    _page().setLineWidth(l)
    _page().setStrokeColor(color(edge or k))
    _page().circle(x, H - y, r, fill=1, stroke=bool(edge))


def text(x, y, v, s=12, k=body, b=False, a='l', lim=None):
    v = str(v)
    font = 'B' if b else 'L'
    if lim and pdfmetrics.stringWidth(v, font, s) > lim:
        z = s * lim / pdfmetrics.stringWidth(v, font, s)
        s = z
    _page().setFont(font, s)
    _page().setFillColor(color(k))
    {'l': _page().drawString, 'r': _page().drawRightString, 'c': _page().drawCentredString}[a](x, H - y, v)


def para(x, y, v, w=420, s=12.5, step=17, k=body, b=False):
    r = ''
    for word in v.split():
        if pdfmetrics.stringWidth((r + ' ' + word).strip(), 'B' if b else 'L', s) > w:
            text(x, y, r, s, k, b)
            y += step
            r = ''
        r = (r + ' ' + word).strip()
    text(x, y, r, s, k, b)
    return y


def tag(x, y, v, k=blue):
    text(x, y, v.upper(), 10.4, k, True)


def sub(x, y, v):
    text(x, y, v, 15.4, navy, True)


def note(x, y, title, v, w=420):
    sub(x, y, title)
    return para(x, y + 22, v, w, 12.5, 17)


def legend(x, y, entries, space=23):
    for k, v in entries:
        box(x, y - 8, 11, 8, k)
        text(x + 16, y, v, 11.2, body, True)
        x += 16 + pdfmetrics.stringWidth(v, 'B', 11.2) + space


def headers(y, labels, xx, left=(0,), s=10.7):
    for j, (x, n) in enumerate(zip(xx, labels)):
        text(x, y, n, s, gray, True, 'l' if j in left else 'r')
    line(37, y + 7, 971, y + 7, rule, 1)


def stripe(i, y, h, hot=False):
    if hot or i % 2 == 0:
        box(37, y - h / 2, 934, h, aqua if hot else pale)


def scaler(l, r, a, b):
    return lambda v: l + (v - a) * (r - l) / (b - a)


def strip(x, y, w, h, v, k=new, bg='#E3EAF0'):
    box(x, y - h / 2, w, h, bg)
    box(x, y - h / 2, w * v, h, k)


def evidence(q, pre=''):
    return [q[pre + 'READ'] + q[pre + 'READ_LINKED'], q[pre + 'POPULATION'], q[pre + 'FAMILY'], q[pre + 'HIC'] + q[pre + 'HIC_LINKED'], q[pre + 'ASSEMBLY']]


def stack(x, y, w, h, vals, labels=False):
    if not sum(vals):
        return
    for j, v in enumerate(vals):
        n = w * v / sum(vals)
        if n:
            box(x, y - h / 2, n, h, EC[j])
        if labels and n > 36:
            text(x + n / 2, y + 3.1, pct(100 * v / sum(vals), 1), 9, navy if j in [1, 2] else white, True, 'c')
        x += n


def _start_canvas(target, title):
    page = canvas.Canvas(str(target) if isinstance(target, Path) else target,
                         pagesize=(W,H), pageCompression=1, invariant=1)
    page.setTitle(title)
    page.setAuthor("CellBouncer Tetraploid • WGS analysis")
    return page

def start(stem,section,title,deck):
    ctx = _context.get()
    if not re.fullmatch("[A-Za-z0-9_-]+",stem) or stem in ctx.pages:
        raise ValueError(f"Invalid or repeated page name {stem!r}")
    ctx.pages.append(stem)
    n=len(ctx.pages)
    ctx.sections.setdefault(ctx.part, []).append(stem)
    if ctx.individual:
        ctx.canvas=_start_canvas(ctx.out/"vector"/f"{n:02d}_{stem}.pdf",title)
    p=_page()
    p.bookmarkPage(stem)
    p.addOutlineEntry(f"{n:02d}   {title}",stem)
    col={"panel":blue,"comparison":new,"reference":plum}[ctx.part]
    box(0,0,W,4,col)
    text(38,26,'CELLBOUNCER     /     DONOR WGS      •      '+section.upper(),10.4,col,True,lim=635)
    text(970,26,f"{ctx.date}      /      {n:02d}  OF  {ctx.total:02d}",10.4,gray,True,'r')
    text(37,60,title,25.8,navy,True,lim=932)
    text(38,83,deck,13.2,body,lim=930)
    line(38,99,970,99,col,1)

def end(a,b,src):
    ctx=_context.get()
    line(38,568,970,568,rule,1)
    text(38,587,a,11.2,body,True,lim=930)
    text(38,604,b,11.2,body,lim=930)
    text(38,630,src,9.6,gray,lim=690)
    is_ref=ctx.part=="reference" or not ctx.paired
    caption="ORIGINAL DATA   /   REFERENCE" if is_ref else f"{ctx.label}   /   {ctx.status}"
    text(970,630,caption,9.6,plum if is_ref else rust if ctx.hold else new,True,"r",235)
    _page().showPage()
    if ctx.individual:
        _page().save()

def draw(ctx, sections):
    """Layout first, then draw the book and individual PDFs with identical page numbers."""
    fontdir=Path(__file__).parent/"fonts"
    for key,name in [("L","400Regular"),("B","700Bold")]:
        pdfmetrics.registerFont(TTFont(key,str(fontdir/f"Lato_{name}.ttf")))
    token=_context.set(ctx)
    try:
        ctx.total=0
        ctx.index={}
        for dest in ("measure","book","figures"):
            ctx.pages=[]
            ctx.sections={}
            ctx.individual=dest=="figures"
            if ctx.individual:
                (ctx.out/"vector").mkdir()
            else:
                ctx.canvas=_start_canvas(BytesIO() if dest=="measure" else ctx.out/ctx.pdf,
                                         f"Donor phasing QC  |  {ctx.label}  |  {ctx.date}")
            for ctx.part, render in sections:
                render(ctx)
            if not ctx.individual:
                ctx.canvas.save()
            if dest=="measure":
                ctx.total=len(ctx.pages)
                ctx.index={k:(ctx.pages.index(v[0])+1,ctx.pages.index(v[-1])+1,v[0])
                           for k,v in ctx.sections.items()}
                ordered=ctx.pages
            elif ctx.pages!=ordered:
                raise RuntimeError("Page selection changed during rendering")
        return list(ctx.pages)
    finally:
        _context.reset(token)
