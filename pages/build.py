"""Build a static RotorField site from the repository markdown and checked-in assets."""
from base64 import b64encode
from collections import Counter
import hashlib
import html
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from urllib.parse import quote, unquote, urlsplit

from markdown_it import MarkdownIt
from PIL import Image

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "_site"
HOME = Path("README.md")
REPO = "https://github.com/MehulBandhu/rotorfield/blob/main/"
LAB = "https://mehulbandhu.github.io/rotorfield/docs/field-lab/"
MD = MarkdownIt("commonmark", {"html": True}).enable("table").enable("strikethrough")


def icon():
    # Reuse the simulator mark without a separate favicon request.
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 27 24">'
           '<rect width="27" height="24" rx="4" fill="#11171d"/>'
           '<path stroke="#f5f1e9" stroke-width="1.5" fill="none" '
           'd="m2 17 7-12 5 9 4-6 7 10H2Zm7-12 1 12m8-9-2 9"/></svg>')
    return f'<link rel="icon" href="data:image/svg+xml,{quote(svg)}">'


def article(source):
    seen = Counter()

    def heading(m):
        title = html.unescape(re.sub(r"<.+?>", "", m[2])).lower()
        slug = re.sub(r"[^\w -]", "", title).replace(" ", "-")
        n = seen[slug]
        seen[slug] += 1
        key = slug if not n else f"{slug}-{n}"
        return f'<h{m[1]} id="{key}">{m[2]}</h{m[1]}>'

    return re.sub(r"<h([1-6])>(.*?)</h\1>", heading, MD.render(source))


def movie(name, src, poster, label):
    return (f'<video id="{name}" controls loop muted playsinline preload="none" '
            f'aria-label="{label}" data-poster="docs/assets/{poster}" src="docs/assets/{src}"></video>')


def enhance(body):
    def media(m):
        if "ppm-petg-cf-preview" in m[0]:
            return movie("ppm-print", "ppm-petg-cf-fit.mp4", "ppm-petg-cf-poster.jpg",
                         "Printing a PETG-CF part for the miniature PPM")
        if "ppm-20km.webp" in m[0]:
            return movie("paired-flight", "ppm-20km.mp4", "ppm-20km.png",
                         "20 km GSI simulation with and without magnetic aiding")
        if "field-lab.webp" in m[0]:
            return ('<iframe allowfullscreen loading="lazy" title="Interactive GSI map matching" '
                    'id="path-finder" src="docs/field-lab/index.html"></iframe>')
        if "docs/timeline/flight.webp" in m[0]:
            return ""
        return m[0]

    body = re.sub(r'(?:<a [^>]+>)?<picture>.*?</picture>(?:</a>)?', media, body, flags=re.S)
    body = re.sub(r'<a href="docs/assets/lost-start\.mp4"><img [^>]+></a>',
                  movie("lost-start-film", "lost-start.mp4", "lost-start-still.jpg",
                        "Lost-start simulations on the GSI map"), body)
    body = body.replace(f'href="{LAB}">Play with the simulation',
                        'href="#can-we-find-the-path-we-flew">Play with the simulation')
    body = body.replace(f'href="{LAB}">Play in your browser',
                        'href="docs/field-lab/index.html" target="_blank" rel="noopener">Open separately')
    body = body.replace('RotorField-Lab.zip?raw=1', 'RotorField-Lab.zip')
    body = body.replace(' (it’s very good!)</li>', ' <span class="aside">(it’s very good!)</span></li>')
    grid = html.escape(Path("docs/evidence/ppm-ground-grid.csv").read_text()).replace("\n", "&#10;")
    body = body.replace('src="docs/assets/inline/ppm-field-3d.webp"',
                        f'src="docs/assets/inline/ppm-field-3d.webp" data-ppm-grid="{grid}"')

    def schedule(match):
        rows = re.findall(r'<tr>\s*<td>(.*?)</td>\s*<td>(.*?)</td>\s*<td>(.*?)</td>\s*</tr>',
                          match[0], re.S)
        if len(rows) != 5:
            raise ValueError("Check the flight timeline")
        return '<ol class="timeline" aria-label="Planned flight tests">' + ''.join(
            f'<li><span>{n}</span><div><h4>{title}</h4><p>{text}</p></div></li>'
            for n, title, text in rows) + '</ol>'

    i = body.index('<h3 id="the-timeline-we-have">')
    body = body[:i] + re.sub('<table>.*?</table>', schedule, body[i:], count=1, flags=re.S)
    if (body.count('<video ') != 3 or body.count('<iframe ') != 1 or
            '<ol class="timeline"' not in body or body.split('</ol>', 1)[0].count('<a ') != 7):
        raise ValueError("Check the interactive elements in README.md")
    return body


def render(path):
    main = path == HOME
    base = "../" * (len(path.parts) - 1)
    source = path.read_text()
    if main:
        source = re.sub(r'<!-- repository-only -->.*?<!-- /repository-only -->\n?', '', source, flags=re.S)
    body = article(source)
    head = icon() + f'<link rel="stylesheet" href="{base}article.css">'
    if main:
        title = 'RotorField · Magnetic navigation'
        nav = (HERE / 'nav.inc').read_text()
        head += '<meta name="description" content="Explore magnetic navigation with a homemade proton magnetometer, drone surveys and an interactive flight over a GSI magnetic map.">'
        head += '<link rel="stylesheet" href="docs/timeline/timeline.css">'
        head += '<link rel="stylesheet" href="overview.css">'
        head += '<script defer src="reader.js"></script>'
        body = enhance(body)
    else:
        heading = re.search(r'<h1[^>]*>(.*?)</h1>', body)
        title = (re.sub('<[^>]+>', '', heading[1]) if heading else path.stem) + ' · RotorField'
        nav = (f'<nav><a href="{base}index.html">RotorField</a><a href="{base}docs/README.html">Measurements</a>'
               f'<a href="{base}studies/README.html">Studies</a><a href="{base}docs/assets/README.html">Films and figures</a>'
               f'<a href="{REPO}{path}">Markdown</a></nav>')

    def href(m):
        target = Path(os.path.normpath(path.parent / m[1]))
        if target == HOME:
            return f'href="{base}index.html'
        if target.suffix == '.md':
            return 'href="' + m[1][:-3] + '.html'
        if target.parts[:2] == ('docs', 'evidence'):
            return m[0]
        if not target.is_file():
            raise FileNotFoundError(target)
        return 'href="' + REPO + str(target)

    def size(m):
        src = re.search(r'src="([^"]+)"',m[0])
        if not src or src[1].startswith('http'):
            return m[0]
        file = path.parent / src[1]
        if file.suffix not in ('.jpg','.gif','.png','.webp','.jpeg'):
            return m[0]
        with Image.open(file) as im:
            w,h = im.size
            if im.getexif().get(274) in (5,6,7,8):
                w,h = h,w
        return m[0].replace('<img ', f'<img loading="lazy" decoding="async" style="aspect-ratio:auto {w}/{h}" ', 1)

    body = re.sub(r'href="([.\w/-]+\.(?:md|py|cjs|cpp|js|json|txt))(?=[#"])', href, body)
    body = re.sub(r'<img [^>]+>', size, body)
    if main:
        # Long jumps should fetch the animation next to the reader, even if
        # the browser initially lays out the page at the top. Keep no-JS media.
        def animation(m):
            markup = m[0]
            if not re.search(r'(rf-field|gsi-sequence|how-it-works-preview|ppm-precession)\.webp"', markup):
                return markup
            ratio = re.search(r'aspect-ratio:auto (\d+/\d+)', markup)[1]
            limit = '' if markup.startswith('<picture>') else f';max-width:{ratio.split("/")[0]}px'
            return (f'<span class="motion-slot" style="aspect-ratio:{ratio}{limit}">'
                    f'<template>{markup}</template><noscript>{markup}</noscript></span>')

        body = re.sub(r'<picture>.*?</picture>|<img [^>]+>', animation, body, flags=re.S)
    return (f'<!doctype html>\n<html lang="en"><head><meta charset="utf-8">\n'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">\n'
            f'<title>{title}</title>\n{head}</head>\n<body><main>{nav}<article>{body}'
            '</article></main></body></html>\n')


class Links(HTMLParser):
    def __init__(self, text):
        super().__init__()
        self.ids, self.urls = set(), []
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key == 'id':
                if value in self.ids:
                    raise ValueError(f"Duplicate id {value}")
                self.ids.add(value)
            elif key in ('href','src','poster','srcset'):
                self.urls.append(value)


def check(pages, files):
    count = 0
    for path, page in pages.items():
        for href in page.urls:
            url = urlsplit(href)
            if url.scheme or url.netloc:
                continue
            target = Path(os.path.normpath(path.parent / unquote(url.path))) if url.path else path
            if target not in files or (url.fragment and target in pages and unquote(url.fragment) not in pages[target].ids):
                raise ValueError(f"{path} has a broken link to {href}")
            count += 1
    print(f"Checked {count} internal links in {len(pages)} pages")


def version_lab():
    # Keep a cached flight player from mixing shaders, controls and image
    # sheets from different releases. The offline bundle embeds them instead.
    lab = OUT / "docs/field-lab/index.html"
    # Serve the controls, map and small assets together. Only the preview
    # sheet needs a second request before the first flight can play.
    def data(name, mime):
        raw = (lab.parent / name).read_bytes()
        return f"data:image/{mime};base64," + b64encode(raw).decode("ascii")

    media = {"land-height.png": data("land-height.png", "png"), "toroid.svg": data("toroid.svg", "svg+xml")}
    for image in sorted(lab.parent.glob("*.webp")):
        media[image.name] = image.name + "?v=" + hashlib.sha256(image.read_bytes()).hexdigest()[:12]
    preview = media["preview.webp"]
    head = icon() + (f'<link rel="preload" as="image" fetchpriority="high" href="{preview}">\n'
            + '<style>' + (lab.parent / "lab.css").read_text() + '</style>\n'
            + '<script>globalThis.RFMedia=' + json.dumps(media) + ';</script>')
    page = lab.read_text().replace('<link rel="stylesheet" href="lab.css">', head)
    # Keep the form inert while a slow HTML response streams the player code.
    page = page.replace('<main id="lab"', '<main id="lab" inert')
    page = page.replace('</body>', "<script>document.getElementById('lab').inert=false</script>\n</body>")
    page = page.replace('src="aircraft.svg"', 'src="' + data("aircraft.svg", "svg+xml") + '"')

    def inline_script(match):
        js = (lab.parent / match[1]).read_text()
        if "</script" in js.lower():
            raise ValueError(f"Unsafe inline script in {match[1]}")
        return "<script>\n" + js + "\n</script>"

    page = re.sub(r'<script src="([\w.-]+\.js)"></script>', inline_script, page)
    version = "?v=" + hashlib.sha256(page.encode()).hexdigest()[:12]
    lab.write_text(page)
    home = OUT / "index.html"
    home.write_text(home.read_text().replace('docs/field-lab/index.html"', 'docs/field-lab/index.html' + version + '"'))


def build():
    os.chdir(ROOT)
    paths = {Path(x) for x in subprocess.check_output(
        ['git','ls-files','-z','--','README.md','docs','studies','synthetic_closed_loop','pages/inline_media.py']
    ).decode().split('\0') if x}
    sources = {p: Links(article(p.read_text())) for p in paths if p.suffix == '.md'}
    check(sources, paths)
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir()
    for filename in ('article.css','overview.css'):
        shutil.copyfile(HERE / filename, OUT / filename)
    overview = '\n'.join((HERE / f'{stem}.js').read_text() for stem in ('land','quad','figures','render','start'))
    # The map is needed by both point clouds. Keep the aircraft mesh out of
    # the critical path and share one request between the two renderers.
    parts = [(ROOT / 'docs/field-lab/survey.js').read_text(), (HERE / 'reader.js').read_text(),
             "(() => {\n" + overview + "\n})();", (ROOT / 'docs/timeline/timeline.js').read_text()]
    parts.extend((HERE / f'{stem}.js').read_text() for stem in ('lab-frame','movies','readings'))
    parts.append((ROOT / 'studies/investor_visuals/ppm_relief.js').read_text())
    player = "(() => {\n'use strict';\n" + "\n;\n".join(parts) + "\n})();\n"
    (OUT / 'reader.js').write_text(player)
    main = OUT / 'index.html'
    for p in paths:
        if p.is_symlink():
            raise ValueError(f"Unexpected symlink {p}")
        target = OUT / p
        if p in sources:
            target = OUT / 'index.html' if p == HOME else target.with_suffix('.html')
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(render(p))
        elif (str(p).startswith(('docs/assets/', 'docs/evidence/', 'docs/field-lab/', 'docs/timeline/'))
              and p.suffix != '.cjs') or p.name == 'ppm_relief.js':
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, target)
    version_lab()
    rev = hashlib.sha256(player.encode()).hexdigest()[:12]
    main.write_text(main.read_text().replace('src="reader.js"', f'src="reader.js?v={rev}"'))
    files = {f.relative_to(OUT) for f in OUT.rglob('*') if f.is_file()}
    check({p: Links((OUT/p).read_text()) for p in files if p.suffix == '.html'}, files)


if __name__ == "__main__":
    build()
