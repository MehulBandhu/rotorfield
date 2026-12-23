"""Build the private review page. No network requests, repository updates or approval writes."""
from pathlib import Path
import base64
import hashlib
import json
import mimetypes
import re
from markdown_it import MarkdownIt

ROOT = Path(__file__).resolve().parents[3]
md = MarkdownIt('commonmark',{'html':True}).enable('table').enable("strikethrough")
FILES = [
    ('rf-section.webp','rf-section.png'), ('ppm-board.jpg',None), ('ppm-complete.jpg',None),
    ('drone-setup.jpg',None), ('rf-fit.webp','rf-fit.png'), ('rf-readings.png',None),
    ('rf-transect.png',None), ('rf-paired.webp','rf-paired.png'), ('rf-sites.png',None),
]

def key(title):
    return re.sub(r'[^a-z0-9 -]', '',title.lower()).replace(' ','-')

def page(source):
    path=ROOT/source
    html=md.render(path.read_text())
    def convert(m):
        url=m[1]
        if url.startswith(('https://','#')):
            return m[0]
        p,_,anchor=url.partition('#')
        f=(path.parent/p).resolve()
        if not f.is_file():
            raise FileNotFoundError(url)
        relative=str(f.relative_to(ROOT))
        if relative in ('docs/hardware.md','docs/journey.md','studies/README.md'):
            dest='https://github.com/MehulBandhu/rotorfield/blob/main/'+relative
        elif f.name=='field-notes.md':
            dest='#'+(anchor or 'methods')
        elif f.name=='README.review.md':
            dest='#overview'
        else:
            dest=str(f.relative_to(ROOT))+('#'+anchor if anchor else '')
        return f'href="{dest}"'
    html=re.sub('href="([^"]+)"',convert,html)
    html=re.sub(r'<h([12])>([^<]+)</h[12]>',lambda m:f'<h{m[1]} id="{key(m[2])}">{m[2]}</h{m[1]}>',html)
    return html.replace('<table>', '<div class="scroll"><table>').replace('</table>', '</table></div>')

def encode(name):
    data=(ROOT/'docs/assets'/name).read_bytes()
    return dict(name=name,sha256=hashlib.sha256(data).hexdigest(),
                src='data:'+mimetypes.guess_type(name)[0]+';base64,'+base64.b64encode(data).decode())

def build():
    html=Path(__file__).with_name("reader.template").read_text()
    assets=[]
    for i,(f,s) in zip((9,10,2,3,4,5,6,7,8),FILES,strict=True):
        assets.append(dict(id=f'R{i:02}',main=encode(f),still=encode(s) if s else None))
    index=page('README.review.md')
    methods=page('docs/field-notes.md')
    # The reader controls all animated sources through one reduced-motion switch.
    for block in assets:
        if block["still"]:
            source='<source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/'+block["still"]["name"]+'">'
            assert index.count(source)==1
            index=index.replace(source,'')
        src='src="docs/assets/'+block['main']['name']+'"'
        assert index.count(src)+methods.count(src.replace('docs/',''))==1
        proof='data-proof="'+block['id']+'"'
        index=index.replace(src,proof)
        methods=methods.replace(src.replace('docs/',''),proof)
    html=html.replace('@@INDEX@@',index).replace('@@METHODS@@',methods)
    html=html.replace('@@ASSETS@@',json.dumps(assets,separators=(',',':')))
    (ROOT/'RotorField-review.html').write_text(html)

if __name__=='__main__':
    build()
