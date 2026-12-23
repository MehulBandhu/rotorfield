"""Build the single-file offline version and its README download using the standard library."""
from pathlib import Path
from base64 import b64encode
import json
import mimetypes
import re
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

root = Path(__file__).resolve().parents[2]
source = root / "docs/field-lab"
dest = root / "tmp/field-lab/RotorField-Lab.html"


def bundle():
    def read(name):
        return (source / name).read_text(encoding="utf8")

    def data(name):
        mime = mimetypes.guess_type(name)[0] or "image/webp"
        return "data:" + mime + ";base64," + b64encode((source / name).read_bytes()).decode("ascii")

    s = read("index.html")
    s = s.replace('<link rel="stylesheet" href="lab.css">', '<style>\n' + read('lab.css') + '</style>')
    s = s.replace('src="aircraft.svg"', 'src="' + data('aircraft.svg') + '"')
    textures = {f"{name}{i}.webp": data(f"{name}{i}.webp")
                for name, n in (("air", 6), ("macro", 3), ("lens", 2)) for i in range(n)}
    for name in ('toroid.svg', 'land.webp', 'land-height.png'):
        textures[name] = data(name)
    script = '<script>globalThis.RFImages=' + json.dumps(textures) + ';</script>'
    s = s.replace('</head>', script + '\n</head>')
    s = re.sub('<script src="([^"]+)"></script>',lambda m:'<script>\n'+read(m[1])+'</script>',s)
    assert '<script src' not in s and 'src="aircraft' not in s
    dest.parent.mkdir(exist_ok=True, parents=True)
    dest.write_text(s, encoding="utf-8")
    with ZipFile(source / 'RotorField-Lab.zip', 'w') as z:
        f = ZipInfo(dest.name)
        f.compress_type = ZIP_DEFLATED
        z.writestr(f,s)
    print(dest)


if __name__ == "__main__":
    bundle()
