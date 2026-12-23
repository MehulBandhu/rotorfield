"""Check the lossless copies used in README.md. Pass --rebuild to run libwebp's CLI."""
from argparse import ArgumentParser
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]


def verify(source, copy):
    with Image.open(source) as original, Image.open(copy) as candidate:
        count = original.n_frames
        if candidate.size != original.size or candidate.n_frames != count:
            raise ValueError(f"{source.name} dimensions or frame count changed")
        if count > 1 and original.info.get("loop") != candidate.info.get("loop"):
            raise ValueError(f"{source.name} loop count changed")
        for i in range(count):
            original.seek(i)
            candidate.seek(i)
            original.load()
            candidate.load()
            if count > 1 and original.info["duration"] != candidate.info["duration"]:
                raise ValueError(f"{source.name} frame {i} duration changed")
            if original.convert("RGBA").tobytes() != candidate.convert("RGBA").tobytes():
                raise ValueError(f"{source.name} frame {i} pixels changed")
    return count


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    copies = set(re.findall(r'docs/assets/inline/[\w-]+\.webp', (ROOT / 'README.md').read_text()))
    if not copies:
        raise ValueError("No inline figures found")
    before = after = frames = 0
    for relative in sorted(copies):
        target = ROOT / relative
        source = target.parent.parent / (target.stem + ".png")
        if not source.exists():
            source = source.with_suffix(".gif")
        if args.rebuild:
            command = (["gif2webp", "-quiet", "-m", "4", "-q", "75", "-mt"] if source.suffix == ".gif"
                       else ["cwebp", "-quiet", "-lossless", "-exact", "-m", "6", "-q", "100"])
            target.parent.mkdir(exist_ok=True)
            with TemporaryDirectory(dir=target.parent) as tmp:
                staged = Path(tmp) / target.name
                subprocess.run([*command, source, "-o", staged], check=True)
                verify(source, staged)
                staged.replace(target)
        frames += verify(source, target)
        before += source.stat().st_size
        after += target.stat().st_size
    print(f"{len(copies)} figures, {frames} frames verified. {before:,} to {after:,} bytes.")


if __name__ == "__main__":
    main()
