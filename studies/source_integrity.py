from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent.parent
RECORD = ROOT / "docs/evidence/source-cleanup.json"


def source_path(path):
    path = Path(path).expanduser()
    if not path.is_absolute():
        return ROOT / path if path.parts[:1] == ("studies",) else path
    # Archived plans used the old checkout as their root, before the studies/ move.
    original = json.loads(RECORD.read_text())["original_root_sha256"]
    for directory in path.parents:
        if hashlib.sha256(directory.as_posix().encode()).hexdigest() == original:
            relative = path.relative_to(directory)
            if relative.parts[:1] != ("studies",) and (ROOT / "studies" / relative).is_file():
                return ROOT / "studies" / relative
            break
    return path


def matches_frozen_source(path, expected):
    path = source_path(path)
    if not path.is_file():
        return False
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest == expected:
        return True
    try:
        key = path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return False
    change = json.loads(RECORD.read_text())["files"].get(key)
    return bool(change and expected in [change["before_sha256"], *change.get("intermediate_sha256", [])]
                and digest == change["after_sha256"])
