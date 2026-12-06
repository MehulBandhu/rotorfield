from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent.parent
RECORD = ROOT / "docs/evidence/source-cleanup.json"


def matches_frozen_source(path, expected):
    record = json.loads(RECORD.read_text())
    path = Path(path)
    if not path.is_file():
        try:
            relative = path.relative_to(record["original_root"])
        except ValueError:
            return False
        path = ROOT / "studies" / relative
    if not path.is_file():
        return False
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest == expected:
        return True
    try:
        key = path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return False
    change = record["files"].get(key)
    return bool(change and expected in [change["before_sha256"], *change.get("intermediate_sha256", [])]
                and digest == change["after_sha256"])
