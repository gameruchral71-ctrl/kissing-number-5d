"""Fast tests: files match their Zenodo originals, and bad certificates are rejected."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import check  # noqa: E402
import fetch  # noqa: E402

SOURCES = [line.split(maxsplit=1) for line in (ROOT / "SOURCES.sha256").read_text().splitlines()]
FOLDERS = ["antipodal_pairs", "angles", "lasserre_level2", "interval_codes", "triangles"]


def python(*args):
    return subprocess.run([sys.executable, "-I", *map(str, args)], cwd=ROOT, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def test_copied_files_are_unchanged():
    for digest, name in SOURCES:
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name


def test_every_copied_file_is_listed():
    found = {str(p.relative_to(ROOT)) for f in FOLDERS for p in (ROOT / f).rglob("*")
             if p.is_file() and p.name != "README.md" and "__pycache__" not in p.parts}
    assert found == {name for _, name in SOURCES}


@pytest.mark.parametrize("tamper", ["psd", "noL", "Lsign"])
def test_damaged_pair_certificate_is_rejected(tamper):
    out = python(check.REF4, check.CERT + "bv3tm_k7_d8a.json", "--tamper", tamper).stdout
    assert "VERDICT REJECT" in out and "VERDICT ACCEPT" not in out


def test_pair_certificate_does_not_prove_too_much():
    # 7 pairs plus 26 points is 40 points, which D5 shows is possible.
    out = python(check.REF4, check.CERT + "bv3tm_k7_d8a.json", "--m", 26).stdout
    assert "VERDICT REJECT" in out


@pytest.mark.parametrize("change", ["negative a", "indefinite B", "bound too strong"])
def test_damaged_angle_certificate_is_rejected(tmp_path, change):
    cert = json.loads((ROOT / "angles/43.json").read_text())
    if change == "negative a":
        cert["a"][0] = "-1"
    elif change == "indefinite B":
        cert["B"][0][0] = "-1"
    else:
        cert["upper"] = "1/2"
    bad = tmp_path / "43.json"
    bad.write_text(json.dumps(cert))
    done = python("angles/verify.py", bad)
    assert done.returncode != 0 and "PASS" not in done.stdout


def test_check_reports_a_rejection(monkeypatch):
    monkeypatch.setitem(check.CHECKS, "bad", ("quick", "", dict(
        cmd=[check.REF4, check.CERT + "bv3tm_k7_d8a.json", "--tamper", "psd"], expect="VERDICT ACCEPT")))
    assert check.run("bad")[0] is False


def test_fetch_refuses_a_wrong_file(tmp_path, monkeypatch):
    class Reply:
        data = b"not the file"
        def __enter__(self): return self
        def __exit__(self, *exc): return False
        def read(self, n):
            block, self.data = self.data, b""
            return block
    monkeypatch.setattr(fetch, "DATA", tmp_path)
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **k: Reply())
    with pytest.raises(SystemExit):
        fetch.get("25132574", "get_zonal.sh")
    assert not list(tmp_path.rglob("*.*"))


def test_records_in_the_text_are_known():
    text = "".join(p.read_text() for p in ROOT.rglob("README.md") if "data" not in p.parts) + (ROOT / "SOURCES.md").read_text()
    cited = set(re.findall(r"zenodo\.(\d{8})", text)) - {"23638108", "24145124"}  # the last two are other people's
    assert cited == set(fetch.RECORDS)
