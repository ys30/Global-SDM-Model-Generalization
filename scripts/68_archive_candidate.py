"""Candidate evidence bundle, not a release or complete independent reproduction."""
import csv
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import urllib.request
import zipfile

root = Path("archive_candidate")
root.mkdir(exist_ok=False)
manifest = json.loads(Path("docs/frozen_artifact_manifest.json").read_text())
source = manifest["source_commit"]
assert subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip() == source
destinations = {
    "paper-figures-batch-one": "figures/batch_one",
    "paper-figures-batch-two": "figures/batch_two",
    "manuscript-supplement-v3": "supplement",
    "manuscript-numeric-audit": "validation/numerical",
    "manuscript-core-audit": "validation/core",
    "manuscript-remaining-audit": "validation/remaining",
    "supplement-integrity-manifest": "validation/supplement",
    "historical-core-environment-smoke": "environment/reconstructed_session",
}
def digest(data):
    return hashlib.sha256(data).hexdigest()

for artifact in manifest["artifacts"]:
    name = artifact["name"]
    url = f"https://api.github.com/repos/{os.environ['GITHUB_REPOSITORY']}/actions/artifacts/{artifact['artifact_id']}/zip"
    # Resolve signed download URL without forwarding the GitHub token to storage.
    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            return None
    opener = urllib.request.build_opener(NoRedirect())
    req = urllib.request.Request(url, headers={"Authorization": "Bearer " + os.environ["GH_TOKEN"], "Accept": "application/vnd.github+json", "User-Agent": "sdm-archive"})
    try:
        response = opener.open(req, timeout=60)
        data = response.read()
    except urllib.error.HTTPError as e:
        if e.code not in (301,302,303,307,308):
            raise
        signed = e.headers["Location"]
        assert signed.startswith("https://")
        with urllib.request.urlopen(signed, timeout=120) as response:
            data = response.read()
    assert len(data) == artifact["bytes"], name
    assert "sha256:" + digest(data) == artifact["digest"], name
    import io
    dest = root / destinations[name]
    dest.mkdir(parents=True)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        for member in z.infolist():
            p = PurePosixPath(member.filename)
            assert not p.is_absolute() and ".." not in p.parts, member.filename
            assert not member.filename.startswith("\\")
            if member.is_dir():
                continue
            target = dest.joinpath(*p.parts)
            target.parent.mkdir(parents=True, exist_ok=True)
            assert not target.exists(), target
            target.write_bytes(z.read(member))
    print("Verified original artifact", name, artifact["artifact_id"])

# Preserve the exact source snapshot, without git metadata or untracked inputs.
for folder in ["scripts", ".github/workflows"]:
    shutil.copytree(folder, root / "source" / folder)
for file in ["README.md", "docs/model_configuration_provenance.md",
             "docs/historical_package_evidence.csv", "docs/core_package_pins.csv"]:
    target = root / "source" / file
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(file, target)
(root / "manuscript").mkdir()
shutil.copyfile(manifest["manuscript"], root / "manuscript" / Path(manifest["manuscript"]).name)
(root / "provenance").mkdir()
(root / "provenance/frozen_artifact_manifest.json").write_text(json.dumps(manifest, indent=2))
(root / "provenance/source_commit.txt").write_text(source + "\n")
for subdir, filename, total in [
    ("numerical", "numeric-audit.json", 53),
    ("core", "core-audit.json", 94),
    ("remaining", "remaining-audit.json", 26),
]:
    # Report filename can vary; each dedicated artifact must contain one JSON report.
    reports = list((root / "validation" / subdir).glob("*.json"))
    assert len(reports) == 1, subdir
    report = json.loads(reports[0].read_text())
    assert report["passed"] == report["total"] == total, subdir
with (root / "supplement/table_index.csv").open(newline="") as f:
    tables = list(csv.DictReader(f))
assert len(tables) == len({r["table"] for r in tables}) == 24
for r in tables:
    with (root / "supplement" / r["filename"]).open(newline="") as f:
        assert sum(1 for _ in csv.reader(f)) - 1 == int(r["rows"])
with (root / "environment/reconstructed_session/checks.csv").open(newline="") as f:
    checks = list(csv.DictReader(f))
assert len(checks) == 10 and all(r["status"] == "PASS" for r in checks)
assert len(list((root / "figures").rglob("*.pdf"))) == 8
assert len(list((root / "figures").rglob("*.png"))) == 8
for ext in ["pdf","png"]:
    assert (root / "supplement" / ("FigS1_resampling."+ext)).is_file()
    for i in [2,3]:
        assert (root / "supplement" / f"FigS{i}.{ext}").is_file()
(root / "README.md").write_text("""# Global SDM benchmark: candidate evidence archive

NOT A FINAL RELEASE. Manuscript v0.17, exact source commit recorded in provenance.
Contains frozen figures, 24 supplemental tables, numerical checks, reconstructed
environment records, and source scripts. The original artifact ZIP digests
were checked before extraction. SHA256SUMS covers the extracted candidate files.

Figure visual review, full bibliography, author declarations, licensing, and
DOI remain pending. Intermediate model-level/fold-level input artifacts are
not comprehensively included. This bundle supports inspection of reported
results and methods, but is not a standalone full rerun package.
The public disdat source commit is specified in the manuscript; raw data
are not redistributed here. No license or author metadata is inferred.
Historical scripts may require GitHub Actions artifacts and software dependencies.
The new environment smoke test does not independently reproduce the benchmark.
""")
files = sorted(p for p in root.rglob("*") if p.is_file())
(root / "SHA256SUMS").write_text("".join(f"{digest(p.read_bytes())}  {p.relative_to(root).as_posix()}\n" for p in files))
for p in files:
    assert p.is_file()
with zipfile.ZipFile("Global-SDM-candidate-v0.17.zip", "w", zipfile.ZIP_DEFLATED) as z:
    for p in sorted(root.rglob("*")):
        if p.is_file():
            z.write(p, "Global-SDM-candidate-v0.17/" + p.relative_to(root).as_posix())
with zipfile.ZipFile("Global-SDM-candidate-v0.17.zip") as z:
    assert z.testzip() is None
print("Candidate archive assembled:", len(files)+1, "files; 173 checks, 10 smoke tests, 24 tables, 11 figure pairs.")
