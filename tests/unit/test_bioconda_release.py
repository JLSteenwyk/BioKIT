import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
from urllib.error import HTTPError, URLError
from zipfile import ZipFile

import pytest

# The release tooling has its own requirements (scripts/bioconda/requirements.txt);
# the Bioconda workflow and the quality job install them.
pytest.importorskip("ruamel.yaml")

from scripts.bioconda import publish, sync  # noqa: E402


RECIPE = '''{% set name = "jlsteenwyk-biokit" %}
{% set version = "1.3.1" %}

package:
  name: "{{ name|lower }}"
  version: "{{ version }}"
source:
  url: "https://pypi.io/{{ name }}/{{ version }}.tar.gz"
  sha256: old
build:
  noarch: python
  number: 0
  entry_points:
    - biokit = biokit.biokit:main
    - bk_old = biokit.biokit:old
  script: "{{ PYTHON }} -m pip install . --no-deps"
  run_exports:
    - {{ pin_subpackage('jlsteenwyk-biokit', max_pin="x") }}
requirements:
  host:
    - python >=3.10
    - pip
    - setuptools
  run:
    - python >=3.10
test:
  imports:
    - biokit
  commands:
    - biokit --help
    - bk_old --help
    - echo keep-this-test
about:
  license: MIT
extra:
  recipe-maintainers:
    - JLSteenwyk
'''
ENTRIES = {"biokit": "biokit.biokit:main", "bk_new": "biokit.biokit:new"}
SOURCE = {"url": "https://files.pythonhosted.org/jlsteenwyk_biokit.tar.gz",
          "filename": "jlsteenwyk_biokit.tar.gz", "digests": {"sha256": "a" * 64}}


def make_wheel(version="1.3.1", requirements="Requires-Dist: numpy>=1.24\n", python=">=3.10",
               entries="biokit = biokit.biokit:main\nbk_new = biokit.biokit:new\n"):
    buffer = io.BytesIO()
    with ZipFile(buffer, "w") as archive:
        archive.writestr("jlsteenwyk_biokit.dist-info/METADATA", (
            f"Name: jlsteenwyk-biokit\nVersion: {version}\nRequires-Python: {python}\n{requirements}\n"
        ))
        archive.writestr("jlsteenwyk_biokit.dist-info/entry_points.txt", "[console_scripts]\n" + entries)
    return buffer.getvalue()


def update(text=RECIPE, version="1.3.1", test_changed=False):
    return sync.update_recipe(text, version, SOURCE, ENTRIES, "python >=3.11",
                              ["numpy >=1.24", "matplotlib-base >=3.7"], test_changed)


@pytest.mark.parametrize("value", ["v1.3.1", "1.3.1"])
def test_stable_version(value):
    assert sync.release_version(value) == "1.3.1"


@pytest.mark.parametrize("value", ["1.3", "1.3.1rc1", "1.3.1.dev1", "1.3.1+local", "$(id)", "../1.3.1"])
def test_reject_invalid_version(value):
    with pytest.raises(ValueError, match="stable"):
        sync.release_version(value)


def test_metadata_uses_release_not_checkout_and_drops_unused_cython():
    entries, python, deps = sync.wheel_metadata(make_wheel(requirements=(
        "Requires-Dist: matplotlib>=3.7\nRequires-Dist: biopython>=1.82\nRequires-Dist: cython\n"
    )), "1.3.1")
    assert entries == ENTRIES
    assert python == "python >=3.10"
    assert deps == ["biopython >=1.82", "matplotlib-base >=3.7"]


@pytest.mark.parametrize("requirement,match", [
    ("new-dependency>=1", "Unknown dependency"),
    ('numpy>=1; python_version < "3.12"', "manual mapping"),
    ("numpy[extra]>=1", "manual mapping"),
    ("numpy @ https://example.com/numpy.whl", "manual mapping"),
    ("numpy~=1.24", "Unsupported Conda"),
])
def test_reject_unmapped_requirements(requirement, match):
    with pytest.raises(ValueError, match=match):
        sync.wheel_metadata(make_wheel(requirements=f"Requires-Dist: {requirement}\n"), "1.3.1")


@pytest.mark.parametrize("kwargs,match", [
    ({"version": "1.3.0"}, "name/version"),
    ({"python": ""}, "Requires-Python"),
    ({"requirements": ""}, "runtime dependency"),
    ({"entries": "biokit = os:system\n"}, "invalid biokit"),
    ({"entries": "biokit = biokit.biokit:main\nbk_x = os:system\n"}, "Unexpected console"),
])
def test_reject_invalid_wheel(kwargs, match):
    with pytest.raises(ValueError, match=match):
        sync.wheel_metadata(make_wheel(**kwargs), "1.3.1")


def test_verify_artifact_hash(monkeypatch):
    artifact = dict(SOURCE, digests={"sha256": hashlib.sha256(b"wheel").hexdigest()})
    monkeypatch.setattr(sync, "read_url", lambda url: b"wheel")
    assert sync.verified_download(artifact) == b"wheel"
    with pytest.raises(ValueError, match="Checksum mismatch"):
        sync.verified_download(SOURCE)


@pytest.mark.parametrize("url", ["http://files.pythonhosted.org/a", "https://example.org/a", "file:///tmp/a"])
def test_reject_artifact_origin(url):
    with pytest.raises(ValueError, match="HTTPS artifact"):
        sync.verified_download(dict(SOURCE, url=url))


def test_waits_for_pypi_and_both_artifacts(monkeypatch):
    wheel = {"filename": "jlsteenwyk_biokit-1.3.1-py3-none-any.whl", "packagetype": "bdist_wheel"}
    source = dict(SOURCE, packagetype="sdist")
    responses = iter([
        HTTPError("url", 404, "not found", {}, None),
        {"info": {"version": "1.3.1"}, "urls": [wheel]},
        {"info": {"version": "1.3.1"}, "urls": [wheel, source]},
    ])

    def read(url):
        response = next(responses)
        if isinstance(response, Exception):
            raise response
        return json.dumps(response).encode()
    monkeypatch.setattr(sync, "read_url", read)
    monkeypatch.setattr(sync.time, "sleep", lambda delay: None)
    assert sync.wait_for_release("1.3.1", attempts=3) == (wheel, source)


def test_wait_has_bounded_retries(monkeypatch):
    def read(url):
        raise URLError("offline")
    monkeypatch.setattr(sync, "read_url", read)
    with pytest.raises(ValueError, match="unavailable"):
        sync.wait_for_release("1.3.1", attempts=1)


def test_recipe_build_bump_preserves_jinja_and_unrelated_fields():
    result = update()
    _, parsed, _, _, version = sync.parse_recipe(result)
    assert version == "1.3.1"
    assert parsed["build"]["number"] == 1
    assert parsed["extra"]["recipe-maintainers"] == ["JLSteenwyk"]
    assert "{{ PYTHON }}" in result
    assert "{{ pin_subpackage('jlsteenwyk-biokit', max_pin=\"x\") }}" in result
    assert "/j/jlsteenwyk-biokit/jlsteenwyk_biokit-{{ version }}.tar.gz" in result
    assert parsed["requirements"]["host"] == ["python >=3.11", "pip", "setuptools"]
    assert "bk_old --help" not in parsed["test"]["commands"]
    assert "bk_new --help" in parsed["test"]["commands"]
    assert "echo keep-this-test" in parsed["test"]["commands"]
    # run_test.py runs automatically; it must not be a command or listed file,
    # because Bioconda's mulled test does not mount recipe files.
    assert sync.TEST_NAME == "run_test.py"
    assert "files" not in parsed["test"]
    assert not any(sync.TEST_NAME in c for c in parsed["test"]["commands"])
    assert update(result) == result


def test_new_version_resets_build_number():
    result = update(update(), version="1.4.0")
    _, parsed, _, _, version = sync.parse_recipe(result)
    assert version == "1.4.0"
    assert parsed["build"]["number"] == 0


def test_test_only_change_bumps_build_once():
    result = update(update(), test_changed=True)
    assert sync.parse_recipe(result)[1]["build"]["number"] == 2
    assert update(result) == result


def test_refuse_downgrade_and_unsupported_template():
    with pytest.raises(ValueError, match="downgrade"):
        update(version="1.3.0")
    with pytest.raises(ValueError, match="Unsupported Jinja"):
        update(RECIPE + "{% if linux %}\n")


def test_detect_conflicting_pull_request(monkeypatch):
    pull = {"number": 123, "url": "https://github.com/example/123", "headRefName": "autobump"}

    def gh(*args):
        if args[0] == "pr":
            return [pull]
        return [[{"filename": "recipes/jlsteenwyk-biokit/meta.yaml"}]]
    monkeypatch.setattr(publish, "gh_json", gh)
    with pytest.raises(ValueError, match="Another BioKIT recipe PR"):
        publish.check_pull_requests("JLSteenwyk/bioconda-recipes", "biokit-release/1.3.1")


def test_reuse_own_pr_and_ignore_unrelated_files(monkeypatch):
    own = {"number": 1, "url": "own", "headRefName": "biokit-release/1.3.1",
           "headRepositoryOwner": {"login": "JLSteenwyk"},
           "headRepository": {"name": "bioconda-recipes"}}
    other = {"number": 2, "url": "other", "headRefName": "other"}
    monkeypatch.setattr(publish, "gh_json", lambda *args: (
        [own, other] if args[0] == "pr" else [[{"filename": "recipes/biokit/meta.yaml"}]]
    ))
    assert publish.check_pull_requests("JLSteenwyk/bioconda-recipes", "biokit-release/1.3.1") == own


def test_publish_requires_explicit_credential(monkeypatch, tmp_path):
    monkeypatch.delenv("GH_TOKEN", raising=False)
    monkeypatch.setattr(sys, "argv", ["publish", "--artifact", str(tmp_path), "--checkout", str(tmp_path)])
    with pytest.raises(ValueError, match="BIOCONDA_GITHUB_TOKEN"):
        publish.main()


def test_cli_sync_and_second_run_are_idempotent(monkeypatch, tmp_path):
    recipe = tmp_path / "recipe"
    recipe.mkdir()
    (recipe / "meta.yaml").write_text(RECIPE)
    result = tmp_path / "result.json"
    monkeypatch.setattr(sync, "wait_for_release", lambda *args: ({"wheel": True}, SOURCE))
    monkeypatch.setattr(sync, "verified_download", lambda artifact: make_wheel() if "wheel" in artifact else b"source")
    monkeypatch.setattr(sys, "argv", ["sync", "--version", "v1.3.1", "--recipe", str(recipe), "--output", str(result)])
    sync.main()
    assert json.loads(result.read_text())["changed"] is True
    first = (recipe / "meta.yaml").read_text()
    sync.main()
    assert json.loads(result.read_text())["changed"] is False
    assert (recipe / "meta.yaml").read_text() == first
    assert (recipe / sync.TEST_NAME).exists()


def test_release_workflow_security_contract():
    from ruamel.yaml import YAML
    root = Path(__file__).resolve().parents[2]
    workflow = YAML(typ="safe").load((root / ".github/workflows/bioconda-release.yml").read_text())
    assert workflow["on"]["release"]["types"] == ["published"]
    assert workflow["on"]["workflow_dispatch"]["inputs"]["dry_run"]["default"] is True
    assert workflow["permissions"] == {"contents": "read"}
    assert workflow["concurrency"]["cancel-in-progress"] is False
    build = workflow["jobs"]["build"]
    assert "secrets." not in json.dumps(build)
    assert workflow["jobs"]["publish"]["needs"] == "build"
    for job in workflow["jobs"].values():
        for step in job["steps"]:
            if "uses" in step:
                assert len(step["uses"].split("@")[1]) == 40


def test_publisher_pushes_once_and_reuses_branch_without_force(monkeypatch, tmp_path):
    """Exercise real Git operations with local remotes; mock only GitHub APIs."""
    upstream = tmp_path / "upstream"
    fork = tmp_path / "fork.git"
    artifact = tmp_path / "artifact"
    artifact.mkdir()
    (artifact / "recipe").mkdir()
    subprocess.run(["git", "init", "-b", "master", str(upstream)], check=True, capture_output=True)

    def git(*args):
        return subprocess.check_output(["git", "-C", str(upstream), *args], text=True).strip()
    git("config", "user.name", "Test")
    git("config", "user.email", "test@example.com")
    recipe = upstream / "recipes" / "jlsteenwyk-biokit"
    recipe.mkdir(parents=True)
    (recipe / "meta.yaml").write_text(RECIPE)
    git("add", ".")
    git("commit", "-m", "Initial upstream")
    subprocess.run(["git", "clone", "--bare", str(upstream), str(fork)], check=True, capture_output=True)
    manifest = {"version": "1.3.1", "changed": True, "entry_points": 2,
                "source_sha256": "a" * 64, "recipe_tree": git("rev-parse", "HEAD:recipes/jlsteenwyk-biokit")}
    (artifact / "result.json").write_text(json.dumps(manifest))
    (artifact / "recipe" / "meta.yaml").write_text(update())
    (artifact / "recipe" / sync.TEST_NAME).write_text("print('package test')\n")
    real_run = publish.run
    calls = []
    pulls = []

    def run(*args, cwd=None):
        calls.append(args)
        if args[0] == "gh":
            if args[1:3] == ("auth", "setup-git"):
                return ""
            if args[1:3] == ("pr", "create"):
                pulls.append({"number": 1, "url": "https://example.com/pr/1"})
                return pulls[0]["url"]
            if args[1:3] == ("api", "--method") and args[3] == "PATCH":
                assert args[4] == f"repos/{publish.UPSTREAM}/pulls/1"
                assert args[5] == "-f" and args[6].startswith("body=")
                return ""
            raise AssertionError(args)
        args = tuple(str(arg).replace(f"https://github.com/{publish.UPSTREAM}.git", str(upstream))
                     .replace("https://github.com/JLSteenwyk/bioconda-recipes.git", str(fork)) for arg in args)
        return real_run(*args, cwd=cwd)
    monkeypatch.setattr(publish, "run", run)
    monkeypatch.setattr(publish, "gh_json", lambda *args: {
        "fork": True, "parent": {"full_name": publish.UPSTREAM},
    })
    monkeypatch.setattr(publish, "check_pull_requests", lambda *args: pulls[0] if pulls else None)
    monkeypatch.setenv("GH_TOKEN", "test-token-not-used-for-network")
    monkeypatch.delenv("GITHUB_STEP_SUMMARY", raising=False)
    for index in range(2):
        monkeypatch.setattr(sys, "argv", [
            "publish", "--artifact", str(artifact), "--checkout", str(tmp_path / f"checkout-{index}"),
        ])
        publish.main()
    assert len(pulls) == 1
    assert sum(args[:2] == ("git", "commit") for args in calls) == 1
    assert not any("--force" in args or "--force-with-lease" in args for args in calls)
    assert any(args[:4] == ("gh", "api", "--method", "PATCH") for args in calls)
    assert not any(args[:3] == ("gh", "pr", "edit") for args in calls)
    # A changed upstream recipe invalidates the previously built artifact.
    (recipe / "meta.yaml").write_text(RECIPE + "# upstream changed\n")
    git("add", ".")
    git("commit", "-m", "Change upstream recipe")
    monkeypatch.setattr(sys, "argv", [
        "publish", "--artifact", str(artifact), "--checkout", str(tmp_path / "stale-checkout"),
    ])
    with pytest.raises(ValueError, match="changed during the build"):
        publish.main()
