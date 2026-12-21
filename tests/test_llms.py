"""The files for language models: complete, and every link in them exists."""

import importlib.util
import inspect
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

import dlnmpy as dl

pytest.importorskip("mkdocs")
pytest.importorskip("mkdocstrings")

ROOT = Path(__file__).resolve().parents[1]
URL = "https://logic06183.github.io/dlnmpy/"
if not (ROOT / "mkdocs.yml").exists():
    pytest.skip("no documentation sources (sdist)", allow_module_level=True)


@pytest.fixture(scope="module")
def site(tmp_path_factory):
    out = tmp_path_factory.mktemp("site")
    r = subprocess.run([sys.executable, "-m", "mkdocs", "build", "--strict", "-q", "-d", str(out)],
                       cwd=ROOT, capture_output=True, text=True, env={**os.environ, "NO_MKDOCS_2_WARNING": "1"})
    assert r.returncode == 0, r.stderr[-2000:]
    return out


def _headings(md):
    """Anchors of a Markdown page, as the toc extension makes them."""
    from markdown.extensions.toc import slugify
    return {slugify(re.sub(r"[`*]", "", h), "-") for h in re.findall(r"^#+ (.+)$", md, re.M)}


def test_every_page_has_a_markdown_copy(site):
    pages = [p.relative_to(ROOT / "docs") for p in (ROOT / "docs").rglob("*.md")]
    assert len(pages) >= 20
    for p in pages:
        md = (site / p).read_text(encoding="utf-8")
        assert md.startswith("# ") and "\n::: " not in md and not re.search(r":(func|meth|class):", md), p
        html = site / (p.parent if p.name == "index.md" else p.with_suffix("")) / "index.html"
        assert f'type="text/markdown" href="{URL}{p.as_posix()}"' in html.read_text(encoding="utf-8")


@pytest.mark.parametrize("name", ["llms.txt", "llms-full.txt"])
def test_links_resolve(site, name):
    text = (site / name).read_text(encoding="utf-8")
    links = re.findall(re.escape(URL) + r"([^)>\s#]*)(?:#([^)>\s]+))?", text)
    assert len(links) > 15
    for path, anchor in links:
        target = site / path
        if target.is_dir():
            target = target / "index.html"
        assert target.is_file(), path
        if anchor and target.suffix == ".md":
            assert anchor in _headings(target.read_text(encoding="utf-8")), (path, anchor)
    assert not re.search(r"\]\((?!https?:|#|mailto)", text), "relative link"


def test_llms_txt_lists_every_page(site):
    text = (site / "llms.txt").read_text(encoding="utf-8")
    assert text.startswith("# dlnmpy\n\n> ")
    for p in (ROOT / "docs").rglob("*.md"):
        uri = p.relative_to(ROOT / "docs").as_posix()
        assert uri == "index.md" or f"({URL}{uri}): " in text, uri


def test_llms_full_documents_every_public_name(site):
    text = (site / "llms-full.txt").read_text(encoding="utf-8")
    for n in dl.__all__:
        obj = getattr(dl, n)
        if inspect.ismodule(obj):
            assert f"dl.{n}." in text or f"`{n}`" in text or f"{n}.py" in text or f"dlnmpy.{n}" in text, n
            continue
        assert re.search(rf"^#+ dl\.{n}$", text, re.M), n
        assert inspect.getdoc(obj).split("\n")[0].split(":func:")[0][:40] in text, n
    assert " at 0x" not in text and "criterion=qaic" in text
    # small enough for one prompt: about four characters a token
    assert len(text) < 200_000


def test_sphinx_roles_become_code():
    spec = importlib.util.spec_from_file_location("hooks", ROOT / "tools" / "mkdocs_hooks.py")
    hooks = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(hooks)
    assert ":func:" not in hooks._doc(dl.crosspred) and "`crosspred`" in hooks._doc(dl.CrossPred)
