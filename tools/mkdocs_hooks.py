"""MkDocs hooks for the documentation site (see mkdocs.yml).

Two jobs:

- The docstrings use Sphinx roles such as :func:`dlnmpy.crosspred`, which
  mkdocstrings shows literally. ``on_page_content`` drops the role, keeps the
  name as code, and shortens ``~package.module.Name`` to ``Name`` as Sphinx
  would.
- ``on_post_build`` writes the documentation for language models next to the
  HTML: a Markdown copy of every page (``quickstart.md`` beside
  ``quickstart/``), ``llms.txt`` (an index, see https://llmstxt.org) and
  ``llms-full.txt`` (the guides and the API reference in one file). They are
  made from the same sources as the pages, so they cannot fall behind.
"""

import importlib
import inspect
import posixpath
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

_ROLE = re.compile(r":(?:func|meth|class|attr|mod|data|obj|exc):<code>~?([^<]*)</code>")

# background pages: linked from llms.txt under "Optional", left out of llms-full.txt
OPTIONAL = {"index.md", "validation.md", "theory.md", "porting-guide.md", "defects.md"}


def _short(match):
    whole = match.group(0)
    name = match.group(1)
    if "<code>~" in whole:
        name = name.rsplit(".", 1)[-1]
    return f"<code>{name}</code>"


def on_page_content(html, **kwargs):
    return _ROLE.sub(_short, html)


def on_post_page(output, page, config, **kwargs):
    """Point agents that read the HTML to the Markdown copy."""
    url = posixpath.join(config["site_url"], page.file.src_uri)
    tag = f'<link rel="alternate" type="text/markdown" href="{url}">'
    return output.replace("</head>", f"{tag}</head>", 1)


# --- docstrings as Markdown ---------------------------------------------------
def _resolve(path):
    """The object named by a mkdocstrings identifier."""
    parts = path.split(".")
    for i in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:i]))
        except ModuleNotFoundError:
            continue
        for p in parts[i:]:
            obj = getattr(obj, p)
        return obj
    raise ImportError(path)


def _public_name(obj):
    import dlnmpy
    name = obj.__name__
    if name in dlnmpy.__all__:
        return f"dl.{name}"
    return "dl." + obj.__module__.split(".", 1)[1] + f".{name}"


def _doc(obj, indent=""):
    text = inspect.getdoc(obj) or ""
    text = re.sub(r":(?:func|meth|class|attr|mod|data|obj|exc):`~?(?:dlnmpy\.)?([^`]*)`", r"`\1`", text)
    return "\n".join((indent + line).rstrip() for line in f'"""{text}\n"""'.split("\n"))


def _signature(obj, name, skip_self=False):
    sig = inspect.signature(obj)
    params = [p.replace(annotation=p.empty) for p in sig.parameters.values()]
    if skip_self:
        params = params[1:]
    text = str(sig.replace(parameters=params, return_annotation=sig.empty))
    # a function as a default prints with its address, which changes on every build
    return name + re.sub(r"<function (\w+) at 0x[0-9a-f]+>", r"\1", text)


def _render(obj, level):
    name = _public_name(obj)
    out = [f"{'#' * level} {name}", "", "```python"]
    if inspect.isclass(obj):
        # these objects are returned by functions, never built by hand
        out += [f"class {name}", _doc(obj)]
        for k, v in vars(obj).items():
            if k.startswith("_"):
                continue
            if isinstance(v, property):
                out += ["", f"    .{k}", _doc(v, "        ")]
            elif inspect.isfunction(v):
                out += ["", "    " + _signature(v, f".{k}", skip_self=True), _doc(v, "        ")]
    else:
        out += [_signature(obj, name), _doc(obj)]
    return "\n".join([*out, "```", ""])


def _expand(match):
    path, options = match.group(1), match.group(2) or ""
    level = re.search(r"heading_level: (\d)", options)
    level = int(level.group(1)) if level else 2
    members = re.search(r"members: \[(.*?)\]", options, re.S)
    obj = _resolve(path)
    if members is None:
        return _render(obj, level)
    return "\n".join(_render(getattr(obj, m.strip()), level) for m in members.group(1).split(","))


def markdown_page(src):
    """Front matter fields and Markdown of a page, with the API filled in."""
    meta = {}
    m = re.match(r"---\n(.*?)\n---\n+", src, re.S)
    if m:
        meta = dict(line.split(": ", 1) for line in m.group(1).split("\n") if ": " in line)
        src = src[m.end():]
    src = re.sub(r"^::: (\S+)\n((?:[ \t]+.*\n?|\n(?=[ \t]))*)", _expand, src, flags=re.M)
    src = re.sub(r"^</?div.*\n\n?", "", src, flags=re.M)
    src = re.sub(r"\{ \.md-button \}", "", src)
    return meta, src.strip() + "\n"


def _absolute(md, src_uri, site_url):
    """Relative links of a page as absolute links to the Markdown copies."""
    here = posixpath.dirname(src_uri)

    def fix(m):
        return f"]({site_url}{posixpath.normpath(posixpath.join(here, m.group(1)))}{m.group(2) or ''})"
    return re.sub(r"\]\((?!https?:|mailto:|#)([^)#\s]+)(#[^)\s]*)?\)", fix, md)


def _title(md):
    return re.search(r"^# (.+)$", md, re.M).group(1)


def on_post_build(config, **kwargs):
    site, docs = Path(config["site_dir"]), Path(config["docs_dir"])
    url = config["site_url"].rstrip("/") + "/"

    order = []

    def walk(nav):
        for item in nav:
            value = next(iter(item.values())) if isinstance(item, dict) else item
            if isinstance(value, list):
                walk(value)
            else:
                order.append(value)
    walk(config["nav"])

    pages = {}
    for uri in order:
        meta, md = markdown_page((docs / uri).read_text(encoding="utf-8"))
        pages[uri] = (meta, md)
        target = site / uri
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(md, encoding="utf-8")

    agents = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
    using = agents[agents.index("## Using dlnmpy"):agents.index("## Changing this repository")].strip()
    about = (f"# dlnmpy\n\n> {config['site_description']}. A port of R's dlnm for exposures with delayed "
             "effects, mostly temperature and daily deaths, with the minimum mortality temperature, "
             "attributable risk, two-stage designs and figures.\n\n")

    def link(uri):
        meta, md = pages[uri]
        text = f": {meta['description']}" if meta.get("description") else ""
        return f"- [{_title(md)}]({url}{uri}){text}"

    guides = [u for u in order if u not in OPTIONAL and not u.startswith("api/")]
    api = [u for u in order if u.startswith("api/")]
    optional = [u for u in order if u in OPTIONAL and u != "index.md"]
    index = [about.rstrip(), "", f"Everything below except the optional pages is in one file: <{url}llms-full.txt>",
             "", using.replace("## Using dlnmpy\n\n", "", 1), "",
             "## Guides", "", *map(link, guides), "", "## API reference", "", *map(link, api), "",
             "## Optional", "", *map(link, optional), "",]
    (site / "llms.txt").write_text("\n".join(index), encoding="utf-8")

    full = [about + using] + [_absolute(pages[u][1], u, url).strip() for u in guides + api]
    (site / "llms-full.txt").write_text("\n\n---\n\n".join(full) + "\n", encoding="utf-8")
