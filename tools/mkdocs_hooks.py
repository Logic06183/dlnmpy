"""MkDocs hook for the documentation site (see mkdocs.yml).

The docstrings use Sphinx roles such as :func:`dlnmpy.crosspred`, which
mkdocstrings shows literally. This drops the role, keeps the name as code, and
shortens ``~package.module.Name`` to ``Name`` as Sphinx would.
"""

import re

_ROLE = re.compile(r":(?:func|meth|class|attr|mod|data|obj|exc):<code>~?([^<]*)</code>")


def _short(match):
    whole = match.group(0)
    name = match.group(1)
    if "<code>~" in whole:
        name = name.rsplit(".", 1)[-1]
    return f"<code>{name}</code>"


def on_page_content(html, **kwargs):
    return _ROLE.sub(_short, html)
