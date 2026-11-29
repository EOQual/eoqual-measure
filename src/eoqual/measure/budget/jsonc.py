"""Lecteur JSONC minimal : JSON avec commentaires ``//`` et ``/* */`` et virgules finales."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

_TRAILING_COMMA = re.compile(r",(\s*[}\]])")


def strip_comments(text: str) -> str:
    """Retire les commentaires situés hors des chaînes de caractères."""
    out: list[str] = []
    i, n = 0, len(text)
    in_string = False
    while i < n:
        c = text[i]
        if in_string:
            out.append(c)
            if c == "\\" and i + 1 < n:
                out.append(text[i + 1])
                i += 2
                continue
            if c == '"':
                in_string = False
            i += 1
        elif c == '"':
            in_string = True
            out.append(c)
            i += 1
        elif text.startswith("//", i):
            end = text.find("\n", i)
            i = n if end < 0 else end
        elif text.startswith("/*", i):
            end = text.find("*/", i + 2)
            if end < 0:
                raise ValueError("commentaire /* non fermé")
            i = end + 2
        else:
            out.append(c)
            i += 1
    return "".join(out)


def _remove_trailing_commas(text: str) -> str:
    # Hors chaînes seulement : découpage sur les littéraux, correction des intervalles.
    parts = re.split(r'("(?:\\.|[^"\\])*")', text)
    for k in range(0, len(parts), 2):
        parts[k] = _TRAILING_COMMA.sub(r"\1", parts[k])
    return "".join(parts)


def loads(text: str) -> Any:
    """Décode un texte JSONC."""
    return json.loads(_remove_trailing_commas(strip_comments(text)))


def load(path: str | Path) -> Any:
    """Lit un fichier JSONC (UTF-8)."""
    return loads(Path(path).read_text(encoding="utf-8"))
