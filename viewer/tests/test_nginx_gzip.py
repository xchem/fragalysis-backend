"""Response compression in the backend nginx (issue #1105).

Nothing else in the request path compresses responses: Django has no
GZipMiddleware and the Kubernetes ingress does not set ``use-gzip``. The
nginx defaults compress ``text/html`` only, and do not compress a response
to a request that came through a proxy. So nginx must name the types to
compress, and compress proxied requests too.
"""

import re
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]


def _active_directives(conf: str, name: str) -> list[str]:
    """The values of every active (not commented out) directive with this name."""
    return [
        m.group(1).strip()
        for m in re.finditer(
            r"^\s*" + re.escape(name) + r"\s+([^;]*);", conf, re.MULTILINE
        )
    ]


def _nginx_conf() -> str:
    return (_REPO_ROOT / "nginx.conf").read_text()


def test_gzip_is_on():
    assert _active_directives(_nginx_conf(), "gzip") == ["on"]


def test_gzip_compresses_proxied_requests():
    assert _active_directives(_nginx_conf(), "gzip_proxied") == ["any"]


def test_gzip_adds_the_vary_header():
    assert _active_directives(_nginx_conf(), "gzip_vary") == ["on"]


def test_gzip_compresses_api_and_static_content_types():
    gzip_types = _active_directives(_nginx_conf(), "gzip_types")
    assert len(gzip_types) == 1, "Expected exactly one active gzip_types"

    types = set(gzip_types[0].split())
    for expected in (
        "application/json",
        "application/javascript",
        "text/css",
        "text/plain",
    ):
        assert expected in types, f"gzip_types does not include {expected}"
