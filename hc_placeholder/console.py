import os
import sys


RESET = "\033[0m"
STYLES = {
    "prog": "\033[1;36m",
    "heading": "\033[1;34m",
    "option": "\033[1;32m",
    "metavar": "\033[36m",
    "info": "\033[1;34m",
    "warn": "\033[1;33m",
    "error": "\033[1;31m",
    "hint": "\033[36m",
    "cmd": "\033[35m",
    "path": "\033[36m",
    "success": "\033[1;32m",
    "rule": "\033[2m",
}

_enabled = False


def should_color(mode: str = "auto", stream=None) -> bool:
    if mode == "always":
        return True

    if mode == "never":
        return False

    if os.environ.get("NO_COLOR"):
        return False

    if os.environ.get("FORCE_COLOR"):
        return True

    if stream is None:
        stream = sys.stderr

    return hasattr(stream, "isatty") and stream.isatty()


def configure_color(mode: str = "auto", stream=None):
    global _enabled
    _enabled = should_color(mode, stream=stream)


def color_enabled() -> bool:
    return _enabled


def style(text, role: str) -> str:
    text = str(text)
    if not _enabled:
        return text

    code = STYLES.get(role)
    if not code:
        return text

    return f"{code}{text}{RESET}"


def tag(name: str, role: str) -> str:
    return style(f"[{name}]", role)


def info(label: str, value):
    print(f"{tag('INFO', 'info')} {label:<19}: {style(value, 'path')}")


def warn(message: str):
    print(f"{tag('WARN', 'warn')} {message}", file=sys.stderr)


def command(cmd):
    print(f"{tag('CMD', 'cmd')} {' '.join(str(x) for x in cmd)}")


def rule(width: int = 70):
    print(style("=" * width, "rule"))
