"""PyQt6 desktop interface."""

__all__ = ["main"]


def main() -> int:
    from .app import main as _main

    return _main()
