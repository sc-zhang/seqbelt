"""Console message output helpers."""
import sys


def emit(message="", end="\n"):
    """Write a message to stdout."""
    print(message, end=end)


def emit_error(message):
    """Write an error message to stderr."""
    print(message, file=sys.stderr)
