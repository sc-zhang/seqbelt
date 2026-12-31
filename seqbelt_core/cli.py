"""Command-line dispatcher for seqbelt."""
import argparse

from . import __version__
from .commands import agp, bed, fasta, gff, simulate, synteny, vcf
from .message import emit_error


def build_parser():
    parser = argparse.ArgumentParser(
        prog="seqbelt",
        description="A lightweight collection of bioinformatics utilities implemented in pure Python",
    )
    parser.add_argument("-v", "--version", action="version", version="seqbelt " + __version__)
    sub = parser.add_subparsers(dest="category", metavar="<category>", title="Categories")
    sub.required = True

    for module in (fasta, gff, agp, bed, vcf, synteny, simulate):
        module.register(sub)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if not hasattr(args, "func"):
        parser.print_help()
        return 2
    try:
        args.func(args)
    except Exception as exc:
        emit_error("Error: %s" % exc)
        return 1
    return 0
