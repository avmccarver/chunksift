"""Command-line interface.

    chunksift known CONFIG.toml [--outdir DIR] [--r-tol X] [--z-tol X] [--dm-tol X]
                                [--r-reference mid|start] [--no-plots]
    chunksift plot OUTDIR
    chunksift test
"""

from __future__ import annotations

import argparse
import os
import sys
import warnings

from . import __version__
from .config import load_config


def _overrides(args) -> dict:
    o: dict = {"known": {}, "output": {}}
    if args.outdir:
        o["output"]["outdir"] = args.outdir
    for name in ("r_tol", "z_tol", "dm_tol", "r_reference"):
        val = getattr(args, name)
        if val is not None:
            o["known"][name] = val
    return o


def cmd_known(args) -> int:
    from .known import run_known
    from .plots import make_all
    cfg = load_config(args.config, _overrides(args))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run_known(cfg)
    for w in caught:
        print(f"warning: {w.message}", file=sys.stderr)
    if not args.no_plots:
        for p in make_all(cfg["output"]["outdir"], cfg):
            print(f"Wrote {p}")
    return 0


def cmd_plot(args) -> int:
    from .plots import make_all
    cfg = load_config(args.config) if args.config else None
    for p in make_all(args.outdir, cfg):
        print(f"Wrote {p}")
    return 0


def cmd_test(args) -> int:
    import pytest
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return pytest.main([os.path.join(here, "tests"), "-v"])


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="chunksift",
                                description="Sift PRESTO short-chunk candidates (Part A: known pulsars).")
    p.add_argument("--version", action="version", version=f"chunksift {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    k = sub.add_parser("known", help="find, count and zap known pulsars")
    k.add_argument("config", help="TOML input file")
    k.add_argument("--outdir")
    k.add_argument("--r-tol", dest="r_tol", type=float)
    k.add_argument("--z-tol", dest="z_tol", type=float)
    k.add_argument("--dm-tol", dest="dm_tol", type=float)
    k.add_argument("--r-reference", dest="r_reference", choices=["mid", "start"])
    k.add_argument("--no-plots", action="store_true")
    k.set_defaults(func=cmd_known)

    pl = sub.add_parser("plot", help="remake plots from an output directory")
    pl.add_argument("outdir")
    pl.add_argument("--config", help="config, to draw the tolerance box")
    pl.set_defaults(func=cmd_plot)

    t = sub.add_parser("test", help="run the test suite")
    t.set_defaults(func=cmd_test)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
