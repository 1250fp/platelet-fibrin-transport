"""Run one corrected stack at a condition from the paper."""
import argparse
from .mechanical_runner import DESIGN, TRACTIONS, run_stack


def main(argv=None):
    p = argparse.ArgumentParser(prog="planarclot", description="PlanarClot: " + __doc__, allow_abbrev=False)
    p.add_argument("--m", type=int, choices=DESIGN, default=8, help="slabs per stack (default: 8)")
    p.add_argument("--rep", type=int, default=1, help="replica number (default: 1)")
    p.add_argument("--f0", type=float, choices=TRACTIONS, default=2.233, help="traction in nN (default: 2.233)")
    p.add_argument("--diagnostics", action="store_true",
                   help="build the full per-step report and print an interval summary at each saved frame")
    p.add_argument("--out", help="parent output folder (default: runs_corrected, or runs_diagnostic with --diagnostics)")
    args = p.parse_args(argv)
    try:
        out = args.out or ("runs_diagnostic" if args.diagnostics else "runs_corrected")
        folder = run_stack(args.m, args.rep, args.f0, out, diagnostics=args.diagnostics)
    except ValueError as exc:
        p.error(str(exc))
    print(f"Complete: {folder}")
    return 0
