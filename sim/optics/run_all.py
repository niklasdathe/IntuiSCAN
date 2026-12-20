"""Run every optics study (figures -> docs/figures/optics, data -> sim/optics/out).

python -m sim.optics.run_all [--quick]
"""
import sys

from .studies import options, transmitter_study, na_study, thermal, cast_l1
from . import mc_builds


def main():
    quick = "--quick" in sys.argv
    for mod in (options, transmitter_study, na_study, thermal, cast_l1):
        print("==", mod.__name__)
        mod.main()
    print("== mc_builds")
    mc_builds.main(["--n", "30" if quick else "200", "--dump", "20"])


if __name__ == "__main__":
    main()
