"""Check that the installed packages match the pinned requirements file.

The 00_setup_*.sh scripts run it after installing, so that the environment is
the one pinned in env/requirements-*.txt.

Usage:
    python check_env_pins.py <requirements.txt> <package> [<package> ...]

Exits with 1 and lists the differences if any version does not match.
"""
import re
import sys
from importlib.metadata import PackageNotFoundError, version


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    req_path, paquetes = argv[1], argv[2:]

    with open(req_path, encoding="utf-8") as fh:
        text = fh.read()
    pins = {
        k.lower(): v
        for k, v in re.findall(r"(?m)^([A-Za-z0-9_.\-]+)==([^\s;]+)", text)
    }

    bad = []
    for p in paquetes:
        expected = pins.get(p.lower())
        if expected is None:
            bad.append(f"  {p}: no pin in {req_path}")
            continue
        try:
            real = version(p)
        except PackageNotFoundError:
            real = "NOT INSTALLED"
        if real != expected:
            bad.append(f"  {p}: installed {real}, pinned {expected}")

    if bad:
        print(f"The environment does NOT match {req_path}:")
        print("\n".join(bad))
        print("\nStopping. An environment other than the one of the published run")
        print("produces numbers that are not comparable with those of the manuscript.")
        return 1

    print(f"The {len(paquetes)} versions match {req_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
