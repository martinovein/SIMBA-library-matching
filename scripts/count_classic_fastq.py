"""Count predefined classic library sequences."""
from shared.experiment import parse, run


def main(argv=None):
    return run(parse("classic", argv))


if __name__ == "__main__":
    raise SystemExit(main())
