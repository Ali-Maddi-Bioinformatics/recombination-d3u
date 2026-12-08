"""Project entry point: python main.py init, validate, or run."""

from recombination.cli.config_cli import main
# Preserve the former callable interface; its scientific imports remain lazy.
from recombination.legacy.driver import legacy_main


if __name__ == "__main__":
    raise SystemExit(main())
