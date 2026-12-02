"""Read the NAME=value settings in config/*.sh, the same files the shell stages source.
One copy of each value serves shell and Python alike (D29)."""

from pathlib import Path

CONFIG_DIR = Path(__file__).resolve().parents[2] / "config"


## === START: Loader === ##
def load(*names: str) -> dict[str, str]:
    """Settings of the named config files (e.g. "review", "databases") as strings, keyed by variable name."""
    settings = {}
    for name in names:
        for line in (CONFIG_DIR / f"{name}.sh").read_text().splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            key, _, value = line.partition("=")
            if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
                value = value[1:-1]
            settings[key] = value
    return settings
## === END: Loader === ##
