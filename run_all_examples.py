"""Run the three public MRI examples sequentially with a shared segmentation cache."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

PROJECTS = ("bold-csf-coupling", "pvs-morphometry", "qsm-regional-features")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    folder = Path(__file__).resolve().parent
    default_dir = folder.parent if (folder / "run_example.py").is_file() else folder
    parser.add_argument("--directory", type=Path, default=default_dir,
                        help="Location for the three checkouts and their shared cache")
    parser.add_argument("--cache", type=Path, help="Override the shared data and software cache")
    args = parser.parse_args()
    root = args.directory.expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    cache = args.cache.expanduser().resolve() if args.cache else root / ".mri-example-cache"
    for name in PROJECTS:
        repo = root / name
        if name == "pvs-morphometry" and root == folder.parent and (folder / "run_example.py").is_file():
            repo = folder
        if repo.exists() and not (repo / "run_example.py").is_file():
            repo = root / ".mri-example-checkouts" / name
        if not repo.exists():
            repo.parent.mkdir(parents=True, exist_ok=True)
            url = f"https://github.com/FardinSamadikh/{name}.git"
            with TemporaryDirectory(prefix=".mri-clone-", dir=repo.parent) as tmp:
                checkout = Path(tmp) / name
                subprocess.run(["git", "clone", "--depth=1", url, str(checkout)], check=True)
                try:
                    checkout.rename(repo)
                except OSError:
                    if not (repo / "run_example.py").is_file():
                        raise
        entry = repo / "run_example.py"
        if not entry.is_file():
            parser.exit(1, f"Missing {entry}. Update this checkout or use a different --directory.\n")
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, str(entry), "--cache", str(cache)], cwd=repo, check=True)
    print("Results are in the run/example folder of each project.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, subprocess.CalledProcessError) as error:
        raise SystemExit(str(error))
