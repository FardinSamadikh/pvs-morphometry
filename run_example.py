"""Run PVS morphometry from MRI and a PVS annotation, including anatomical region segmentation."""
import argparse
import base64
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import venv

from automatic_regions import MODEL_ENVIRONMENT, REVISION, digest, fetch, locked, segment

ROOT = Path(__file__).resolve().parent
ACQUIRED = ROOT / "walkthrough" / "acquired"
DATASET = "https://openneuro.org/crn/datasets/ds005595/snapshots/1.0.0/files/"
INPUTS = {
    "t2": ("sub-001:anat:sub-001_T2w.nii.gz",
           "65695d607b32cd1b37e692428fe1dcda58fe8321e360b22cec2d1eb33e0c806c"),
    "pvs": ("derivatives:mask:sub-001:sub-001_desc-mask_PVS.nii.gz",
            "92916143451c22b2eed55f92e3b0adf6fc266274970f7ac5b890b2620f8c049d"),
}


def analysis_python(cache):
    requirements = [ROOT / "requirements.txt", ROOT / "requirements-example.txt"]
    version = f"{sys.version_info.major}.{sys.version_info.minor}"
    fingerprint = hashlib.sha256(b"".join(f.read_bytes() for f in requirements)).hexdigest()[:12]
    env = cache / f"analysis-py{version}-{fingerprint}"
    python = env / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    complete = env / ".ready"
    if not (complete.is_file() and python.is_file()):
        print("Preparing an isolated Python analysis environment…", flush=True)
        venv.EnvBuilder(with_pip=True).create(env)
        subprocess.run([str(python), "-m", "pip", "install", "--disable-pip-version-check",
                        "--prefer-binary", "-r", str(requirements[-1])], check=True)
        complete.touch()
    return python


def acquire(cache, name, member, expected):
    path = cache / "ds005595-v1.0.0" / (name + ".nii.gz")
    fetch((DATASET + member, path, expected))
    return path


def portable_viewer(data, out):
    viewer = ACQUIRED / "viewer"
    bundle = {"components": json.loads((data / "components.json").read_text()), "images": {}}
    for plane in ("axial", "coronal", "sagittal"):
        encoded = base64.b64encode((data / (plane + ".png")).read_bytes()).decode("ascii")
        bundle["images"][plane] = "data:image/png;base64," + encoded
    embedded = json.dumps(bundle, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    html = (viewer / "index.html").read_text()
    html = html.replace('<link rel="stylesheet" href="style.css" />',
                        "<style>" + (viewer / "style.css").read_text() + "</style>")
    html = html.replace('<script src="viewer.js" defer></script>', "")
    html = html.replace("</body>", '<script type="application/json" id="embedded-scan">' +
                        embedded + "</script><script>" + (viewer / "viewer.js").read_text() +
                        "</script></body>")
    out.write_text(html, encoding="utf-8")


def run_pipeline(args, work):
    import nibabel as nib
    import numpy as np
    from pvs_morphometry import binary_mask, load_masks

    public = args.t2 is None
    if public:
        print("Checking the public T2 MRI and its released PVS annotation…", flush=True)
        t2, pvs = [acquire(args.cache, key, *INPUTS[key]) for key in ("t2", "pvs")]
    else:
        t2, pvs = args.t2, args.pvs
    try:
        arrays, _ = load_masks([pvs, t2])
    except nib.filebasedimages.ImageFileError as exc:
        raise ValueError(f"Could not read a NIfTI input: {exc}") from exc
    binary_mask(arrays[0], "PVS annotation")
    scan = arrays[1]
    if scan.ndim != 3 or not np.isrealobj(scan) or not np.isfinite(scan).all() or scan.max() == scan.min():
        raise ValueError("Supply one finite, real-valued, nonconstant 3D anatomical T2 volume.")
    del arrays, scan
    t2_hash = digest(t2)
    seg_dir = args.cache / "segmentation" / t2_hash
    seg_dir.mkdir(parents=True, exist_ok=True)
    print("Generating subject-specific anatomical labels on the T2 (cached after the first run)…", flush=True)
    seg = segment(t2, seg_dir / "synthseg.nii.gz", args.cache,
                  parcellate=False, threads=args.threads)
    print("Mapping left and right cerebral white matter to the measurement grid…", flush=True)
    command = [sys.executable, "-B", str(ACQUIRED / "analyze.py"), "--t2", str(t2), "--pvs", str(pvs),
               "--synthseg", str(seg), "--output", str(work)]
    if not public:
        command.append("--new-scan")
    subprocess.run(command, check=True)
    score_file = seg.with_name(seg.name + ".qc.csv")
    if score_file.is_file():
        shutil.copyfile(score_file, work / "synthseg-qc.csv")
    if public:
        wm = work / "wm-hemispheres.nii.gz"
        common = ["--t2", str(t2), "--pvs", str(pvs), "--wm", str(wm),
                  "--measurements", str(work / "retained-components.csv")]
        print("Rendering the gallery and rebuilding the interactive 3D viewer…", flush=True)
        subprocess.run([sys.executable, "-B", str(ACQUIRED / "gallery" / "render.py"), *common,
                        "--output", str(work / "gallery")], check=True)
        with tempfile.TemporaryDirectory(dir=args.cache) as data:
            subprocess.run([sys.executable, "-B", str(ACQUIRED / "viewer" / "build_data.py"), *common,
                            "--qc", str(work / "qc.json"), "--output", data], check=True)
            portable_viewer(Path(data), work / "viewer.html")
    files = sorted(p.relative_to(work).as_posix() for p in work.rglob("*") if p.is_file())
    record = {"pipeline": "pvs-morphometry", "mode": "public" if public else "custom",
              "inputs": {"t2": t2.name, "pvs": pvs.name},
              "t2_sha256": t2_hash, "pvs_sha256": digest(pvs),
              "segmentation_sha256": digest(seg), "synthseg_revision": REVISION,
              "segmentation_runtime": MODEL_ENVIRONMENT, "python": sys.version.split()[0],
              "versions": {k: importlib.metadata.version(k) for k in
                           ("nibabel", "numpy", "scipy", "scikit-image", "matplotlib", "pillow")},
              "outputs": files}
    (work / "run.json").write_text(json.dumps(record, indent=2) + "\n")


def worker(args):
    # Stage a full run before publishing results. Never replace unrelated user files.
    out = args.output
    out.parent.mkdir(parents=True, exist_ok=True)
    with locked(out.parent / ("." + out.name + ".pvs-lock")):
        pending = out / ".pvs-publishing"
        previous = pending if pending.is_file() else out / "run.json"
        if out.exists() and any(out.iterdir()):
            if not previous.is_file():
                raise ValueError(f"Choose an empty output directory. {out} already contains other files.")
            old = json.loads(previous.read_text())
            if old.get("pipeline") != "pvs-morphometry" or old.get("mode") != ("custom" if args.t2 else "public"):
                raise ValueError(f"Choose an output directory dedicated to this PVS run: {out}")
        else:
            old = {"outputs": []}
        with tempfile.TemporaryDirectory(prefix=".pvs-results-", dir=out.parent) as tmp:
            work = Path(tmp)
            run_pipeline(args, work)
            files = json.loads((work / "run.json").read_text())["outputs"]
            for name in files:
                dest = out / name
                if dest.exists() and name not in old["outputs"]:
                    raise ValueError(f"An unrelated file already exists at {dest}")
            out.mkdir(exist_ok=True)
            pending_stage = work / ".pvs-manifest"
            shutil.copyfile(work / "run.json", pending_stage)
            pending_stage.replace(pending)
            for name in [*files, "run.json"]:
                dest = out / name
                dest.parent.mkdir(parents=True, exist_ok=True)
                (work / name).replace(dest)
            pending.unlink()
    print(f"Measurements: {out / 'regional-measurements.csv'}", flush=True)
    if not args.t2:
        print(f"Open the standalone viewer: {out / 'viewer.html'}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--t2", type=Path, help="Own 3D T2-weighted brain MRI (NIfTI, spatial units in mm)")
    p.add_argument("--pvs", type=Path, help="Own binary PVS annotation aligned with --t2")
    p.add_argument("--cache", type=Path, default=ROOT / ".example-cache")
    p.add_argument("--output", type=Path, help="Results directory (default: run/example or run/<image>-pvs)")
    p.add_argument("--threads", type=int, default=2, help="CPU threads for anatomical segmentation")
    args = p.parse_args()
    if sys.version_info < (3, 9):
        p.error("Use Python 3.9 or newer.")
    if (args.t2 is None) != (args.pvs is None):
        p.error("--t2 and --pvs must be supplied together")
    if args.threads < 1:
        p.error("--threads must be positive")
    if args.t2:
        for key in ("t2", "pvs"):
            image = getattr(args, key).expanduser().resolve()
            if not image.is_file():
                p.error(f"Input not found: {image}")
            setattr(args, key, image)
    subject = (args.t2.name.split(".nii")[0] + "-pvs") if args.t2 else "example"
    args.output = (args.output or ROOT / "run" / subject).expanduser().resolve()
    args.cache = args.cache.expanduser().resolve()
    if args.output == args.cache or args.output in args.cache.parents or args.cache in args.output.parents:
        p.error("Choose an output directory separate from the cache.")
    if os.environ.get("_PVS_ACTIVE_ENV") == str(Path(sys.prefix).resolve()):
        worker(args)
        return
    with locked(args.cache / "run.lock"):
        python = analysis_python(args.cache)
        env = dict(os.environ, _PVS_ACTIVE_ENV=str(python.parent.parent.resolve()),
                   MPLBACKEND="Agg", MPLCONFIGDIR=str(args.cache / "matplotlib"),
                   PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
        result = subprocess.run([str(python), "-B", str(Path(__file__).resolve()), *sys.argv[1:]], env=env)
        return result.returncode


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.CalledProcessError, RuntimeError) as exc:
        print(f"PVS run failed: {exc}", file=sys.stderr)
        sys.exit(1)
