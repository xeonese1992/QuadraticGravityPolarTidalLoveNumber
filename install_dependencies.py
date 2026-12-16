"""Run with Python from the activated quadraticTLN conda environment."""
from __future__ import annotations
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-other-env",action="store_true",
                        help="Explicitly install into the current interpreter even outside quadraticTLN.")
    parser.add_argument("--no-jupyter",action="store_true")
    parser.add_argument("--check-only",action="store_true")
    args=parser.parse_args()
    if sys.version_info < (3,11):
        parser.error("Python 3.11 or newer is required. Use conda install -n quadraticTLN python=3.11 pip")
    active=os.environ.get("CONDA_DEFAULT_ENV","")
    if active!="quadraticTLN" and Path(sys.prefix).name!="quadraticTLN" and not args.allow_other_env:
        parser.error("Activate quadraticTLN first. Installation is refused in the current interpreter: "+sys.executable)
    root=Path(__file__).resolve().parent
    requirements=[x for x in (root/"requirements.txt").read_text().splitlines() if x and not x.startswith("#")]
    if args.no_jupyter:
        requirements=[x for x in requirements if not x.startswith(("jupyterlab","ipykernel"))]
    print("Environment:",active or sys.prefix)
    print("Python:",sys.executable,flush=True)
    if not args.check_only:
        if subprocess.run([sys.executable,"-m","pip","--version"],stdout=subprocess.DEVNULL).returncode:
            subprocess.run([sys.executable,"-m","ensurepip","--upgrade"],check=True)
        subprocess.run([sys.executable,"-m","pip","install","--upgrade","pip"],check=True)
        # sys.executable -m pip ensures packages enter this interpreter, with no --user or sudo.
        subprocess.run([sys.executable,"-m","pip","install",*requirements],check=True)
        subprocess.run([sys.executable,"-m","pip","check"],check=True)
        if not args.no_jupyter:
            subprocess.run([sys.executable,"-m","ipykernel","install","--sys-prefix",
                            "--name","quadraticTLN","--display-name","Python (quadraticTLN)"],check=True)
    versions={}
    for requirement in requirements:
        name=requirement.split("=")[0].split(">")[0].split("<")[0]
        versions[name]=importlib.metadata.version(name)
    (root/"installed_versions.json").write_text(json.dumps(
        {"python":sys.version,"executable":sys.executable,"packages":versions},indent=2)+"\n")
    print("Dependencies available. Next: python run_alpha_scan.py --pilot --workers 2")

if __name__=="__main__":
    main()
