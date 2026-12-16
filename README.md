# Tidal Love numbers in quadratic gravity

Python reproduction package for static electric tidal Love numbers on the
non-Schwarzschild black-hole branch of quadratic gravity. The main calculation
scans the quadrupole at fixed physical horizon radius. Companion scripts
benchmark the reference background, validate the scan, approach both ends of the
branch, and compute the electric octupole at the reference point.

| Document | Contents |
| --- | --- |
| [Reproduce the calculations](docs/REPRODUCIBILITY.md) | Commands, inputs, output files and restart behavior for every workflow |
| [Conventions and numerical method](docs/NUMERICS.md) | Boundary conditions, normalizations and interpretation of diagnostics |
| [Validation](VALIDATION.md) | Archived numerical checkpoints and packaging verification |
| [Archived results](archived_results/README.md) | Downloadable comparison tables, figures and run settings |
| [Backend provenance](VENDOR_CHANGES.md) | Bundled symbolic operators and changes for this package |

## Install

Use Python 3.11 or 3.12 for the documented workflows. Run all commands from the
extracted repository root. On macOS or Linux:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows PowerShell use `py -3.11 -m venv .venv` and then
`.\.venv\Scripts\python.exe -m pip install -r requirements.txt`. Use that
interpreter in place of `python` in the commands below if the environment is
inactive.

Conda users can run `conda create -n quadraticTLN python=3.11 pip` and
`conda activate quadraticTLN`, then `python install_dependencies.py`.
The installer records the interpreter and package versions in
`installed_versions.json`. Add `--no-jupyter` for a terminal-only install or
`--allow-other-env` to use the installer in a differently named environment.
For the recorded laptop package versions, see the
[archived environment](archived_results/reference_environment.json). The
SciPy version used for the archived linear bifurcation calculation is in its
[settings file](archived_results/results/bifurcation/run_41b32a27d8c63ed1/settings.json).
To install the recorded numerical versions without notebook dependencies,
use a Python 3.11 environment and run:

```sh
python -m pip install sympy==1.14.0 mpmath==1.3.0 numpy==2.4.6 scipy==1.17.1 matplotlib==3.11.2 tqdm==4.70.1
```

## Start here

```sh
python self_check.py
python run_p1_electric_octupole.py --self-test
python run_alpha_scan.py --plan-only --output reproduction_runs/alpha-plan
python run_alpha_scan.py --pilot --workers 2 --output reproduction_runs/alpha-pilot
```

The first two commands check the implementation without shooting a hairy
background. The plan writes the 90-point grid with 51 selected numerical
points and the analytic controls. The pilot launches three fresh numerical
solves at `alpha_hat = 0.49, 0.50, 0.51` and includes the analytic GR control
at zero. The pilot and subsequent integrations are computational jobs. In
JupyterLab, use an IPython console with this environment's kernel and launch
a script with `%run` followed by the filename and arguments.

## Repository layout

- `run_*.py` are the command-line entry points. `numerics.py` and `vendor/`
  supply the numerical and symbolic backend.
- `scan_config.json` gives the fixed-horizon scan settings. `reference/` and
  the packaged inputs under `validation/` support comparisons and benchmarks.
- `archived_results/` contains the historical comparison data. Write fresh
  runs under `reproduction_runs/` or the generated directories listed in
  the reproduction guide.

## Put the package in Git

From this directory, verify the delivered files with
`sha256sum -c SHA256SUMS.txt` if your system provides that command. To start
a new repository, replace the example remote with the URL of your empty
remote repository:

```sh
git init -b main
git add .
git commit -m "Add quadratic-gravity TLN reproduction package"
git remote add origin https://example.org/owner/quadratic-tln-alpha-scan.git
git push -u origin main
```

For an existing repository, copy the extracted contents, including
`.gitignore` and `.gitattributes`, into its working tree and review the
staged files before committing.

For citations, see the [project preprint](https://arxiv.org/abs/2610.24625)
and the [original branch construction](https://arxiv.org/abs/1502.01028).
Choose a license with the authors and check attribution for the bundled
operator data before public release. This package leaves licensing to the
project owners.
