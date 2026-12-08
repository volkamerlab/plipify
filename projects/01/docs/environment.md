# Project 01: the environment

How the pixi environment, the pixi tasks, the VS Code kernel and the container work, and why they are set up this way. The step-by-step instructions for installing and running are in the [project README](../README.md#installation); this page is the reasoning behind them.

Part of the project 01 documentation: [technical README](technical-readme.md) · **environment** · [roadmap](roadmap.md).

## pixi

The environment is defined in [`pixi.toml`](../../../pixi.toml) at the repository root and pinned in `pixi.lock`. All three tasks (`lab`, `test`, `kernel`) are explained in [`devtools/pixi-tasks.md`](../../../devtools/pixi-tasks.md).

It provides:

- **Python and PLIP:** Python 3.11 and PLIP 3.0.1 with Open Babel 3.2.1.
- **Alignment and protonation tools:** MUSCLE 5.3 and `reduce` 4.15.
- **Visualization:** PyMOL (open source), NGLView and RDKit (for `xchem.ipynb`).
- **Notebooks and tests:** Jupyter Lab and pytest.
- **`plipify` itself:** installed in editable mode, so changes to `plipify/` apply without reinstalling.
- **A fixed hash seed:** `PYTHONHASHSEED=0`, which removes most but not all of PLIP's run-to-run variation [S5], [K15].

Only `linux-64` is configured.

**Why pixi:** `plipify` calls two command-line tools that are not Python packages, MUSCLE 5 and `reduce`, as well as compiled chemistry libraries (Open Babel, PyMOL). pixi installs all of them from conda-forge and bioconda together with the Python packages, and pins them in one lock file, so a single `pixi install` rebuilds the same environment on any Linux machine.

**Why not uv?:** uv only installs from PyPI, and MUSCLE and `reduce` are not on PyPI. The Python side would work, because Open Babel, PyMOL and PLIP all have PyPI wheels now. To use uv instead, you would have to:

1. **Declare the dependencies:** add a `pyproject.toml`. `setup.py` declares none (`install_requires` is commented out).
2. **Install MUSCLE 5 yourself:** use the system package manager or a release binary from [rcedgar/muscle](https://github.com/rcedgar/muscle/releases), and put it on `PATH` as `muscle`. MUSCLE 3, which some distributions still ship, does not understand `-align`.
3. **Build `reduce` from source:** use [rlabduke/reduce](https://github.com/rlabduke/reduce) with CMake, and put it on `PATH`.
4. **Note that these two tools are not pinned:** uv only manages <u>***Python***</u> packages, so `uv.lock` cannot record MUSCLE or `reduce`. Each machine can end up with a different version.

The existing uv `.venv` works on this machine only because of steps 2 and 3. It uses `/usr/bin/muscle` 5.2 and a `reduce` 4.16 built in `/usr/local/bin`, while pixi has MUSCLE 5.3 and `reduce` 4.15 [K13].

## The tasks: what each `pixi run` does

**Where the code is.** Every task is one entry under `[tasks]` in [`pixi.toml`](../../../pixi.toml) (lines 42–53 at the time of writing), so the exact command each one runs is readable in that file and versioned with the repository. `pixi task list` prints them, and `pixi run --help` shows how to pass extra arguments. Nothing is hidden in a shell alias or a CI script. [`devtools/pixi-tasks.md`](../../../devtools/pixi-tasks.md) is the same list from the repository's side, for tasks that are not specific to project 01.

**Why tasks and not plain commands.** A task runs with the environment activated: `muscle`, `reduce`, PyMOL and the right Python come from `.pixi/envs/default/` without anyone activating anything by hand, and `PYTHONHASHSEED=0` (`[activation.env]`) is set, which is what keeps PLIP's counts identical between runs [S5]. A notebook started any other way can silently use the system MUSCLE and give different numbers [K13]. Tasks also run from the repository root whatever folder you are in, so paths such as `plipify/tests` always resolve. pixi supports more than this repository uses — `depends-on` chains, `cwd`, per-task `env`, `args`, and `inputs`/`outputs` for caching: see [pixi's task documentation](https://pixi.prefix.dev/latest/workspace/advanced_tasks/).

### `pixi install`

pixi's own command, not a task. It reads `pixi.toml` for the dependency list and `pixi.lock` for the exact version, build and hash of each one, then unpacks them into `.pixi/envs/default/` (~2.6 GB) inside the repository. Because the lock file fixes every package, the same command gives the same environment on any `linux-64` machine.

- **Nothing is installed system-wide.** The only thing written outside the repository is pixi's shared package cache (`~/.cache/rattler/`). No conda, no `pip install`, no change to the system Python.
- **`plipify` is installed in editable mode** (`[pypi-dependencies]`), so the environment imports the `plipify/` folder of this clone.
- **To start over:** `rm -rf .pixi` and run it again. Any `pixi run` also creates the environment first if it is missing.

### `pixi run lab`

Runs `jupyter lab` from the repository root. JupyterLab prints a `http://localhost:8888/lab?token=…` URL and opens it; the file tree is the repository. Every notebook opened from there runs on that environment, so there is no kernel to select. `Ctrl+C` stops the server.

### `pixi run test`

Runs `pytest plipify/tests`: 12 unit tests, including the residue-numbering and `reference` tests behind the fingerprint's row labels [S2]. It takes about a second, and doubles as a smoke test of the install — if PLIP, Open Babel and `plipify` import and the tests pass, the environment is sound. Extra pytest options can be appended, e.g. `pixi run test -k reference`.

### `pixi run kernel`

Registers the environment as a Jupyter kernel for VS Code; see [the next section](#the-vs-code-jupyter-kernel).

## The VS Code Jupyter kernel

`pixi run lab` needs no setup. VS Code runs notebooks on a **Jupyter kernel**, so the pixi environment has to be registered as one, because the environment is only fully set up when Python starts through `pixi run`. Started any other way, the pixi Python silently falls back to the system `muscle` and `reduce` and has no fixed seed.

`pixi run kernel` writes `~/.local/share/jupyter/kernels/plipify-pixi/kernel.json`. The kernel starts the environment's Python directly and sets three variables, the same ones `pixi run` sets: `PATH` with the environment first (for `muscle` and `reduce`), `CONDA_PREFIX` and `PYTHONHASHSEED=0`. The file contains absolute paths, so run `pixi run kernel` again if you move the repository.

In the VS Code kernel picker, registered kernels are not shown in the first list, which only has the Python environments VS Code found itself (`.venv`, `base`, `default`). Don't pick `.venv` (the old uv environment), and don't pick `default (.pixi/envs/default/bin/python)` either: that one may start the pixi Python without the environment set up. The menu path is in the [project README](../README.md#usage), under "Run it in VS Code instead".

The file it writes, with this clone's paths:

```json
{
 "argv": ["/path/to/plipify/.pixi/envs/default/bin/python", "-Xfrozen_modules=off",
          "-m", "ipykernel_launcher", "-f", "{connection_file}"],
 "display_name": "Python (plipify-pixi)",
 "language": "python",
 "env": {
  "PATH": "/path/to/plipify/.pixi/envs/default/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin",
  "CONDA_PREFIX": "/path/to/plipify/.pixi/envs/default",
  "PYTHONHASHSEED": "0"
 }
}
```

`argv` starts the environment's own Python; `env` sets by hand the three variables `pixi run` would have set. This is the only task that writes outside the repository, into the user's Jupyter configuration; `jupyter kernelspec remove plipify-pixi` undoes it.

**Checking the kernel.** Run this in a temporary first cell:

```python
import os, sys, shutil, subprocess, plipify
print("python :", sys.executable)
print("plipify:", plipify.__file__)
print("muscle :", shutil.which("muscle"), subprocess.run(["muscle", "--version"], capture_output=True, text=True).stdout.split()[1])
print("reduce :", shutil.which("reduce"), subprocess.run(["reduce", "-version"], capture_output=True, text=True).stderr.split()[0])
print("PYTHONHASHSEED:", os.environ.get("PYTHONHASHSEED"))
```

It should print, with this clone's path:

```text
python : /path/to/plipify/.pixi/envs/default/bin/python
plipify: /path/to/plipify/plipify/__init__.py
muscle : /path/to/plipify/.pixi/envs/default/bin/muscle 5.3.linux64
reduce : /path/to/plipify/.pixi/envs/default/bin/reduce reduce.4.15.250408
PYTHONHASHSEED: 0
```

So the kernel is right when `python`, `muscle` and `reduce` are all under `.pixi/envs/default/`, `PYTHONHASHSEED` is `0`, and `plipify` points to this repository's `plipify/` folder. `/usr/bin/muscle` means the kernel is not using the environment.

## A container

> **Built and smoke-tested on 2026-12-08.** [`Dockerfile`](../../../Dockerfile) and `.dockerignore` at the repository root, written from [pixi's container guide](https://pixi.prefix.dev/latest/deployment/container/). The image is **3.71 GB**. Inside it, `pytest plipify/tests` gives 12 passed; `muscle` and `reduce` resolve to `/app/.pixi/envs/default/bin/`; `PYTHONHASHSEED` is `0`; and `pymol`, `nglview` and `plipify` all import. Not yet checked: a full notebook run in the container, and whether the PyMOL figure cells render headless.

pixi already pins every package, so a container adds reproducibility in one further respect: it also fixes the operating system and the C libraries underneath them, and it removes the "works because this machine happens to have MUSCLE 5.2 in `/usr/bin`" class of problem [K13] for anyone who has no pixi.

The draft is the multi-stage build pixi recommends:

1. **Build stage,** from `ghcr.io/prefix-dev/pixi:0.76.2`: copy `pixi.toml`, `pixi.lock`, `setup.py` and `plipify/`, then `pixi install --locked`, which fails rather than re-solving if the lock file and the manifest disagree. `pixi shell-hook -s bash` then writes the activation as a plain script, `entrypoint.sh`.
2. **Final stage,** from `ubuntu:24.04`: copy only the environment and that script, so pixi itself is not in the image. The environment keeps the same path, `/app/.pixi/envs/default`, because the activation script and the editable install of `plipify` both hold absolute paths.
3. **Entrypoint:** `entrypoint.sh` activates and then execs the command, so a container gets the same `PATH`, `CONDA_PREFIX` and `PYTHONHASHSEED=0` as a `pixi run` [S5]. The default command starts JupyterLab on `0.0.0.0:8888`.

```bash
docker build -t plipify .
docker run --rm -p 8888:8888 -v "$PWD/projects:/app/projects" plipify
```

Points worth knowing:

- **The data stays outside the image.** `Mpro.zip` and the unzipped structures are ~11 GB, so `.dockerignore` excludes them and the `-v` mount above keeps `projects/` on the host. That also means the notebook's outputs survive the container.
- **The base image tag** `ghcr.io/prefix-dev/pixi:0.76.2` matches the pixi that wrote `pixi.lock`, and pulls.
- **Versioneer:** `.git` is excluded from the build context, so `plipify.__version__` will read `0+unknown` in the image. Harmless for the notebooks, but it means the image cannot report which commit it holds unless the version is passed in as a build argument.
- **PyMOL and NGLView import** in the bare `ubuntu:24.04` image, so conda-forge's builds bring their own libraries. `PymolVisualizer` runs headless (`pymol -qc`); rendering a figure in the container is still untested. <!-- TODO: run the notebook's PyMOL cells inside the image. -->
- **An MCP or API image** would differ only in the command: the same environment, with `CMD` running the server instead of JupyterLab.

## Run time

- **Loading:** loading the 587 structure files with PLIP takes about 3 minutes.
- **Alignment:** MUSCLE 5.3 aligns them in about 1 second; the system MUSCLE 5.2 took 9–13 minutes [S6].
- **In total:** the whole notebook runs in about 5 minutes, plus the download, splitting and protonation on the first run.

