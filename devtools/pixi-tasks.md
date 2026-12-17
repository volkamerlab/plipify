# pixi tasks

The repository's environment is defined in [`pixi.toml`](../pixi.toml) at the root and pinned in [`pixi.lock`](../pixi.lock). A **pixi task** is a named shortcut for a command, listed under `[tasks]` in `pixi.toml`. `pixi run <task>` runs the command inside the environment, so it finds the environment's Python, PLIP, MUSCLE, `reduce` and PyMOL, not whatever is installed on the system.

Run every task from the repository root. Only `linux-64` is configured.

## Overview

| Task | Runs | Use it to | When |
|---|---|---|---|
| `pixi run lab` | `jupyter lab` | Open the notebooks in JupyterLab | Whenever you work in the browser |
| `pixi run lab-remote` | `devtools/scripts/lab-tailscale.sh` | Open JupyterLab from another computer over Tailscale | When working on this machine remotely |
| `pixi run test` | `pytest plipify/tests` | Run the library's tests | After changing `plipify/` |
| `pixi run kernel` | `python -m ipykernel install --user --name plipify-pixi ...` | Register the environment as a Jupyter kernel for VS Code | Once, and again if the repository moves |

`pixi install` is not a task: it is pixi's own command that creates the environment in `.pixi/envs/default/` from `pixi.lock`. Any `pixi run` does this automatically the first time.

## What every task gets

Each task starts with the environment activated, which means:

- **Tools:** `muscle` (5.3) and `reduce` (4.15) come from the environment, before any system copy on `PATH`.
- **`plipify`:** installed in editable mode, so changes to `plipify/` apply without reinstalling.
- **A fixed hash seed:** `PYTHONHASHSEED=0` (`[activation.env]` in `pixi.toml`). PLIP's choice between equally good hydrogen bonds depends on Python's hash seed, so without it the interaction counts can differ by 1–2 between runs (Solved issue S5 in [`projects/01/docs/technical-readme.md`](../projects/01/docs/technical-readme.md)).

## The tasks

### `lab`

Starts JupyterLab and opens it in the browser. Notebooks opened from there run in the environment with no further setup. Stop it with `Ctrl+C` in the terminal.

### `lab-remote`

Starts JupyterLab on this machine's Tailscale address only (not on the LAN or the internet) and prints two URLs to open on another computer in the same tailnet: one with the Tailscale IP and one with the MagicDNS name (e.g. `box.<tailnet>.ts.net`). Each URL carries a new random token, so a run without the token is refused. The port is 8888; choose another with `PORT=8890 pixi run lab-remote`. If the port is taken, the task stops with an error instead of moving to another port, so the printed URL is always correct. Stop it with `Ctrl+C`.

Needs `tailscale` installed and up on this machine (`tailscale status`).

### `test`

Runs the unit tests in `plipify/tests/` with pytest. These include the tests for residue numbering and the `reference` option of `calculate_fingerprint`. Extra pytest options can be appended, for example `pixi run test -k reference` to run only the `reference` tests.

### `kernel`

VS Code starts its own Jupyter, outside pixi, so notebooks there would not get the environment's tools or seed. This task registers a Jupyter kernel named **Python (plipify-pixi)** that sets them itself:

- **Python:** it starts the environment's own Python.
- **`PATH`:** `.pixi/envs/default/bin` comes first, so `muscle` and `reduce` are the environment's.
- **`CONDA_PREFIX`:** set to the environment.
- **`PYTHONHASHSEED`:** set to `0`.

It writes `~/.local/share/jupyter/kernels/plipify-pixi/kernel.json` with absolute paths, so run it again if the repository moves. Then, in VS Code: reload the window, click the kernel name in the top right of the notebook, and choose *Select Another Kernel… → Jupyter Kernel… → Python (plipify-pixi)*. [`projects/01/README.md`](../projects/01/README.md) ("In VS Code") has a cell that checks the kernel is set up correctly.

## Adding a task

Add a line under `[tasks]` in `pixi.toml`, with a comment above it saying what it does:

```toml
[tasks]
# What the task does, and when to run it.
name = "command to run"
```

Then add it to the table above.
